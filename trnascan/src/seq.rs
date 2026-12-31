//! The sequence file (Sequence.pm): FASTA records read as tRNAscan-SE reads them, in buffers
//! of 50,000,000 nucleotides with an index of file positions every 100,000 nucleotides, and the
//! regions around candidate tRNAs read back through that index.
//!
//! The file is read line by line as Perl reads it, so its oddities stay: sequence lines lose
//! spaces, tabs, newlines and digits only (a carriage return stays and counts as a base), a
//! last header with no sequence after it is skipped, and the index of a sequence name is that
//! of the last record with the name.

use std::collections::HashMap;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};

use regex::bytes::Regex;

use crate::Die;
use crate::trna::{B, Trna};

/// A file read as Perl reads one: lines, `tell`, `seek`, `eof`. Several files read as one, as
/// tRNAscan-SE reads their concatenation.
pub struct PerlFile {
    files: Vec<(File, u64)>,
    total: u64,
    pos: u64,
    buf: B,
    buf_start: u64,
    /// the handle's EOF flag (see `perl::errno_eof`)
    eof_flag: bool,
}

const CHUNK: usize = 1 << 20;

impl PerlFile {
    pub fn open(paths: &[B]) -> std::io::Result<PerlFile> {
        let mut files = Vec::new();
        let mut total = 0;
        for p in paths {
            let f = File::open(crate::io::path(p))?;
            let n = f.metadata()?.len();
            total += n;
            files.push((f, n));
        }
        crate::perl::errno_opened();
        Ok(PerlFile {
            files,
            total,
            pos: 0,
            buf: B::new(),
            buf_start: 0,
            eof_flag: false,
        })
    }

    /// Read the bytes at logical offset `off` into `out` (up to `out.len()`); the count.
    fn read_at(&mut self, mut off: u64, out: &mut [u8]) -> usize {
        let mut done = 0;
        let mut base = 0u64;
        for (f, n) in self.files.iter_mut() {
            if done == out.len() {
                break;
            }
            if off < base + *n {
                let local = off - base;
                let want = ((*n - local) as usize).min(out.len() - done);
                if f.seek(SeekFrom::Start(local)).is_err() {
                    break;
                }
                let mut got = 0;
                while got < want {
                    match f.read(&mut out[done + got..done + want]) {
                        Ok(0) | Err(_) => break,
                        Ok(k) => got += k,
                    }
                }
                done += got;
                off += got as u64;
                if got < want {
                    break;
                }
            }
            base += *n;
        }
        done
    }

    /// Make sure the buffer holds from `self.pos` onward, at least to a newline or the end.
    fn line_end(&mut self) -> Option<usize> {
        if self.pos < self.buf_start || self.pos > self.buf_start + self.buf.len() as u64 {
            self.buf.clear();
            self.buf_start = self.pos;
        }
        loop {
            let from = (self.pos - self.buf_start) as usize;
            if let Some(e) = memchr::memchr(b'\n', &self.buf[from..]) {
                return Some(from + e + 1);
            }
            let end = self.buf_start + self.buf.len() as u64;
            if end >= self.total {
                crate::perl::errno_eof(&mut self.eof_flag);
                return if from < self.buf.len() {
                    Some(self.buf.len())
                } else {
                    None
                };
            }
            // drop what is behind the position before growing
            if from > CHUNK {
                self.buf.drain(..from);
                self.buf_start += from as u64;
            }
            let mut tmp = vec![0u8; CHUNK];
            let got = self.read_at(end, &mut tmp);
            self.buf.extend_from_slice(&tmp[..got]);
            if got == 0 {
                self.total = end;
            }
        }
    }

    /// `<FH>`: the next line with its newline; None at the end.
    pub fn readline(&mut self) -> Option<B> {
        let e = self.line_end()?;
        let from = (self.pos - self.buf_start) as usize;
        let line = self.buf[from..e].to_vec();
        self.pos = self.buf_start + e as u64;
        Some(line)
    }

    pub fn tell(&self) -> u64 {
        self.pos
    }

    pub fn seek(&mut self, pos: u64) {
        self.pos = pos;
        self.eof_flag = false;
    }

    /// `eof($fh)`: at the end it reads (setting the EOF flag) but restores errno.
    pub fn eof(&mut self) -> bool {
        let at_end = self.pos >= self.total;
        if at_end {
            self.eof_flag = true;
        }
        at_end
    }
}

/// Perl's truth of a line just read: defined and not "0".
fn truthy(l: &Option<B>) -> bool {
    matches!(l, Some(s) if s.as_slice() != b"0")
}

fn is_header(l: &Option<B>) -> bool {
    matches!(l, Some(s) if s.first() == Some(&b'>'))
}

/// `s/[ \n\t\d]//g`
fn strip(l: &[u8]) -> B {
    l.iter()
        .copied()
        .filter(|c| !matches!(c, b' ' | b'\n' | b'\t' | b'0'..=b'9'))
        .collect()
}

/// uc, then U to T and X to N.
fn clean(s: &mut [u8]) {
    for c in s.iter_mut() {
        let u = c.to_ascii_uppercase();
        *c = match u {
            b'U' => b'T',
            b'X' => b'N',
            _ => u,
        };
    }
}

/// The regex source for a sequence-name key, built from the user's `--match`/`--search` text
/// as tRNAscan-SE builds it: every non-word character escaped, `*` to `\S*`, `?` to `\S`, then
/// quotes removed (leaving their backslash on what follows).
pub fn key_regex_source(raw: &[u8]) -> B {
    // the Perl source, step by step
    let mut k = B::new();
    for &c in raw {
        if !(c.is_ascii_alphanumeric() || c == b'_') {
            k.push(b'\\');
        }
        k.push(c);
    }
    let k = replace_all(&k, b"\\*", b"\\S*");
    let k = replace_all(&k, b"\\?", b"\\S");
    k.into_iter().filter(|&c| c != b'"' && c != b'\'').collect()
}

fn replace_all(s: &[u8], from: &[u8], to: &[u8]) -> B {
    let mut out = B::new();
    let mut i = 0;
    while i < s.len() {
        if s[i..].starts_with(from) {
            out.extend_from_slice(to);
            i += from.len();
        } else {
            out.push(s[i]);
            i += 1;
        }
    }
    out
}

/// A Perl regex made of literals, `\X` escapes, `\S*`, `\S` (a key's source) in the regex
/// crate's syntax.
pub fn perl_key_to_regex(src: &[u8]) -> String {
    let mut out = String::new();
    let mut i = 0;
    while i < src.len() {
        let c = src[i];
        if c == b'\\' && i + 1 < src.len() {
            let d = src[i + 1];
            i += 2;
            match d {
                b'S' | b's' | b'd' | b'D' | b'w' | b'W' | b'b' | b'B' => {
                    out.push('\\');
                    out.push(d as char);
                }
                b'n' => out.push_str(r"\n"),
                b't' => out.push_str(r"\t"),
                b'r' => out.push_str(r"\r"),
                b'f' => out.push_str(r"\f"),
                b'e' => out.push_str(r"\x1B"),
                b'a' => out.push_str(r"\x07"),
                _ => out.push_str(&format!(r"\x{d:02X}")),
            }
            // a quantifier written after an escape (`\S*`)
            if i < src.len() && src[i] == b'*' {
                out.push('*');
                i += 1;
            }
        } else if c.is_ascii_alphanumeric() || c == b'_' {
            out.push(c as char);
            i += 1;
        } else {
            out.push_str(&format!(r"\x{c:02X}"));
            i += 1;
        }
    }
    out
}

pub struct SeqFile {
    file: Option<PerlFile>,
    pub file_name: B,
    max_seq_buffer: i64,
    seq_buf_overlap: i64,
    seq_index_inc: i64,
    saved_line: Option<B>,
    buffer_overlap_seq: B,
    pub buffer_end_index: i64,
    pub seq_buf_overrun: bool,
    key_found: bool,
    all_seq_indices: Vec<Option<Vec<i64>>>,
    pub seq_id: i64,
    pub seq_name: B,
    pub seq_description: B,
    pub seq_length: i64,
    pub sequence: B,
    seq_name_map: HashMap<B, i64>,
    key_re: Regex,
    any_re: Regex,
    start_at_key: bool,
}

/// What `read_fasta_subseq` found.
pub enum Subseq {
    Found,
    /// the quick index failed (Perl then tries a slow search that cannot succeed)
    Missed,
}

impl SeqFile {
    /// `key_src` is the Perl source of the name key (`\S*` when there is none).
    pub fn new(key_src: &[u8], start_at_key: bool) -> SeqFile {
        let key = perl_key_to_regex(key_src);
        SeqFile {
            file: None,
            file_name: B::new(),
            max_seq_buffer: 50_000_000,
            seq_buf_overlap: 200,
            seq_index_inc: 100_000,
            saved_line: Some(B::new()),
            buffer_overlap_seq: B::new(),
            buffer_end_index: 0,
            seq_buf_overrun: false,
            key_found: false,
            all_seq_indices: Vec::new(),
            seq_id: 0,
            seq_name: B::new(),
            seq_description: B::new(),
            seq_length: 0,
            sequence: B::new(),
            seq_name_map: HashMap::new(),
            key_re: crate::perl::re(&format!(r"^>\s*({key})\s+(.*)\n?\z")),
            any_re: crate::perl::re(r"^>\s*(\S*)\s+(.*)\n?\z"),
            start_at_key,
        }
    }

    /// Use the name key `key_src` (Perl source) from now on, as the options set it.
    pub fn set_key(&mut self, key_src: &[u8], start_at_key: bool) {
        let key = perl_key_to_regex(key_src);
        self.key_re = crate::perl::re(&format!(r"^>\s*({key})\s+(.*)\n?\z"));
        self.start_at_key = start_at_key;
    }

    /// `open_file(name, "read")`: the files read as one (one unless several were given).
    pub fn open(&mut self, shown: &[u8], paths: &[B]) -> Result<(), Die> {
        match PerlFile::open(paths) {
            Ok(f) => self.file = Some(f),
            Err(e) => {
                let mut m = b"Unable to open ".to_vec();
                m.extend_from_slice(shown);
                m.extend_from_slice(b" for reading.  Aborting program.\n");
                return Err(Die::new(m, e.raw_os_error().unwrap_or(2)));
            }
        }
        self.file_name = shown.to_vec();
        self.seq_id = 0;
        self.saved_line = Some(B::new());
        Ok(())
    }

    pub fn close(&mut self) {
        self.file = None;
    }

    fn fh(&mut self) -> &mut PerlFile {
        self.file.as_mut().expect("sequence file not open")
    }

    pub fn release_memory(&mut self) {
        self.sequence = B::new();
    }

    pub fn reset_buffer_ct(&mut self) {
        self.buffer_overlap_seq.clear();
        self.buffer_end_index = 0;
        self.seq_buf_overrun = false;
    }

    pub fn seq_id_from_name(&self, name: &[u8]) -> i64 {
        self.seq_name_map.get(name).copied().unwrap_or(-1)
    }

    /// `read_fasta`: the next record whose name matches the key; false at the end.
    pub fn read_fasta(&mut self, target_seq_id: i64) -> bool {
        self.seq_name.clear();
        self.seq_description.clear();
        self.seq_length = 0;
        self.sequence.clear();
        loop {
            if self.fh().eof() {
                return false;
            }
            if !is_header(&self.saved_line) {
                let l = self.fh().readline();
                self.saved_line = l;
                if !truthy(&self.saved_line) {
                    return false;
                }
            }
            let line = self.saved_line.clone().unwrap_or_default();
            let caps = self
                .key_re
                .captures(&line)
                .map(|c| (c[1].to_vec(), c[2].to_vec()))
                .or_else(|| {
                    if self.start_at_key && self.key_found {
                        self.any_re
                            .captures(&line)
                            .map(|c| (c[1].to_vec(), c[2].to_vec()))
                    } else {
                        None
                    }
                });
            let Some((name, desc)) = caps else {
                if is_header(&self.saved_line) {
                    self.seq_id += 1;
                }
                let l = self.fh().readline();
                self.saved_line = l;
                continue;
            };
            self.seq_id += 1;
            if target_seq_id != 0 && self.seq_id != target_seq_id {
                let l = self.fh().readline();
                self.saved_line = l;
                continue;
            }
            self.key_found = true;
            self.seq_name = name;
            self.seq_description = desc;
            self.sequence.clear();
            self.seq_name_map.insert(self.seq_name.clone(), self.seq_id);
            let mut seq_index: Vec<i64> = Vec::new();
            let mut step = self.seq_index_inc;
            let filepos = self.fh().tell();
            let mut seqlen: i64 = 0;
            seq_index.push(0);
            seq_index.push(filepos as i64);
            loop {
                let l = self.fh().readline();
                self.saved_line = l;
                let Some(s) = &self.saved_line else { break };
                if s.first() == Some(&b'>') {
                    break;
                }
                let n = s
                    .iter()
                    .filter(|c| !matches!(c, b' ' | b'\n' | b'\t' | b'0'..=b'9'))
                    .count() as i64;
                self.saved_line = Some(strip(s));
                seqlen += n;
                if seqlen > step {
                    let t = self.fh().tell() as i64;
                    seq_index.push(seqlen);
                    seq_index.push(t);
                    step += self.seq_index_inc;
                }
            }
            let t = self.fh().tell() as i64;
            seq_index.push(seqlen);
            seq_index.push(t);
            self.seq_length = seqlen;
            let id = self.seq_id as usize;
            if self.all_seq_indices.len() <= id {
                self.all_seq_indices.resize(id + 1, None);
            }
            self.all_seq_indices[id] = Some(seq_index);
            self.fh().seek(filepos);
            let mut seq = B::new();
            let mut seqlen: i64 = 0;
            while seqlen < self.max_seq_buffer {
                let l = self.fh().readline();
                self.saved_line = l;
                if !truthy(&self.saved_line) {
                    break;
                }
                if is_header(&self.saved_line) {
                    break;
                }
                let s = strip(self.saved_line.as_ref().unwrap());
                seqlen += s.len() as i64;
                seq.extend_from_slice(&s);
                self.saved_line = Some(s);
            }
            if seqlen >= self.max_seq_buffer {
                self.buffer_overlap_seq =
                    crate::perl::substr_from(&seq, seqlen - self.seq_buf_overlap).to_vec();
                self.buffer_end_index = seqlen - self.buffer_overlap_seq.len() as i64;
                self.seq_buf_overrun = true;
            } else {
                self.seq_buf_overrun = false;
            }
            clean(&mut seq);
            self.sequence = seq;
            return true;
        }
    }

    /// `read_more_fasta`: the next buffer of a long sequence (with the overlap); false if none.
    pub fn read_more_fasta(&mut self) -> bool {
        let filepos = self.fh().tell();
        let mut seqlen: i64 = 0;
        while seqlen + self.seq_buf_overlap < self.max_seq_buffer {
            let l = self.fh().readline();
            self.saved_line = l;
            if !truthy(&self.saved_line) || is_header(&self.saved_line) {
                break;
            }
            let s = strip(self.saved_line.as_ref().unwrap());
            seqlen += s.len() as i64;
            self.saved_line = Some(s);
        }
        if seqlen == 0 {
            return false;
        }
        self.fh().seek(filepos);
        let mut seq = self.buffer_overlap_seq.clone();
        let mut seqlen = seq.len() as i64;
        while seqlen < self.max_seq_buffer {
            let l = self.fh().readline();
            self.saved_line = l;
            if !truthy(&self.saved_line) || is_header(&self.saved_line) {
                break;
            }
            let s = strip(self.saved_line.as_ref().unwrap());
            seqlen += s.len() as i64;
            seq.extend_from_slice(&s);
            self.saved_line = Some(s);
        }
        if seqlen >= self.max_seq_buffer {
            self.buffer_overlap_seq =
                crate::perl::substr_from(&seq, seqlen - self.seq_buf_overlap).to_vec();
            self.buffer_end_index += seqlen - self.buffer_overlap_seq.len() as i64;
            self.seq_buf_overrun = true;
        } else {
            self.seq_buf_overrun = false;
        }
        clean(&mut seq);
        self.sequence = seq;
        true
    }

    /// `read_fasta_subseq`: `len` nucleotides from `start` (1-based) of record `target`.
    pub fn read_fasta_subseq(&mut self, target: i64, start: i64, len: i64) -> Subseq {
        self.seq_length = 0;
        self.sequence.clear();
        let idx = if target >= 0 {
            self.all_seq_indices.get(target as usize).cloned().flatten()
        } else {
            // a negative index counts from the end, as in Perl
            let n = self.all_seq_indices.len() as i64;
            if n + target >= 0 {
                self.all_seq_indices[(n + target) as usize].clone()
            } else {
                None
            }
        };
        let (mut seqlen, index_pos) = match idx {
            None => (0i64, 0i64),
            Some(v) => {
                let mut ct = 0usize;
                while ct < v.len() && v[ct] < start {
                    ct += 2;
                }
                if ct >= v.len() {
                    // Perl would loop for ever (the region is past the end of the record)
                    return Subseq::Missed;
                }
                let get = |i: i64| -> i64 {
                    let n = v.len() as i64;
                    let j = if i < 0 { n + i } else { i };
                    if j >= 0 && j < n { v[j as usize] } else { 0 }
                };
                (get(ct as i64 - 2), get(ct as i64 - 1))
            }
        };
        self.fh().seek(index_pos.max(0) as u64);
        while seqlen < start {
            let l = self.fh().readline();
            self.saved_line = l;
            if !truthy(&self.saved_line) {
                break;
            }
            if is_header(&self.saved_line) {
                return Subseq::Missed;
            }
            let s = strip(self.saved_line.as_ref().unwrap());
            seqlen += s.len() as i64;
            self.saved_line = Some(s);
        }
        let last: B = self.saved_line.clone().unwrap_or_default();
        let curpos = seqlen - last.len() as i64;
        let off = start - curpos - 1;
        let head: B = if off >= 0 && off <= last.len() as i64 {
            last[off as usize..].to_vec()
        } else {
            B::new()
        };
        let mut seq = head;
        let mut seqlen = seq.len() as i64;
        while seqlen < len {
            let l = self.fh().readline();
            self.saved_line = l;
            if !truthy(&self.saved_line) || is_header(&self.saved_line) {
                break;
            }
            let s = strip(self.saved_line.as_ref().unwrap());
            seqlen += s.len() as i64;
            seq.extend_from_slice(&s);
            self.saved_line = Some(s);
        }
        seq.truncate(seqlen.min(len).max(0) as usize);
        clean(&mut seq);
        self.seq_length = seq.len() as i64;
        self.sequence = seq;
        Subseq::Found
    }

    pub fn seekpos(&mut self, pos: u64) {
        self.fh().seek(pos);
    }

    /// `get_tRNA_sequence`: the tRNA's sequence (reverse-complemented on the minus strand) and
    /// up to `up`/`down` nucleotides each side. False if the region could not be read (the
    /// caller logs it, as Perl does). `lib_dir` is the configuration's library folder, named in
    /// the error from reverse-complementing an odd sequence ([`crate::utils::rev_comp_try`]).
    pub fn get_trna_sequence(
        &mut self,
        up: i64,
        down: i64,
        trna: &mut Trna,
        lib_dir: &[u8],
    ) -> Result<bool, Die> {
        self.seq_name = trna.seqname.clone();
        self.seq_description.clear();
        let src_seqid = self.seq_id_from_name(&trna.seqname);
        let mut upstream_len = up;
        let mut downstream_len = down;
        let (fwd_start, src_seq_len);
        if trna.strand == b"+" {
            if trna.start - upstream_len <= 0 {
                upstream_len = trna.start - 1;
            }
            fwd_start = trna.start - upstream_len;
            src_seq_len = trna.end - trna.start + 1;
        } else if trna.end < trna.start {
            if trna.end - downstream_len <= 0 {
                downstream_len = trna.end - 1;
            }
            fwd_start = trna.end - downstream_len;
            src_seq_len = trna.start - trna.end + 1;
        } else {
            if trna.start - downstream_len <= 0 {
                downstream_len = trna.start - 1;
            }
            fwd_start = trna.start - downstream_len;
            src_seq_len = trna.end - trna.start + 1;
        }
        let query_len = upstream_len + src_seq_len + downstream_len;
        if let Subseq::Missed = self.read_fasta_subseq(src_seqid, fwd_start, query_len) {
            return Ok(false);
        }
        use crate::perl::{substr, substr_from};
        let (upstream, downstream, trna_seq);
        if trna.strand == b"+" {
            let dl = self.seq_length - upstream_len - src_seq_len;
            upstream = substr(&self.sequence, 0, upstream_len).to_vec();
            downstream = if dl > 0 {
                substr_from(&self.sequence, upstream_len + src_seq_len).to_vec()
            } else {
                B::new()
            };
            trna_seq = substr(&self.sequence, upstream_len, src_seq_len).to_vec();
        } else {
            let ul = self.seq_length - downstream_len - src_seq_len;
            self.sequence = crate::utils::rev_comp_try(&self.sequence, lib_dir)?;
            upstream = if ul > 0 {
                substr(&self.sequence, 0, ul).to_vec()
            } else {
                B::new()
            };
            downstream = substr_from(&self.sequence, ul + src_seq_len).to_vec();
            trna_seq = substr(&self.sequence, ul, src_seq_len).to_vec();
        }
        trna.seq = trna_seq;
        trna.upstream = upstream;
        trna.downstream = downstream;
        Ok(true)
    }
}

/// `write_fasta`: ">name desc" and the sequence in lines of 60.
pub fn write_fasta(out: &mut B, name: &[u8], desc: &[u8], seq: &[u8]) {
    out.push(b'>');
    out.extend_from_slice(name);
    out.push(b' ');
    out.extend_from_slice(desc);
    out.push(b'\n');
    for chunk in seq.chunks(60) {
        out.extend_from_slice(chunk);
        out.push(b'\n');
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn key_sources() {
        assert_eq!(key_regex_source(b"feat_s*"), b"feat_s\\S*");
        assert_eq!(key_regex_source(b"a?b.c"), b"a\\Sb\\.c");
        let r = crate::perl::re(&perl_key_to_regex(&key_regex_source(
            b"weird:chars;=#()[]{}%+",
        )));
        assert!(r.is_match(b"weird:chars;=#()[]{}%+"));
        let r = crate::perl::re(&format!(
            "^{}$",
            perl_key_to_regex(&key_regex_source(b"name|with|pipes"))
        ));
        assert!(r.is_match(b"name|with|pipes"));
        assert!(!r.is_match(b"name"));
    }

    #[test]
    fn fasta_lines() {
        let mut v = B::new();
        write_fasta(&mut v, b"s.t000001", b"", &[b'A'; 61]);
        assert_eq!(v.len(), ">s.t000001 \n".len() + 61 + 62 - 60);
    }
}
