//! cmsearch reports as tRNAscan-SE reads them (CMscanResultFile.pm, ArrayCMscanResults.pm):
//! the hits found by its regular expressions in the alignment text, sorted, merged across the
//! models searched, and each hit's structure, sequence and model line taken from its
//! alignment.

use std::cmp::Ordering;
use std::sync::LazyLock;

use regex::bytes::Regex;

use crate::io::{line_at, lines_with_pos};
use crate::perl::{chomp, num, re, substr_from};
use crate::trna::B;
use crate::utils::seg_overlap;

pub static HIT: LazyLock<Regex> = LazyLock::new(|| {
    re(
        r"^\s+\(\d+\)\s+\S+\s+([e0-9.\-]+)\s+([0-9.\-]+)\s+\S+\s+\S+\s+(\d+)\s+(\d+)\s+\S+\s+(\d+)\s+(\d+)\s+([+-])\s+\S+\s+\S+\s+(\S+)\s+([0-9.]+)",
    )
});
static NAME: LazyLock<Regex> = LazyLock::new(|| re(r"^>>\s*(\S+)"));
static NC: LazyLock<Regex> = LazyLock::new(|| re(r"^(.+) NC\z"));
static CS: LazyLock<Regex> = LazyLock::new(|| re(r"^\s{5,}([(),<>._\-,\[\]\{\}\:\~]{1,250}) CS\z"));
static MODEL: LazyLock<Regex> =
    LazyLock::new(|| re(r"^\s+\S+\s+\d+\s+([a-zA-Z.0-9><\[\]*]{1,250})\s+\d+"));
static SEQ1: LazyLock<Regex> = LazyLock::new(|| re(r"^\s+\S+\s+\d+\s+([a-zA-Z\-]{1,250})\s+\d+"));
static SEQ2: LazyLock<Regex> = LazyLock::new(|| re(r"^\s+\S+\s+\-\s+([a-zA-Z\-]{1,250})\s+\-"));

/// A hit of a report: where its `>>` line is, target, start, end (start < end on both
/// strands, as tRNAscan-SE swaps them), strand, score, truncation ("" for "no").
#[derive(Clone, Debug)]
pub struct Rec {
    pub pos: usize,
    pub name: B,
    pub start: B,
    pub end: B,
    pub strand: B,
    pub score: B,
    pub trunc: B,
}

/// The comparator `sort_by_tRNAscanSE_output` (name, strand, then start up on the plus strand
/// or end down on the minus strand, then score down).
#[allow(clippy::too_many_arguments)]
pub fn cmp_output(
    an: &[u8],
    ast: &[u8],
    astart: &[u8],
    aend: &[u8],
    asc: &[u8],
    bn: &[u8],
    bst: &[u8],
    bstart: &[u8],
    bend: &[u8],
    bsc: &[u8],
) -> Ordering {
    if (ast == bst && ast == b"+") || ast != bst {
        an.cmp(bn)
            .then(ast.cmp(bst))
            .then(
                num(astart)
                    .partial_cmp(&num(bstart))
                    .unwrap_or(Ordering::Equal),
            )
            .then(num(bsc).partial_cmp(&num(asc)).unwrap_or(Ordering::Equal))
    } else if ast == bst && ast == b"-" {
        an.cmp(bn)
            .then(bst.cmp(ast))
            .then(num(bend).partial_cmp(&num(aend)).unwrap_or(Ordering::Equal))
            .then(num(bsc).partial_cmp(&num(asc)).unwrap_or(Ordering::Equal))
    } else {
        Ordering::Equal
    }
}

fn cmp_rec(a: &Rec, b: &Rec) -> Ordering {
    cmp_output(
        &a.name, &a.strand, &a.start, &a.end, &a.score, &b.name, &b.strand, &b.start, &b.end,
        &b.score,
    )
}

/// One cmsearch report (`CMscanResultFile`).
pub struct ReportFile {
    pub text: B,
    pub typ: B,
    pub indexes: Vec<Rec>,
}

impl ReportFile {
    pub fn new(text: B, typ: &[u8]) -> ReportFile {
        ReportFile {
            text,
            typ: typ.to_vec(),
            indexes: Vec::new(),
        }
    }

    /// `sort_cmsearch_records`
    pub fn sort_cmsearch_records(&mut self) {
        let mut recs = Vec::new();
        let mut start: B = b"0".to_vec();
        let mut name = B::new();
        let mut pos = 0usize;
        for (filepos, line) in lines_with_pos(&self.text) {
            if memchr::memmem::find(line, b"Hit alignments:").is_some() {
                start = b"1".to_vec();
            }
            if !start.is_empty() && start != b"0" {
                if let Some(c) = NAME.captures(line) {
                    name = c[1].to_vec();
                    pos = filepos;
                } else if let Some(c) = HIT.captures(line) {
                    let score = c[2].to_vec();
                    let mut s = c[5].to_vec();
                    let mut e = c[6].to_vec();
                    let strand = c[7].to_vec();
                    let mut trunc = c[8].to_vec();
                    if strand == b"-" {
                        std::mem::swap(&mut s, &mut e);
                    }
                    if trunc == b"no" {
                        trunc.clear();
                    }
                    start = s.clone();
                    recs.push(Rec {
                        pos,
                        name: name.clone(),
                        start: s,
                        end: e,
                        strand,
                        score,
                        trunc,
                    });
                }
            }
        }
        recs.sort_by(cmp_rec);
        self.indexes = recs;
    }

    /// `get_cmsearch_record(pos, format)`: (ss, seq, model, nc).
    pub fn get_cmsearch_record(&self, filepos: usize, format: bool) -> (B, B, B, B) {
        let text = &self.text;
        let mut name_seen = false;
        let (mut ss, mut seq, mut model, mut nc, mut nc_line) =
            (B::new(), B::new(), B::new(), B::new(), B::new());
        let mut pos = filepos;
        let next = |pos: &mut usize| -> Option<B> {
            let (l, n) = line_at(text, *pos)?;
            *pos = n;
            Some(l.to_vec())
        };
        while let Some(mut line) = next(&mut pos) {
            chomp(&mut line);
            if memchr::memmem::find(&line, b"Internal CM pipeline").is_some() {
                break;
            } else if let Some(_c) = NAME.captures(&line) {
                if name_seen {
                    break;
                }
                name_seen = true;
            } else if HIT.is_match(&line) {
                // score and coordinates are read again but not used
            } else if let Some(c) = NC.captures(&line) {
                nc_line = c[1].to_vec();
            } else if let Some(c) = CS.captures(&line) {
                ss.extend_from_slice(&c[1]);
                let l = next(&mut pos).unwrap_or_default();
                if let Some(c) = MODEL.captures(&l) {
                    model.extend_from_slice(&c[1]);
                }
                let _ = next(&mut pos);
                let l = next(&mut pos).unwrap_or_default();
                let l = replace_star0(&l);
                let m = SEQ1.captures(&l).or_else(|| SEQ2.captures(&l));
                if let Some(c) = m {
                    let seq_line = c[1].to_vec();
                    seq.extend_from_slice(&seq_line);
                    nc.extend_from_slice(substr_from(
                        &nc_line,
                        nc_line.len() as i64 - seq_line.len() as i64,
                    ));
                }
                let _ = next(&mut pos);
            }
        }
        if format {
            let (s, q) = format_cmsearch_output(&ss, &seq, &nc);
            ss = s;
            seq = q;
        }
        (ss, seq, model, nc)
    }
}

/// `s/\*\[0\]\*/-----/g`
fn replace_star0(l: &[u8]) -> B {
    let mut out = B::with_capacity(l.len());
    let mut i = 0;
    while i < l.len() {
        if l[i..].starts_with(b"*[0]*") {
            out.extend_from_slice(b"-----");
            i += 5;
        } else {
            out.push(l[i]);
            i += 1;
        }
    }
    out
}

/// Perl's `substr($s, $i, 1)` for reading: "" past the end.
fn ch(s: &[u8], i: usize) -> Option<u8> {
    s.get(i).copied()
}

/// `fix_mismatch_ss`
pub fn fix_mismatch_ss(ss_in: &[u8], seq: &[u8], nc: &[u8]) -> B {
    let mut ss = ss_in.to_vec();
    for (i, &c) in nc.iter().enumerate() {
        if c == b'v' {
            if i < ss.len() {
                ss[i] = b'.';
            } else if i == ss.len() {
                ss.push(b'.');
            }
        }
    }
    let mut left: Vec<usize> = Vec::new();
    let mut right: Vec<usize> = Vec::new();
    // %pairs: left index -> right index (-1 unpaired)
    let mut pairs: Vec<i64> = Vec::new();
    for (pos, &c) in ss.iter().enumerate() {
        if c == b'<' || c == b'(' {
            left.push(pos);
            pairs.push(-1);
        } else if c == b'>' || c == b')' {
            right.push(pos);
            let mut li = left.len() as i64 - 1;
            while li > -1 && pairs[li as usize] > -1 {
                li -= 1;
            }
            if li > -1 && pairs[li as usize] == -1 {
                pairs[li as usize] = right.len() as i64 - 1;
            }
        }
    }
    // Perl visits the pairs in string order of the left index; each pair only reads the
    // sequence, so the order does not change the result. An unpaired left bracket is
    // checked against $right[-1], the last right bracket (or position 0, undef, if none).
    for (li, &ri) in pairs.iter().enumerate() {
        let rp = if ri >= 0 {
            right[ri as usize]
        } else {
            right.last().copied().unwrap_or(0)
        };
        let lb = ch(seq, left[li]).map(|c| c.to_ascii_uppercase());
        let rb = ch(seq, rp).map(|c| c.to_ascii_uppercase());
        let r = |x: u8| rb == Some(x);
        let bad = (lb == Some(b'A') && !r(b'U') && !r(b'T'))
            || (lb == Some(b'T') && !r(b'A') && !r(b'G'))
            || (lb == Some(b'U') && !r(b'A') && !r(b'G'))
            || (lb == Some(b'G') && !r(b'C') && !r(b'U') && !r(b'T'))
            || (lb == Some(b'C') && !r(b'G'))
            || lb == Some(b'-')
            || rb == Some(b'-');
        if bad {
            set_char(&mut ss, left[li], b'.');
            set_char(&mut ss, rp, b'.');
        }
    }
    ss
}

fn set_char(s: &mut B, i: usize, c: u8) {
    if i < s.len() {
        s[i] = c;
    } else if i == s.len() {
        s.push(c);
    }
}

/// `format_cmsearch_output`: (ss, seq) without gaps, ss in tRNAscan-SE's brackets.
pub fn format_cmsearch_output(ss_in: &[u8], seq_in: &[u8], nc: &[u8]) -> (B, B) {
    let mut seq: B = seq_in
        .iter()
        .map(|&c| match c {
            b'U' => b'T',
            b'u' => b't',
            _ => c,
        })
        .collect();
    let mut ss = fix_mismatch_ss(ss_in, &seq, nc);
    for i in 0..seq.len() {
        if seq[i] == b'-' {
            seq[i] = b'*';
            if ss.len() > i {
                ss[i] = b'*';
            }
        }
    }
    seq.retain(|&c| c != b'*');
    ss.retain(|&c| c != b'*');
    for c in ss.iter_mut() {
        *c = match *c {
            b',' | b'_' | b'-' | b':' => b'.',
            b'>' | b')' => b'<',
            b'(' | b'<' => b'>',
            x => x,
        };
    }
    // '@' already in the structure becomes '<' too
    for c in ss.iter_mut() {
        if *c == b'@' {
            *c = b'<';
        }
    }
    while ss.len() < seq.len() {
        ss.push(b'.');
    }
    (ss, seq)
}

/// A line of the merged hit list (`write_merge_file`): the fields as tRNAscan-SE prints them.
#[derive(Clone, Debug)]
pub struct MergeHit {
    pub name: B,
    pub start: B,
    pub end: B,
    pub strand: B,
    pub score: B,
    pub trunc: B,
    pub ss: B,
    pub seq: B,
    pub model: B,
    pub nc: B,
    pub typ: B,
}

impl MergeHit {
    /// The fields as `split(/\t/, $line)` gives them back.
    pub fn columns(&self) -> Vec<B> {
        let mut line = B::new();
        for f in [
            &self.name,
            &self.start,
            &self.end,
            &self.strand,
            &self.score,
            &self.trunc,
            &self.ss,
            &self.seq,
            &self.model,
            &self.nc,
            &self.typ,
        ] {
            line.extend_from_slice(f);
            line.push(b'\t');
        }
        line.pop();
        crate::perl::split_byte(&line, b'\t', false)
    }
}

/// `ArrayCMscanResults`: the reports of the models searched for one batch of sequences.
#[derive(Default)]
pub struct ArrayResults {
    pub files: Vec<ReportFile>,
    /// (file index, record)
    pub indexes: Vec<(usize, Rec)>,
}

impl ArrayResults {
    pub fn add_file(&mut self, text: B, typ: &[u8]) -> usize {
        self.files.push(ReportFile::new(text, typ));
        self.files.len() - 1
    }

    /// `merge_result_file(file_idx, range)`
    pub fn merge_result_file(&mut self, idx: usize, range: i64) {
        // sort_cmsearch_records opens the report and reads it to the end
        crate::perl::errno_opened();
        crate::perl::errno_eof(&mut false);
        self.files[idx].sort_cmsearch_records();
        let recs = std::mem::take(&mut self.files[idx].indexes);
        if idx == 0 {
            self.indexes.extend(recs.into_iter().map(|r| (0, r)));
        } else {
            self.indexes.extend(recs.into_iter().map(|r| (idx, r)));
            self.indexes.sort_by(|a, b| cmp_rec(&a.1, &b.1));
        }
        self.merge_indexes(range);
    }

    fn merge_indexes(&mut self, range: i64) {
        let mut i = self.indexes.len() as i64 - 2;
        while i >= 0 {
            let iu = i as usize;
            let (a, b) = (&self.indexes[iu].1, &self.indexes[iu + 1].1);
            let overlap = a.name == b.name
                && seg_overlap(
                    num(&a.start) as i64,
                    num(&a.end) as i64,
                    num(&b.start) as i64,
                    num(&b.end) as i64,
                    range,
                );
            if overlap {
                if num(&a.score) >= num(&b.score) {
                    self.indexes.remove(iu + 1);
                } else {
                    self.indexes.remove(iu);
                }
            }
            i -= 1;
        }
    }

    pub fn count(&self) -> usize {
        self.indexes.len()
    }

    /// `write_merge_file(file, format)`: the merged hits with their alignments' parts.
    pub fn merge_hits(&self, format: bool) -> Vec<MergeHit> {
        self.indexes
            .iter()
            .map(|(fi, r)| {
                let f = &self.files[*fi];
                let (ss, seq, model, nc) = f.get_cmsearch_record(r.pos, format);
                MergeHit {
                    name: r.name.clone(),
                    start: r.start.clone(),
                    end: r.end.clone(),
                    strand: r.strand.clone(),
                    score: r.score.clone(),
                    trunc: r.trunc.clone(),
                    ss,
                    seq,
                    model,
                    nc,
                    typ: f.typ.clone(),
                }
            })
            .collect()
    }
}

/// A hit of a cmscan `--tblout` table: (model, target, start, end, strand, score).
#[derive(Clone, Debug)]
pub struct TabHit {
    pub model: B,
    pub seq: B,
    pub start: B,
    pub end: B,
    pub strand: B,
    pub score: B,
}

/// `sort_by_model`
fn cmp_model(a: &TabHit, b: &TabHit) -> Ordering {
    let n = |x: &[u8]| num(x);
    if (a.strand == b.strand && a.strand == b"+") || a.strand != b.strand {
        a.seq
            .cmp(&b.seq)
            .then(a.model.cmp(&b.model))
            .then(
                n(&b.score)
                    .partial_cmp(&n(&a.score))
                    .unwrap_or(Ordering::Equal),
            )
            .then(a.strand.cmp(&b.strand))
            .then(
                n(&a.start)
                    .partial_cmp(&n(&b.start))
                    .unwrap_or(Ordering::Equal),
            )
    } else if a.strand == b.strand && a.strand == b"-" {
        a.seq
            .cmp(&b.seq)
            .then(a.model.cmp(&b.model))
            .then(
                n(&b.score)
                    .partial_cmp(&n(&a.score))
                    .unwrap_or(Ordering::Equal),
            )
            .then(b.strand.cmp(&a.strand))
            .then(n(&b.end).partial_cmp(&n(&a.end)).unwrap_or(Ordering::Equal))
    } else {
        Ordering::Equal
    }
}

/// `get_next_tab_seq_hits` over a whole table: the hits of each target in turn, each group
/// sorted by `sort_by_model`.
pub fn tab_seq_hit_groups(text: &[u8]) -> Vec<Vec<TabHit>> {
    let ws = re(r"\s+");
    let mut groups: Vec<Vec<TabHit>> = Vec::new();
    let mut cur: Vec<TabHit> = Vec::new();
    let mut last_seq: B = B::new();
    for (_, line) in lines_with_pos(text) {
        let mut line = line.to_vec();
        chomp(&mut line);
        if line.first() == Some(&b'#') {
            continue;
        }
        let cols = crate::perl::split(&ws, &line);
        let col = |i: usize| cols.get(i).cloned().unwrap_or_default();
        let seq = col(3);
        if seq != last_seq {
            if !cur.is_empty() {
                cur.sort_by(cmp_model);
                groups.push(std::mem::take(&mut cur));
            }
            last_seq = seq.clone();
        }
        let (mut s, mut e) = (col(9), col(10));
        let strand = col(11);
        if strand == b"-" {
            std::mem::swap(&mut s, &mut e);
        }
        cur.push(TabHit {
            model: col(1),
            seq,
            start: s,
            end: e,
            strand,
            score: col(16),
        });
    }
    if !cur.is_empty() {
        cur.sort_by(cmp_model);
        groups.push(cur);
    }
    groups
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::perl::uc;

    #[test]
    fn formats_structure() {
        let (ss, seq) = format_cmsearch_output(b"(((,,<<__>>)))", b"GCGAAGCuuGCCGC", b"");
        assert_eq!(seq, b"GCGAAGCttGCCGC");
        assert_eq!(ss, b">>>..>>..<<<<<");
    }

    #[test]
    fn mismatched_pairs_are_dots() {
        // A-C is no pair: both ends become dots
        let ss = fix_mismatch_ss(b"<..>", b"AGGC", b"");
        assert_eq!(ss, b"....");
        let ss = fix_mismatch_ss(b"<..>", b"AGGU", b"");
        assert_eq!(ss, b"<..>");
        let ss = fix_mismatch_ss(b"<..>", b"AGGU", b"v...");
        assert_eq!(ss, b"...>");
    }

    #[test]
    fn uc_is_ascii() {
        assert_eq!(uc(b"ac\xe9"), b"AC\xe9");
    }
}
