//! The first-pass result file (FpScanResultFile.pm): the candidates of the first pass, one line
//! each, and the flanking-sequence file of the second pass. Kept in memory; written to disk too
//! when the user named it (-r).

use std::sync::LazyLock;

use regex::bytes::Regex;

use crate::Die;
use crate::io::{Io, line_at};
use crate::perl::{chomp, num, re, split_byte};
use crate::trna::{B, Trna};

static REC: LazyLock<Regex> = LazyLock::new(|| {
    re(r"^(\S+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\S+)\s+(\S+)\s+(\d+)\s+(\d+)\s+(\S+)\s+(\S+)")
});
static SEQINFO: LazyLock<Regex> = LazyLock::new(|| re(r"Type\tCodon\tSeqID\tSeqLen"));

pub const HEADER: &[u8] = b"Sequence\t\ttRNA Bounds\ttRNA\tAnti\t\nName     \ttRNA #\tBegin\tEnd\tType\tCodon\tSeqID\tSeqLen\tScore\n--------\t------\t-----\t---\t----\t-----\t-----\t------\t-----\n";

#[derive(Default)]
pub struct FpResult {
    pub file_name: B,
    pub flanking_file: B,
    /// the user named the file (-r): it is written to disk as well
    pub on_disk: bool,
    pub text: B,
    /// (file position, sequence name, candidates)
    pub indexes: Vec<(usize, B, usize)>,
    current_seq: i64,
    current_record: usize,
    /// the read position of `FILE_H`, and whether it is open
    pos: usize,
    open: bool,
    /// the handle's EOF flag (see `perl::errno_eof`)
    eof: bool,
    pub flanking: B,
    flank_pos: Option<usize>,
    flank_eof: bool,
    flank_writing: bool,
}

impl FpResult {
    pub fn new() -> FpResult {
        FpResult {
            current_seq: -1,
            ..FpResult::default()
        }
    }

    /// `init_fp_result_file`
    pub fn init(&mut self, io: &mut Io, file: &[u8], on_disk: bool) -> Result<(), Die> {
        self.file_name = file.to_vec();
        self.on_disk = on_disk;
        self.text.clear();
        if on_disk && let Ok(t) = std::fs::read(crate::io::path(file)) {
            self.text = t;
        }
        self.append(io, HEADER)
    }

    /// Appends to the file (`open_for_append`, print, close).
    pub fn append(&mut self, io: &mut Io, b: &[u8]) -> Result<(), Die> {
        if self.on_disk {
            io.append_once(&self.file_name.clone(), b)?;
        }
        self.text.extend_from_slice(b);
        Ok(())
    }

    pub fn get_hit_count(&self) -> usize {
        self.indexes.iter().map(|r| r.2).sum()
    }

    pub fn reset_current_seq(&mut self) {
        self.current_seq = -1;
        self.current_record = 0;
    }

    pub fn open_file(&mut self) {
        self.pos = 0;
        self.open = true;
        self.eof = false;
        crate::perl::errno_opened();
    }

    pub fn close_file(&mut self) {
        self.open = false;
    }

    /// `index_results`: Some(true) when the file has the SeqID and SeqLen columns.
    pub fn index_results(&mut self, seqinfo_flag: &mut bool) {
        let mut prev = B::new();
        let mut line_ct = 0usize;
        let mut pos = 0usize;
        while let Some((line, next)) = line_at(&self.text, pos) {
            if SEQINFO.is_match(line) {
                *seqinfo_flag = true;
            } else if let Some(c) = REC.captures(line) {
                let name = &c[1];
                if name != prev.as_slice() {
                    self.indexes.push((pos, name.to_vec(), 0));
                    if !prev.is_empty() {
                        let n = self.indexes.len();
                        self.indexes[n - 2].2 = line_ct;
                    }
                    prev = name.to_vec();
                    line_ct = 0;
                }
                line_ct += 1;
            }
            pos = next;
        }
        if !prev.is_empty() {
            let n = self.indexes.len();
            self.indexes[n - 1].2 = line_ct;
        }
    }

    /// `get_next_tRNA_candidate`: `trna` cleared, then set from the next candidate line of
    /// sequence `seq_ct` if there is one. `pad_mode`: -e or the Infernal first pass.
    pub fn get_next_trna_candidate(
        &mut self,
        io: &mut Io,
        padding: i64,
        pad_mode: bool,
        seqinfo_flag: bool,
        seq_ct: usize,
        trna: &mut Trna,
    ) {
        trna.clear();
        if self.current_seq != seq_ct as i64 {
            self.current_seq = seq_ct as i64;
            self.current_record = 0;
            if self.open {
                self.pos = self.indexes.get(seq_ct).map_or(0, |r| r.0);
                self.eof = false;
            }
        }
        let count = self.indexes.get(seq_ct).map_or(0, |r| r.2);
        if !self.open {
            return;
        }
        let Some((line, next)) = line_at(&self.text, self.pos) else {
            crate::perl::errno_eof(&mut self.eof);
            return;
        };
        let line = line.to_vec();
        self.pos = next;
        if self.current_record >= count {
            return;
        }
        if let Some(c) = REC.captures(&line) {
            trna.seqname = c[1].to_vec();
            trna.id = num(&c[2]) as i64;
            let mut id = trna.seqname.clone();
            id.extend_from_slice(b".t");
            id.extend_from_slice(&c[2]);
            trna.trnascan_id = id;
            trna.start = num(&c[3]) as i64;
            trna.end = num(&c[4]) as i64;
            trna.isotype = c[5].to_vec();
            trna.anticodon = c[6].to_vec();
            trna.src_seqid = c[7].to_vec();
            trna.src_seqlen = num(&c[8]) as i64;
            trna.score = c[9].to_vec();
            trna.model = c[10].to_vec();
            let end = c.get(0).unwrap().end();
            trna.hit_source = line[end..]
                .iter()
                .copied()
                .filter(|&b| !matches!(b, b' ' | b'\t' | b'\n' | b'\r' | b'\x0c'))
                .collect();
            if !seqinfo_flag {
                trna.src_seqid = b"0".to_vec();
            }
            if trna.end > trna.start {
                trna.strand = b"+".to_vec();
                if pad_mode && seqinfo_flag {
                    trna.start = 1.max(trna.start - padding);
                    trna.end = trna.src_seqlen.min(trna.end + padding);
                }
            } else {
                trna.strand = b"-".to_vec();
                if pad_mode && seqinfo_flag {
                    trna.start = trna.src_seqlen.min(trna.start + padding);
                    trna.end = 1.max(trna.end - padding);
                }
            }
            if trna.end == trna.start {
                let mut m = b"Error reading ".to_vec();
                m.extend_from_slice(&self.file_name);
                m.extend_from_slice(b": tRNA of length 0\n");
                io.err(&m);
            }
        }
        self.current_record += 1;
    }

    /// `open_flanking("write")`
    pub fn open_flanking_write(&mut self) {
        self.flanking.clear();
        self.flank_writing = true;
        crate::perl::errno_opened();
    }

    /// `open_flanking("read")`
    pub fn open_flanking_read(&mut self) {
        self.flank_pos = Some(0);
        self.flank_eof = false;
        self.flank_writing = false;
        crate::perl::errno_opened();
    }

    pub fn close_flanking(&mut self) {
        self.flank_writing = false;
        if self.flank_pos.is_some() {
            self.flank_pos = Some(usize::MAX);
        }
    }

    pub fn write_trna_flanking(&mut self, t: &Trna) {
        if !self.flank_writing {
            return;
        }
        let f = &mut self.flanking;
        f.extend_from_slice(&t.seqname);
        f.push(b'\t');
        f.extend_from_slice(t.id.to_string().as_bytes());
        f.push(b'\t');
        f.extend_from_slice(&t.seq);
        f.push(b'\t');
        f.extend_from_slice(&t.upstream);
        f.push(b'\t');
        f.extend_from_slice(&t.downstream);
        f.push(b'\n');
    }

    pub fn read_trna_flanking(&mut self, t: &mut Trna) {
        let Some(pos) = self.flank_pos else { return };
        let Some((line, next)) = line_at(&self.flanking, pos) else {
            if pos != usize::MAX {
                crate::perl::errno_eof(&mut self.flank_eof);
            }
            return;
        };
        let mut line = line.to_vec();
        self.flank_pos = Some(next);
        chomp(&mut line);
        let cols = split_byte(&line, b'\t', false);
        let col = |i: usize| cols.get(i).cloned().unwrap_or_default();
        if t.seqname == col(0) && t.id as f64 == num(&col(1)) {
            t.seq = col(2);
            t.upstream = col(3);
            t.downstream = col(4);
        }
    }
}
