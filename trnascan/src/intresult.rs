//! The intermediate result file of the second pass (IntResultFile.pm): one tab-separated line
//! per tRNA. Kept in memory, but written and read back as text, so that what the text loses (a
//! negative anticodon position, say) is lost here too.

use std::cmp::Ordering;

use crate::io::line_at;
use crate::perl::{chomp, num, split_byte};
use crate::trna::{B, Trna};

pub const HEADER: &[u8] = b"seqname\tordered_seqname\tid\ttRNAscan_id\tstart\tend\tstrand\tstart2\tend2\tstrand2\tstart3\tend3\tstrand3\tposition\tisotype\tanticodon\tac_pos\tintron\tmodel\tscore\tmat_score\thmm_score\tss_score\tcove_score\tcove_mat_score\tcove_hmm_score\tcove_ss_score\tinf_score\tinf_mat_score\tinf_hmm_score\tinf_ss_score\tpseudo\ttrunc\tcategory\thit_source\tsrc_seqid\tsrc_seq_len\tseq\tmat_seq\tss\tmat_ss\n";

/// An index entry: file position, strand, ordered sequence number, start, end; or (for the
/// tRNAscan_id index) file position and that id in `id`.
#[derive(Clone, Debug, Default)]
pub struct Idx {
    pub pos: usize,
    pub strand: B,
    pub ordered: B,
    pub start: B,
    pub end: B,
    pub id: B,
}

#[derive(Default)]
pub struct IntResults {
    pub file_name: B,
    pub text: B,
    pub indexes: Vec<Idx>,
}

fn n(b: &[u8]) -> f64 {
    num(b)
}

fn ncmp(a: &[u8], b: &[u8]) -> Ordering {
    n(a).partial_cmp(&n(b)).unwrap_or(Ordering::Equal)
}

/// `sort_by_tRNAscanSE_output` of IntResultFile.pm
pub fn cmp_output(a: &Idx, b: &Idx) -> Ordering {
    if (a.strand == b.strand && a.strand == b"+") || a.strand != b.strand {
        ncmp(&a.ordered, &b.ordered)
            .then(a.strand.cmp(&b.strand))
            .then(ncmp(&a.start, &b.start))
    } else if a.strand == b.strand && a.strand == b"-" {
        ncmp(&a.ordered, &b.ordered)
            .then(b.strand.cmp(&a.strand))
            .then(ncmp(&b.end, &a.end))
    } else {
        Ordering::Equal
    }
}

fn put_i(o: &mut B, x: i64) {
    o.extend_from_slice(x.to_string().as_bytes());
}

/// The line `write_tRNA` prints for `t`.
pub fn trna_line(t: &Trna) -> B {
    let mut o = B::new();
    let tab = |o: &mut B| o.push(b'\t');
    o.extend_from_slice(&t.seqname);
    tab(&mut o);
    put_i(&mut o, t.ordered_seqname);
    tab(&mut o);
    put_i(&mut o, t.id);
    tab(&mut o);
    o.extend_from_slice(&t.trnascan_id);
    tab(&mut o);
    put_i(&mut o, t.start);
    tab(&mut o);
    put_i(&mut o, t.end);
    tab(&mut o);
    for f in [
        &t.strand, &t.start2, &t.end2, &t.strand2, &t.start3, &t.end3, &t.strand3,
    ] {
        o.extend_from_slice(f);
        tab(&mut o);
    }
    put_i(&mut o, t.position);
    tab(&mut o);
    o.extend_from_slice(&t.isotype);
    tab(&mut o);
    o.extend_from_slice(&t.anticodon);
    tab(&mut o);
    for a in &t.ac_pos {
        let a = a.borrow();
        put_i(&mut o, a.rel_start);
        o.push(b'-');
        put_i(&mut o, a.rel_end);
        o.push(b';');
    }
    tab(&mut o);
    for i in &t.introns {
        let i = i.borrow();
        put_i(&mut o, i.rel_start);
        o.push(b'-');
        put_i(&mut o, i.rel_end);
        o.push(b',');
        put_i(&mut o, i.start);
        o.push(b'-');
        put_i(&mut o, i.end);
        o.push(b',');
        o.extend_from_slice(&i.typ);
        o.push(b',');
        o.extend_from_slice(&i.seq);
        o.push(b';');
    }
    tab(&mut o);
    for f in [&t.model, &t.score, &t.mat_score, &t.hmm_score, &t.ss_score] {
        o.extend_from_slice(f);
        tab(&mut o);
    }
    for alg in [&b"cove"[..], b"infernal"] {
        match t.domain.get(alg) {
            Some(d) => {
                let d = d.borrow();
                for f in [&d.score, &d.mat_score, &d.hmm_score, &d.ss_score] {
                    o.extend_from_slice(f);
                    tab(&mut o);
                }
            }
            None => o.extend_from_slice(b"\t\t\t\t"),
        }
    }
    put_i(&mut o, t.pseudo);
    tab(&mut o);
    for f in [&t.trunc, &t.category, &t.hit_source, &t.src_seqid] {
        o.extend_from_slice(f);
        tab(&mut o);
    }
    put_i(&mut o, t.src_seqlen);
    tab(&mut o);
    for f in [&t.seq, &t.mat_seq, &t.ss, &t.mat_ss] {
        o.extend_from_slice(f);
        tab(&mut o);
    }
    o.extend_from_slice(&t.note);
    o.push(b'\n');
    o
}

/// `^(\d+)-(\d+)$`
fn pair(s: &[u8]) -> Option<(i64, i64)> {
    let s = s.strip_suffix(b"\n").unwrap_or(s);
    let d = memchr::memchr(b'-', s)?;
    let (a, b) = (&s[..d], &s[d + 1..]);
    let digits = |x: &[u8]| !x.is_empty() && x.iter().all(u8::is_ascii_digit);
    if digits(a) && digits(b) {
        Some((num(a) as i64, num(b) as i64))
    } else {
        None
    }
}

/// `get_tRNA` of a line.
pub fn parse_trna(line: &[u8], t: &mut Trna) {
    t.clear();
    let mut line = line.to_vec();
    chomp(&mut line);
    let c = split_byte(&line, b'\t', true);
    let col = |i: usize| c.get(i).cloned().unwrap_or_default();
    let int = |i: usize| num(&col(i)) as i64;
    t.seqname = col(0);
    t.ordered_seqname = int(1);
    t.id = int(2);
    t.trnascan_id = col(3);
    t.start = int(4);
    t.end = int(5);
    t.strand = col(6);
    t.start2 = col(7);
    t.end2 = col(8);
    t.strand2 = col(9);
    t.start3 = col(10);
    t.end3 = col(11);
    t.strand3 = col(12);
    t.position = int(13);
    t.isotype = col(14);
    t.anticodon = col(15);
    for a in split_byte(&col(16), b';', false) {
        if let Some((s, e)) = pair(&a) {
            t.add_ac_pos(s, e);
        }
    }
    if !col(17).is_empty() {
        for i in split_byte(&col(17), b';', false) {
            let parts = split_byte(&i, b',', true);
            let part = |k: usize| parts.get(k).cloned().unwrap_or_default();
            let (rs, re_) = pair(&part(0)).unwrap_or((0, 0));
            let (s, e) = pair(&part(1)).unwrap_or((0, 0));
            t.add_intron(rs, re_, s, e, &part(2), &part(3));
        }
    }
    t.model = col(18);
    t.score = col(19);
    t.mat_score = col(20);
    t.hmm_score = col(21);
    t.ss_score = col(22);
    if !col(23).is_empty() {
        t.set_domain_model(b"cove", &col(23));
        t.update_domain_model(b"cove", &col(23), &col(24), &col(25), &col(26));
    }
    if !col(27).is_empty() {
        t.set_domain_model(b"infernal", &col(27));
        t.update_domain_model(b"infernal", &col(27), &col(28), &col(29), &col(30));
    }
    t.pseudo = int(31);
    t.trunc = col(32);
    t.category = col(33);
    t.hit_source = col(34);
    t.src_seqid = col(35);
    t.src_seqlen = int(36);
    t.seq = col(37);
    t.mat_seq = col(38);
    t.ss = col(39);
    t.mat_ss = col(40);
    t.note = col(41);
}

impl IntResults {
    /// `open_file("write")`: the file emptied, the header written.
    pub fn open_write(&mut self) {
        self.text = HEADER.to_vec();
    }

    pub fn clear_index(&mut self) {
        self.indexes.clear();
    }

    pub fn count(&self) -> usize {
        self.indexes.len()
    }

    /// `write_tRNA`
    pub fn write_trna(&mut self, t: &Trna) {
        self.indexes.push(Idx {
            pos: self.text.len(),
            strand: t.strand.clone(),
            ordered: t.ordered_seqname.to_string().into_bytes(),
            start: t.start.to_string().into_bytes(),
            end: t.end.to_string().into_bytes(),
            id: B::new(),
        });
        let l = trna_line(t);
        self.text.extend_from_slice(&l);
    }

    /// `get_tRNA(pos)`
    pub fn get_trna(&self, pos: usize, t: &mut Trna) {
        let line = line_at(&self.text, pos).map(|(l, _)| l).unwrap_or(b"");
        parse_trna(line, t);
    }

    fn data_lines(&self) -> Vec<(usize, Vec<B>)> {
        let mut v = Vec::new();
        let Some((_, mut pos)) = line_at(&self.text, 0) else {
            return v;
        };
        while let Some((line, next)) = line_at(&self.text, pos) {
            v.push((pos, split_byte(line, b'\t', false)));
            pos = next;
        }
        v
    }

    /// `sort_records("tRNAscan_id")`
    pub fn sort_by_trnascan_id(&mut self) {
        let mut idx: Vec<Idx> = self
            .data_lines()
            .into_iter()
            .map(|(pos, c)| Idx {
                pos,
                id: c.get(3).cloned().unwrap_or_default(),
                ..Idx::default()
            })
            .collect();
        idx.sort_by(|a, b| a.id.cmp(&b.id));
        self.indexes = idx;
    }

    /// `sort_records("tRNAscanSE_output")`
    pub fn sort_by_output(&mut self) {
        let mut idx: Vec<Idx> = self
            .data_lines()
            .into_iter()
            .map(|(pos, c)| {
                let col = |i: usize| c.get(i).cloned().unwrap_or_default();
                Idx {
                    pos,
                    strand: col(6),
                    ordered: col(1),
                    start: col(4),
                    end: col(5),
                    id: B::new(),
                }
            })
            .collect();
        idx.sort_by(cmp_output);
        self.indexes = idx;
    }

    /// `sort_records("bed_output")`
    pub fn sort_bed(&mut self) {
        self.indexes
            .sort_by(|a, b| ncmp(&a.ordered, &b.ordered).then(ncmp(&a.start, &b.start)));
    }

    /// `bsearch_tRNAscan_id`: the index entry, or -1.
    pub fn bsearch_trnascan_id(&self, x: &[u8]) -> i64 {
        let (mut l, mut u) = (0i64, self.indexes.len() as i64 - 1);
        while l <= u {
            let i = (l + u) / 2;
            let id = self.indexes[i as usize].id.as_slice();
            if id < x {
                l = i + 1;
            } else if id > x {
                u = i - 1;
            } else {
                return i;
            }
        }
        -1
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip_loses_negative_positions() {
        let mut t = Trna::new();
        t.seqname = b"chr1".to_vec();
        t.start = 10;
        t.end = 80;
        t.strand = b"+".to_vec();
        t.add_ac_pos(-1, 1);
        t.add_ac_pos(34, 36);
        t.set_domain_model(b"infernal", b"55.3");
        let l = trna_line(&t);
        let mut u = Trna::new();
        parse_trna(&l, &mut u);
        assert_eq!(u.ac_pos.len(), 1);
        assert_eq!(u.ac_pos[0].borrow().rel_start, 34);
        assert_eq!(trna_line(&u).len(), l.len() - 5);
        assert_eq!(u.domain_model(b"infernal").unwrap().score, b"55.3");
    }
}
