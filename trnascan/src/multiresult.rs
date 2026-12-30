//! The isotype-model scores of the tRNAs of a sequence (MultiResultFile.pm): a header line of
//! model names, then a line per tRNA with its score for each model (empty when not found).
//! Kept in memory.

use crate::io::line_at;
use crate::perl::{chomp, split_byte};
use crate::trna::{B, Trna};
use crate::utils::pad_num;

#[derive(Default)]
pub struct MultiResults {
    pub text: B,
    /// the model names read by `read_models`; never cleared, as in tRNAscan-SE
    pub models: Vec<B>,
    /// (file position, tRNA id), sorted by id
    pub indexes: Vec<(usize, B)>,
    pos: usize,
    open: bool,
}

impl MultiResults {
    pub fn open_read(&mut self) {
        self.pos = 0;
        self.open = true;
    }

    pub fn close(&mut self) {
        self.open = false;
    }

    fn next_line(&mut self) -> Option<B> {
        if !self.open {
            return None;
        }
        let (l, n) = line_at(&self.text, self.pos)?;
        let mut l = l.to_vec();
        self.pos = n;
        chomp(&mut l);
        Some(l)
    }

    /// `get_line`
    pub fn get_line(&mut self) -> Option<B> {
        self.next_line()
    }

    /// `read_models`
    pub fn read_models(&mut self) {
        if let Some(l) = self.next_line() {
            let c = split_byte(&l, b'\t', false);
            for m in c.into_iter().skip(1) {
                self.models.push(m);
            }
        }
    }

    /// `get_next_record`: (id, line), or ("", "") at the end.
    pub fn get_next_record(&mut self) -> (B, B) {
        match self.next_line() {
            Some(l) => {
                let c = split_byte(&l, b'\t', false);
                (c.into_iter().next().unwrap_or_default(), l)
            }
            None => (B::new(), B::new()),
        }
    }

    /// `get_next_tRNA`: the next line's scores added to `t` if it is that tRNA's line.
    pub fn get_next_trna(&mut self, t: &mut Trna) {
        let Some(l) = self.next_line() else { return };
        let c = split_byte(&l, b'\t', true);
        let mut id = t.seqname.clone();
        id.extend_from_slice(b".t");
        id.extend_from_slice(&pad_num(t.id, 6));
        if c.first().is_some_and(|x| *x == id) {
            for (i, v) in c.iter().enumerate().skip(1) {
                if v.is_empty() {
                    continue;
                }
                let m = self.models.get(i - 1).cloned().unwrap_or_default();
                match m.strip_prefix(b"mito_") {
                    Some(rest)
                        if !rest.is_empty() && !rest.iter().any(|b| b.is_ascii_whitespace()) =>
                    {
                        t.add_model_hit(b"mito", rest, v, b"")
                    }
                    _ => t.add_model_hit(b"cyto", &m, v, b""),
                }
            }
        }
    }

    /// `get_tRNA(pos)`
    pub fn get_trna(&mut self, pos: usize, t: &mut Trna) {
        if self.open {
            self.pos = pos;
        }
        self.get_next_trna(t);
    }

    /// `sort_records("tRNAscan_id")`
    pub fn sort_by_id(&mut self) {
        let mut idx = Vec::new();
        if let Some((_, mut pos)) = line_at(&self.text, 0) {
            while let Some((line, next)) = line_at(&self.text, pos) {
                let c = split_byte(line, b'\t', false);
                idx.push((pos, c.into_iter().next().unwrap_or_default()));
                pos = next;
            }
        }
        idx.sort_by(|a: &(usize, B), b: &(usize, B)| a.1.cmp(&b.1));
        self.indexes = idx;
        self.open = false;
    }

    /// `bsearch_tRNAscan_id`
    pub fn bsearch(&self, x: &[u8]) -> i64 {
        let (mut l, mut u) = (0i64, self.indexes.len() as i64 - 1);
        while l <= u {
            let i = (l + u) / 2;
            let id = self.indexes[i as usize].1.as_slice();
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
