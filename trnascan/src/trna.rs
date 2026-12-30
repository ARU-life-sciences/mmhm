//! A tRNA prediction (tRNA.pm). Scores are kept as Perl keeps them, as the text they were read
//! from ("75.3") or as Perl prints a number it computed; coordinates as integers.
//!
//! Anticodon positions, introns, domain-model scores and isotype-model hits are shared between
//! a tRNA and its `copy` (Perl copies the references), so changing one through a copy changes
//! the other, as in tRNAscan-SE.

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::rc::Rc;

pub type B = Vec<u8>;
pub type Shared<T> = Rc<RefCell<T>>;

pub fn shared<T>(t: T) -> Shared<T> {
    Rc::new(RefCell::new(t))
}

#[derive(Clone, Debug, Default)]
pub struct AcPos {
    pub rel_start: i64,
    pub rel_end: i64,
}

#[derive(Clone, Debug, Default)]
pub struct Intron {
    pub rel_start: i64,
    pub rel_end: i64,
    pub start: i64,
    pub end: i64,
    pub typ: B,
    pub seq: B,
}

#[derive(Clone, Debug, Default)]
pub struct DomModel {
    pub score: B,
    pub mat_score: B,
    pub hmm_score: B,
    pub ss_score: B,
}

#[derive(Clone, Debug, Default)]
pub struct ModelHit {
    pub typ: B,
    pub model: B,
    pub score: B,
    pub ss: B,
}

#[derive(Clone, Debug)]
pub struct Trna {
    pub seqname: B,
    pub ordered_seqname: i64,
    pub start: i64,
    pub end: i64,
    pub strand: B,
    pub start2: B,
    pub end2: B,
    pub strand2: B,
    pub start3: B,
    pub end3: B,
    pub strand3: B,
    pub position: i64,
    pub id: i64,
    pub trnascan_id: B,
    pub isotype: B,
    pub anticodon: B,
    pub ac_pos: Vec<Shared<AcPos>>,
    pub introns: Vec<Shared<Intron>>,
    pub model: B,
    pub score: B,
    pub mat_score: B,
    pub hmm_score: B,
    pub ss_score: B,
    pub domain: BTreeMap<B, Shared<DomModel>>,
    pub seq: B,
    pub mat_seq: B,
    pub mat_ss: B,
    pub ss: B,
    pub pseudo: i64,
    pub trunc: B,
    pub category: B,
    pub upstream: B,
    pub downstream: B,
    pub hit_source: B,
    /// a sequence number in the first pass, the sequence name after the second
    pub src_seqid: B,
    pub src_seqlen: i64,
    pub multi_models: Vec<Shared<ModelHit>>,
    pub note: B,
}

impl Default for Trna {
    fn default() -> Trna {
        Trna {
            seqname: B::new(),
            ordered_seqname: 0,
            start: 0,
            end: 0,
            strand: B::new(),
            start2: b"0".to_vec(),
            end2: b"0".to_vec(),
            strand2: B::new(),
            start3: b"0".to_vec(),
            end3: b"0".to_vec(),
            strand3: B::new(),
            position: 0,
            id: 0,
            trnascan_id: B::new(),
            isotype: B::new(),
            anticodon: B::new(),
            ac_pos: Vec::new(),
            introns: Vec::new(),
            model: B::new(),
            score: b"0".to_vec(),
            mat_score: b"0".to_vec(),
            hmm_score: b"0".to_vec(),
            ss_score: b"0".to_vec(),
            domain: BTreeMap::new(),
            seq: B::new(),
            mat_seq: B::new(),
            mat_ss: B::new(),
            ss: B::new(),
            pseudo: 0,
            trunc: B::new(),
            category: B::new(),
            upstream: B::new(),
            downstream: B::new(),
            hit_source: B::new(),
            src_seqid: b"0".to_vec(),
            src_seqlen: 0,
            multi_models: Vec::new(),
            note: B::new(),
        }
    }
}

impl Trna {
    pub fn new() -> Trna {
        Trna::default()
    }

    /// `clear`: every field back to its default, with new (unshared) lists.
    pub fn clear(&mut self) {
        *self = Trna::default();
    }

    /// `copy`: every field from `o`; lists are new, their entries shared with `o`.
    pub fn copy_from(&mut self, o: &Trna) {
        *self = o.clone();
    }

    /// `len` (a span of one base or more, so there is no `is_empty`)
    #[allow(clippy::len_without_is_empty)]
    pub fn len(&self) -> i64 {
        if self.start < self.end {
            self.end - self.start + 1
        } else {
            self.start - self.end + 1
        }
    }

    pub fn add_ac_pos(&mut self, rel_start: i64, rel_end: i64) {
        self.ac_pos.push(shared(AcPos { rel_start, rel_end }));
    }

    pub fn remove_ac_pos(&mut self, i: i64) {
        if i >= 0 && (i as usize) < self.ac_pos.len() {
            self.ac_pos.remove(i as usize);
        }
    }

    /// `add_rel_intron`: an intron at positions relative to the tRNA.
    pub fn add_rel_intron(&mut self, rel_start: i64, rel_end: i64, typ: &[u8], seq: &[u8]) {
        let (start, end) = if self.strand == b"+" {
            (self.start + rel_start - 1, self.start + rel_end - 1)
        } else {
            (self.end - rel_end + 1, self.end - rel_start + 1)
        };
        self.add_intron(rel_start, rel_end, start, end, typ, seq);
    }

    /// `add_intron` (the sequence upper-cased).
    pub fn add_intron(
        &mut self,
        rel_start: i64,
        rel_end: i64,
        start: i64,
        end: i64,
        typ: &[u8],
        seq: &[u8],
    ) {
        self.introns.push(shared(Intron {
            rel_start,
            rel_end,
            start,
            end,
            typ: typ.to_vec(),
            seq: crate::perl::uc(seq),
        }));
    }

    /// `set_intron`: changes the intron in place (seen by copies sharing it).
    pub fn set_intron(&mut self, i: usize, rel_start: i64, rel_end: i64, typ: &[u8], seq: &[u8]) {
        let plus = self.strand == b"+";
        let (s, e) = (self.start, self.end);
        let mut it = self.introns[i].borrow_mut();
        it.rel_start = rel_start;
        it.rel_end = rel_end;
        it.typ = typ.to_vec();
        it.seq = seq.to_vec();
        if plus {
            it.start = s + rel_start - 1;
            it.end = s + rel_end - 1;
        } else {
            it.end = e - rel_start + 1;
            it.start = e - rel_end + 1;
        }
    }

    pub fn remove_intron(&mut self, i: i64) {
        if i >= 0 && (i as usize) < self.introns.len() {
            self.introns.remove(i as usize);
        }
    }

    /// `sort_introns`: by relative start (stable).
    pub fn sort_introns(&mut self) {
        self.introns.sort_by_key(|a| a.borrow().rel_start);
    }

    /// `merge_introns`: adjacent introns joined into one.
    pub fn merge_introns(&mut self) {
        let mut last_end: i64 = -1;
        self.sort_introns();
        let mut slots: Vec<Option<Shared<Intron>>> =
            self.introns.iter().cloned().map(Some).collect();
        let plus = self.strand == b"+";
        for ct in 0..slots.len() {
            // an undef entry reads as 0 in Perl
            let rs = slots[ct].as_ref().map_or(0, |i| i.borrow().rel_start);
            if last_end == rs - 1 {
                let cur = slots[ct].clone().unwrap();
                let prev = if ct > 0 {
                    slots[ct - 1].clone()
                } else {
                    slots.last().cloned().flatten()
                };
                let (prs, pstart, pend, ptype) = match &prev {
                    Some(p) => {
                        let p = p.borrow();
                        (p.rel_start, p.start, p.end, p.typ.clone())
                    }
                    None => (0, 0, 0, B::new()),
                };
                {
                    let mut c = cur.borrow_mut();
                    c.rel_start = prs;
                    if plus {
                        c.start = pstart;
                    } else {
                        c.end = pend;
                    }
                    if ptype == b"CI" {
                        c.typ = b"CI".to_vec();
                    }
                }
                if ct > 0 {
                    slots[ct - 1] = None;
                } else {
                    let n = slots.len();
                    slots[n - 1] = None;
                }
            }
            last_end = slots[ct].as_ref().map_or(0, |i| i.borrow().rel_end);
        }
        self.introns = slots.into_iter().flatten().collect();
    }

    /// `get_intron_seq`
    pub fn intron_seq(&self, i: usize) -> B {
        match self.introns.get(i) {
            Some(it) => {
                let it = it.borrow();
                crate::perl::uc(crate::perl::substr(
                    &self.seq,
                    it.rel_start - 1,
                    it.rel_end - it.rel_start + 1,
                ))
            }
            None => B::new(),
        }
    }

    /// `set_domain_model`: a new entry (not shared with copies made before).
    pub fn set_domain_model(&mut self, alg: &[u8], score: &[u8]) {
        self.domain.insert(
            alg.to_vec(),
            shared(DomModel {
                score: score.to_vec(),
                mat_score: b"0".to_vec(),
                hmm_score: b"0".to_vec(),
                ss_score: b"0".to_vec(),
            }),
        );
    }

    pub fn domain_model(&self, alg: &[u8]) -> Option<DomModel> {
        self.domain.get(alg).map(|d| d.borrow().clone())
    }

    /// `update_domain_model`: in place, if the entry exists.
    pub fn update_domain_model(&self, alg: &[u8], score: &[u8], mat: &[u8], hmm: &[u8], ss: &[u8]) {
        if let Some(d) = self.domain.get(alg) {
            let mut d = d.borrow_mut();
            d.score = score.to_vec();
            d.mat_score = mat.to_vec();
            d.hmm_score = hmm.to_vec();
            d.ss_score = ss.to_vec();
        }
    }

    /// `set_default_scores`: score and mat_score from the COVE entry if there is one, else
    /// Infernal's; hmm and ss scores from Infernal's if there is one, else COVE's.
    pub fn set_default_scores(&mut self) {
        let get = |k: &[u8]| self.domain.get(k).map(|d| d.borrow().clone());
        let cove = get(b"cove");
        let inf = get(b"infernal");
        let (s, m) = match (&cove, &inf) {
            (Some(c), _) => (c.score.clone(), c.mat_score.clone()),
            (None, Some(i)) => (i.score.clone(), i.mat_score.clone()),
            (None, None) => (B::new(), B::new()),
        };
        let (h, ss) = match (&inf, &cove) {
            (Some(i), _) => (i.hmm_score.clone(), i.ss_score.clone()),
            (None, Some(c)) => (c.hmm_score.clone(), c.ss_score.clone()),
            (None, None) => (B::new(), B::new()),
        };
        self.score = s;
        self.mat_score = m;
        self.hmm_score = h;
        self.ss_score = ss;
    }

    /// `set_mature_tRNA`: the sequence (and structure) without the introns.
    pub fn set_mature_trna(&mut self) {
        use crate::perl::{substr, substr_from};
        let set_ss = self.mat_ss.is_empty();
        if !self.mat_seq.is_empty() {
            return;
        }
        if self.introns.is_empty() {
            self.mat_seq = self.seq.clone();
            self.mat_ss = self.ss.clone();
            return;
        }
        let its: Vec<Intron> = self.introns.iter().map(|i| i.borrow().clone()).collect();
        for i in 0..its.len() {
            if i == 0 {
                self.mat_seq = substr(&self.seq, 0, its[0].rel_start - 1).to_vec();
                if set_ss {
                    self.mat_ss = substr(&self.ss, 0, its[0].rel_start - 1).to_vec();
                }
            } else {
                let off = its[i - 1].rel_end;
                let len = its[i].rel_start - its[i - 1].rel_end - 1;
                let a = substr(&self.seq, off, len).to_vec();
                self.mat_seq.extend_from_slice(&a);
                if set_ss {
                    let b = substr(&self.ss, off, len).to_vec();
                    self.mat_ss.extend_from_slice(&b);
                }
            }
        }
        let last = its[its.len() - 1].rel_end;
        let a = substr_from(&self.seq, last).to_vec();
        self.mat_seq.extend_from_slice(&a);
        if set_ss {
            let b = substr_from(&self.ss, last).to_vec();
            self.mat_ss.extend_from_slice(&b);
        }
    }

    pub fn is_pseudo(&self) -> bool {
        self.pseudo != 0
    }

    pub fn is_trunc(&self) -> bool {
        !self.trunc.is_empty()
    }

    pub fn add_model_hit(&mut self, typ: &[u8], model: &[u8], score: &[u8], ss: &[u8]) {
        self.multi_models.push(shared(ModelHit {
            typ: typ.to_vec(),
            model: model.to_vec(),
            score: score.to_vec(),
            ss: ss.to_vec(),
        }));
    }

    /// `sort_multi_models("model")`: by type then model name.
    pub fn sort_models_by_name(&mut self) {
        self.multi_models.sort_by(|a, b| {
            let (a, b) = (a.borrow(), b.borrow());
            a.typ.cmp(&b.typ).then_with(|| a.model.cmp(&b.model))
        });
    }

    /// `sort_multi_models("score")`: best score first (stable).
    pub fn sort_models_by_score(&mut self) {
        self.multi_models.sort_by(|a, b| {
            let (a, b) = (a.borrow(), b.borrow());
            crate::perl::cmp_num(crate::perl::num(&b.score), crate::perl::num(&a.score))
        });
    }

    /// `get_model_hit(type, model)`: (model, score, ss), or ("", "0", "") if missing; a binary
    /// search, so the hits must be sorted by name.
    pub fn model_hit(&self, typ: &[u8], name: &[u8]) -> (B, B, B) {
        let (mut l, mut u) = (0i64, self.multi_models.len() as i64 - 1);
        while l <= u {
            let i = (l + u) / 2;
            let m = self.multi_models[i as usize].borrow();
            let c = m
                .typ
                .as_slice()
                .cmp(typ)
                .then_with(|| m.model.as_slice().cmp(name));
            match c {
                std::cmp::Ordering::Less => l = i + 1,
                std::cmp::Ordering::Greater => u = i - 1,
                std::cmp::Ordering::Equal => {
                    return (m.model.clone(), m.score.clone(), m.ss.clone());
                }
            }
        }
        (B::new(), b"0".to_vec(), B::new())
    }

    /// `get_highest_score_model`: (type, model, score, ss); sorts the hits by score.
    pub fn highest_score_model(&mut self) -> (B, B, B, B) {
        if self.multi_models.is_empty() {
            return (b"None".to_vec(), b"None".to_vec(), b"0".to_vec(), B::new());
        }
        self.sort_models_by_score();
        let m = self.multi_models[0].borrow();
        (
            m.typ.clone(),
            m.model.clone(),
            m.score.clone(),
            m.ss.clone(),
        )
    }
}
