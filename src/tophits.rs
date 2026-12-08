//! The hit list (`p7_tophits.c`): one [`Hit`] per target that passed the pipeline, sorted with
//! HMMER's tie-breaks and thresholded once the search space is known.

use crate::domaindef::Domain;
use crate::pipeline::Thresholds;

/// One target's hit (`P7_HIT`), scores in bits.
#[derive(Clone, Debug)]
pub struct Hit {
    pub name: String,
    pub acc: Option<String>,
    pub desc: Option<String>,
    /// The target's position in the database, from 0.
    pub seqidx: usize,
    /// Target length (residues) and query length (nodes).
    pub l: usize,
    pub m: usize,
    pub sortkey: f64,
    pub score: f32,
    pub pre_score: f32,
    pub sum_score: f32,
    pub lnp: f64,
    pub pre_lnp: f64,
    pub sum_lnp: f64,
    pub nexpected: f32,
    pub nregions: usize,
    pub nclustered: usize,
    pub noverlaps: usize,
    pub nenvelopes: usize,
    pub reported: bool,
    pub included: bool,
    pub nreported: usize,
    pub nincluded: usize,
    pub best_domain: usize,
    pub dcl: Vec<Domain>,
}

/// `P7_TOPHITS`: the hits in the order they were found, then sorted.
#[derive(Clone, Debug, Default)]
pub struct TopHits {
    pub hits: Vec<Hit>,
    pub nreported: usize,
    pub nincluded: usize,
}

impl TopHits {
    /// `p7_tophits_SortBySortkey`: by decreasing sort key, then name, then the first domain's
    /// strand (+ first) and start. glibc's qsort is a stable merge sort, as is this.
    pub fn sort_by_sortkey(&mut self) {
        self.hits.sort_by(|a, b| {
            use std::cmp::Ordering::*;
            if a.sortkey < b.sortkey {
                return Greater;
            }
            if a.sortkey > b.sortkey {
                return Less;
            }
            match a.name.as_bytes().cmp(b.name.as_bytes()) {
                Equal => {}
                c => return c,
            }
            let dir = |h: &Hit| h.dcl[0].iali < h.dcl[0].jali;
            match (dir(a), dir(b)) {
                (true, false) => Less,
                (false, true) => Greater,
                _ => a.dcl[0].iali.cmp(&b.dcl[0].iali),
            }
        });
    }

    /// `p7_tophits_Threshold`: flag and count the reported and included targets and domains.
    /// `z` is the search space; returns domZ (`--domZ`, or the number of reported targets).
    pub fn threshold(&mut self, th: &Thresholds, z: f64) -> f64 {
        if !th.use_bit_cutoffs {
            for h in &mut self.hits {
                if th.target_reportable(h.score, h.lnp, z) {
                    h.reported = true;
                    if th.target_includable(h.score, h.lnp, z) {
                        h.included = true;
                    }
                }
            }
        }
        self.nreported = self.hits.iter().filter(|h| h.reported).count();
        self.nincluded = self.hits.iter().filter(|h| h.included).count();
        let dom_z = th.dom_z.unwrap_or(self.nreported as f64);
        if !th.use_bit_cutoffs {
            for h in self.hits.iter_mut().filter(|h| h.reported) {
                let inc = h.included;
                for d in &mut h.dcl {
                    if th.domain_reportable(d.bitscore, d.lnp, dom_z) {
                        d.is_reported = true;
                    }
                    if inc && th.domain_includable(d.bitscore, d.lnp, dom_z) {
                        d.is_included = true;
                    }
                }
            }
        }
        for h in &mut self.hits {
            h.nreported = h.dcl.iter().filter(|d| d.is_reported).count();
            h.nincluded = h.dcl.iter().filter(|d| d.is_included).count();
        }
        self.workaround_bug_h74();
        dom_z
    }

    /// `workaround_bug_h74`: of two domains with the same alignment coordinates (possible when
    /// envelopes overlap), only the higher scoring one (the first, if equal) stays reported.
    fn workaround_bug_h74(&mut self) {
        for h in &mut self.hits {
            if h.noverlaps == 0 {
                continue;
            }
            let n = h.dcl.len();
            for d1 in 0..n {
                for d2 in d1 + 1..n {
                    if h.dcl[d1].iali == h.dcl[d2].iali && h.dcl[d1].jali == h.dcl[d2].jali {
                        let r = if h.dcl[d1].bitscore >= h.dcl[d2].bitscore {
                            d2
                        } else {
                            d1
                        };
                        if h.dcl[r].is_reported {
                            h.dcl[r].is_reported = false;
                            h.nreported -= 1;
                        }
                        if h.dcl[r].is_included {
                            h.dcl[r].is_included = false;
                            h.nincluded -= 1;
                        }
                    }
                }
            }
        }
    }
}
