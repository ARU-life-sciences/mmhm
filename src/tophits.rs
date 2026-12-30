//! The hit list (`p7_tophits.c`): one [`Hit`] per target that passed the pipeline, sorted with
//! HMMER's tie-breaks and thresholded once the search space is known.
//!
//! Every search returns its hits as [`Hit`]s: hmmsearch and hmmscan in a [`TopHits`]
//! ([`crate::pipeline::search::QueryResult::hits`]), nhmmer and nhmmscan in a plain list
//! ([`crate::pipeline::longtarget::LongResult::hits`]). Scores are in bits, P-values are
//! natural logs, and coordinates are 1-based and inclusive.

use crate::domaindef::Domain;
use crate::pipeline::Thresholds;

/// One target's hit (HMMER's `P7_HIT`): its scores in bits, its P-values, its domains and
/// whether it is reported and included.
///
/// hmmsearch and nhmmer search sequences with a model, so the target is a sequence. hmmscan
/// and nhmmscan search a database of models with a sequence, so the target is a model: `name`,
/// `acc` and `desc` are the model's, and `l` its length.
///
/// hmmsearch and hmmscan hits can have several domains; nhmmer and nhmmscan hits are one
/// alignment each, with one domain.
#[derive(Clone, Debug)]
pub struct Hit {
    /// The target's name: the sequence's (hmmsearch, nhmmer) or the model's (hmmscan,
    /// nhmmscan).
    pub name: String,
    /// The target's accession: the model's (hmmscan, nhmmscan), else `None`.
    pub acc: Option<String>,
    /// The target's description, or `None` if it has none.
    pub desc: Option<String>,
    /// The target's position in the database, from 0: the sequence's (hmmsearch, nhmmer) or
    /// the model's (hmmscan); 0 for nhmmscan.
    pub seqidx: usize,
    /// The target's length: the sequence's residues (hmmsearch, nhmmer: the tables' `tlen` and
    /// `sq len`), or the model's nodes (hmmscan, nhmmscan: `tlen` and `modlen`).
    pub l: usize,
    /// The query's length: the model's nodes (hmmsearch, nhmmer, nhmmscan), or the query
    /// sequence's residues (hmmscan). The `--domtblout` table's `qlen`.
    pub m: usize,
    /// The sort key, larger first (`sortkey`): `-lnp` when inclusion is by E-value (always
    /// for nhmmer and nhmmscan), else `score`.
    pub sortkey: f64,
    /// The sequence bit score: every domain, with the null2 correction (`score`).
    pub score: f32,
    /// The bit score before the null2 correction (`pre_score`). The `--tblout` `bias` column
    /// of hmmsearch and hmmscan is `pre_score - score`.
    pub pre_score: f32,
    /// The bit score reconstructed from the domain envelopes (`sum_score`).
    pub sum_score: f32,
    /// The natural-log P-value of `score` (`lnP`). hmmsearch's and hmmscan's E-value is
    /// `exp(lnp) * Z` ([`QueryResult::z`](crate::pipeline::search::QueryResult::z)); nhmmer's
    /// and nhmmscan's have the search space in already, so theirs is `exp(lnp)`
    /// ([`crate::pipeline::longtarget::evalue`]).
    pub lnp: f64,
    /// The natural-log P-value of `pre_score` (`pre_lnP`).
    pub pre_lnp: f64,
    /// The natural-log P-value of `sum_score` (`sum_lnP`).
    pub sum_lnp: f64,
    /// The posterior expected number of domains (`nexpected`, the `--tblout` `exp` column);
    /// 0 for nhmmer and nhmmscan.
    pub nexpected: f32,
    /// Regions evaluated by domain definition (`nregions`, `reg`).
    pub nregions: usize,
    /// Regions split into domains by clustering stochastic tracebacks (`nclustered`, `clu`).
    pub nclustered: usize,
    /// Envelopes from clustering that overlap the one before them (`noverlaps`, `ov`).
    pub noverlaps: usize,
    /// Envelopes given to domain definition (`nenvelopes`, `env`).
    pub nenvelopes: usize,
    /// Whether the hit passes the reporting threshold (`p7_IS_REPORTED`). The tables list only
    /// reported hits.
    pub reported: bool,
    /// Whether the hit passes the inclusion threshold (`p7_IS_INCLUDED`).
    pub included: bool,
    /// Domains that pass the domain reporting threshold (`nreported`, `rep`).
    pub nreported: usize,
    /// Domains that pass the domain inclusion threshold (`nincluded`, `inc`).
    pub nincluded: usize,
    /// The index in `dcl` of the best-scoring domain (`best_domain`): the `--tblout`
    /// "best 1 domain" columns.
    pub best_domain: usize,
    /// The domains, in envelope order along the target (`dcl`; the table's `dom` count).
    pub dcl: Vec<Domain>,
}

/// A query's hit list (`P7_TOPHITS`): the hits in the order they were found, then sorted (best
/// first) and thresholded.
#[derive(Clone, Debug, Default)]
pub struct TopHits {
    /// The hits: in the order found until [`sort_by_sortkey`](Self::sort_by_sortkey), then
    /// best first.
    pub hits: Vec<Hit>,
    /// Hits flagged reported ([`threshold`](Self::threshold) counts them).
    pub nreported: usize,
    /// Hits flagged included ([`threshold`](Self::threshold) counts them).
    pub nincluded: usize,
}

impl TopHits {
    /// Sorts the hits as `p7_tophits_SortBySortkey` does: by decreasing sort key, then name,
    /// then the first domain's strand (+ first) and start. The sort is stable, as glibc's
    /// qsort (a merge sort) is, so hits tied on all four keep the order they were found in.
    ///
    /// # Panics
    ///
    /// If two hits tied on sort key and name have no domains (an empty `dcl`), which no search
    /// produces.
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

    /// Flags and counts the reported and included targets and domains as
    /// `p7_tophits_Threshold` does, with `z` the search space of sequence E-values; returns the
    /// search space of domain E-values (`--domZ`, or the number of reported targets).
    ///
    /// With a model cutoff (`th.use_bit_cutoffs`) the hits were flagged as they were found, and
    /// only the counts are taken here. Of two domains of a hit with the same alignment
    /// coordinates, only the higher scoring stays reported (HMMER's `workaround_bug_h74`).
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
