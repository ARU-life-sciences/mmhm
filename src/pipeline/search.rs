//! `p7_Pipeline` for hmmsearch: one query model against protein (or any short) targets.

use super::{Options, Thresholds};
use crate::bg::Bg;
use crate::domaindef::DomainDef;
use crate::dp::Filters;
use crate::dp::fwdback::{FMatrix, backward, forward};
use crate::error::{Error, Result};
use crate::evd::{exp_logsurv, exp_surv, gumbel_surv};
use crate::float::{ftz, log, to_f32};
use crate::hmm::{EvParams, Hmm};
use crate::logsum::flogsum;
use crate::oprofile::OProfile;
use crate::profile::{Mode, Profile};
use crate::seqfile::Seq;
use crate::tophits::{Hit, TopHits};

/// `eslCONST_LOG2` (0.69314718055994529, the same double).
const LOG2: f64 = std::f64::consts::LN_2;

/// How many targets passed each stage (`pli->n_past_*`).
#[derive(Clone, Copy, Debug, Default)]
pub struct Counts {
    pub nseqs: u64,
    pub nres: u64,
    pub n_past_msv: u64,
    pub n_past_bias: u64,
    pub n_past_vit: u64,
    pub n_past_fwd: u64,
}

/// The results of one query against all targets, sorted and thresholded.
#[derive(Clone, Debug)]
pub struct QueryResult {
    pub hits: TopHits,
    /// The search space used for E-values, and the domain one.
    pub z: f64,
    pub dom_z: f64,
    pub counts: Counts,
}

/// `p7_Fail`-style message for a numerical failure HMMER would abort on.
fn range_err(what: &str, model: &str, target: &str) -> Error {
    Error::Input(format!(
        "{what} failed (numeric range) for model {model}, target {target}"
    ))
}

/// Per-query workspace: the configured profile, background, filters and matrices.
pub struct Searcher<'a> {
    hmm: &'a Hmm,
    ev: EvParams,
    pub th: Thresholds,
    bg: Bg,
    om: OProfile,
    filters: Filters,
    fwd: FMatrix,
    bck: FMatrix,
    ddef: DomainDef,
    seed: u32,
    pub hits: Vec<Hit>,
    pub counts: Counts,
}

impl<'a> Searcher<'a> {
    /// `p7_ProfileConfig` (local multihit), `p7_oprofile_Convert`, `p7_pipeline_Create` and
    /// `p7_pli_NewModel`.
    pub fn new(hmm: &'a Hmm, opts: &Options) -> Result<Searcher<'a>> {
        let Some(ev) = hmm.evparams else {
            return Err(Error::Input(format!(
                "model {} has no STATS LOCAL lines",
                hmm.name
            )));
        };
        let th = Thresholds::new(opts, hmm)?;
        let mut bg = Bg::new(hmm.alphabet);
        let gm = Profile::config(hmm, &bg, 100, Mode::Local);
        let om = OProfile::convert(&gm);
        if th.do_biasfilter {
            let compo = hmm
                .compo
                .clone()
                .unwrap_or_else(|| vec![-1.0; hmm.alphabet.k()]);
            bg.set_filter(hmm.m, &compo);
        }
        Ok(Searcher {
            hmm,
            ev,
            th,
            bg,
            filters: Filters::new(&om),
            om,
            fwd: FMatrix::new(),
            bck: FMatrix::new(),
            ddef: new_ddef(opts.seed),
            seed: opts.seed,
            hits: Vec::new(),
            counts: Counts::default(),
        })
    }

    /// A fresh workspace for another thread: the same configured query, its own matrices,
    /// domain definition and hit list.
    pub fn worker(&self) -> Searcher<'a> {
        Searcher {
            hmm: self.hmm,
            ev: self.ev,
            th: self.th.clone(),
            bg: self.bg.clone(),
            om: self.om.clone(),
            filters: self.filters.clone(),
            fwd: FMatrix::new(),
            bck: FMatrix::new(),
            ddef: new_ddef(self.seed),
            seed: self.seed,
            hits: Vec::new(),
            counts: Counts::default(),
        }
    }

    /// `p7_pli_NewSeq`, `p7_bg_SetLength`, `p7_oprofile_ReconfigLength` and `p7_Pipeline` for
    /// a target. `seqidx` is its position in the database, from 0. Whether a hit joins the
    /// list is decided with Z = the targets read so far (seqidx + 1) unless `-Z` was given,
    /// as in HMMER's serial loop; the final thresholds use the whole database.
    pub fn add(&mut self, sq: &Seq, seqidx: usize) -> Result<()> {
        self.counts.nseqs += 1;
        self.counts.nres += sq.dsq.len() as u64;
        let n = sq.dsq.len();
        self.bg.set_length(n);
        self.om.reconfig_length(n);
        self.pipeline(sq, seqidx)
    }

    fn pipeline(&mut self, sq: &Seq, seqidx: usize) -> Result<()> {
        let dsq = &sq.dsq[..];
        let n = dsq.len();
        if n == 0 {
            return Ok(());
        }
        if n > 100_000 {
            return Err(Error::Input(
                "Target sequence length > 100K, over comparison pipeline limit.\n\
                 (Did you mean to use nhmmer/nhmmscan?)"
                    .into(),
            ));
        }
        let ev = self.ev;
        let th = &self.th;
        let bits = |sc: f32, null: f32| to_f32(ftz(sc - null) as f64 / LOG2);

        let nullsc = self.bg.null_one(n);
        let usc = self.filters.msv(&self.om, dsq).score().unwrap();
        let mut p = gumbel_surv(
            bits(usc, nullsc) as f64,
            ev.msv_mu as f64,
            ev.msv_lambda as f64,
        );
        if p > th.f1 {
            return Ok(());
        }
        self.counts.n_past_msv += 1;

        let filtersc = if th.do_biasfilter {
            let f = self.bg.filter_score(dsq);
            p = gumbel_surv(bits(usc, f) as f64, ev.msv_mu as f64, ev.msv_lambda as f64);
            if p > th.f1 {
                return Ok(());
            }
            f
        } else {
            nullsc
        };
        self.counts.n_past_bias += 1;

        if p > th.f2 {
            let vfsc = self.filters.vit(&self.om, dsq).score().unwrap();
            p = gumbel_surv(
                bits(vfsc, filtersc) as f64,
                ev.vit_mu as f64,
                ev.vit_lambda as f64,
            );
            if p > th.f2 {
                return Ok(());
            }
        }
        self.counts.n_past_vit += 1;

        let name = || (self.hmm.name.as_str(), sq.name.as_str());
        let fwdsc = forward(&self.om, dsq, &mut self.fwd, false)
            .map_err(|_| range_err("Forward", name().0, name().1))?;
        p = exp_surv(
            bits(fwdsc, filtersc) as f64,
            ev.fwd_tau as f64,
            ev.fwd_lambda as f64,
        );
        if p > th.f3 {
            return Ok(());
        }
        self.counts.n_past_fwd += 1;

        backward(&self.om, dsq, &self.fwd, &mut self.bck, false)
            .map_err(|_| range_err("Backward", name().0, name().1))?;
        self.ddef.reuse();
        self.ddef
            .by_posterior_heuristics(dsq, &mut self.om, &self.fwd, &self.bck)
            .map_err(|_| range_err("domain definition", name().0, name().1))?;
        let dd = &self.ddef;
        if dd.nregions == 0 || dd.nenvelopes == 0 || dd.dcl.is_empty() {
            return Ok(());
        }

        let th = &self.th;
        let log_omega = log(self.bg.omega as f64);
        let mut seqbias = if th.do_null2 {
            let s = fsum(&dd.n2sc[..=n]);
            flogsum(0.0, to_f32(log_omega + s as f64))
        } else {
            0.0
        };
        let mut pre_score = bits(fwdsc, nullsc);
        let mut seq_score = to_f32(ftz(fwdsc - ftz(nullsc + seqbias)) as f64 / LOG2);

        // the "reconstruction score": the sum of the domains that stay positive after null2
        let mut sum_score = 0.0f32;
        seqbias = 0.0;
        let mut ld = 0i64;
        for d in &dd.dcl {
            let keep = if th.do_null2 {
                ftz(d.envsc - d.domcorrection) > 0.0
            } else {
                d.envsc > 0.0
            };
            if keep {
                sum_score = ftz(sum_score + d.envsc);
                ld += (d.jenv - d.ienv + 1) as i64;
                if th.do_null2 {
                    seqbias = ftz(seqbias + d.domcorrection);
                }
            }
        }
        if th.do_null2 {
            seqbias = flogsum(0.0, to_f32(log_omega + seqbias as f64));
        }
        // (n - Ld) * log((float) n / (float) (n + 3)), in double
        let nl = n as i64 as f32;
        let ln_ratio = log(ftz(nl / (n as i64 + 3) as f32) as f64);
        sum_score = to_f32(sum_score as f64 + (n as i64 - ld) as f64 * ln_ratio);
        let pre2_score = bits(sum_score, nullsc);
        sum_score = to_f32(ftz(sum_score - ftz(nullsc + seqbias)) as f64 / LOG2);
        if ld > 0 && sum_score > seq_score {
            seq_score = sum_score;
            pre_score = pre2_score;
        }

        let (tau, lambda) = (ev.fwd_tau as f64, ev.fwd_lambda as f64);
        let lnp = exp_logsurv(seq_score as f64, tau, lambda);
        let z = th.z.unwrap_or((seqidx + 1) as f64);
        if !th.target_reportable(seq_score, lnp, z) {
            return Ok(());
        }

        let (nexpected, nregions, nclustered, noverlaps, nenvelopes) = (
            dd.nexpected,
            dd.nregions,
            dd.nclustered,
            dd.noverlaps,
            dd.nenvelopes,
        );
        let mut dcl = std::mem::take(&mut self.ddef.dcl);
        let mut best = 0;
        for i in 0..dcl.len() {
            let d = &mut dcl[i];
            let ld = (d.jenv - d.ienv + 1) as i64;
            let sc = to_f32(d.envsc as f64 + (n as i64 - ld) as f64 * ln_ratio);
            d.dombias = if th.do_null2 {
                flogsum(0.0, to_f32(log_omega + d.domcorrection as f64))
            } else {
                0.0
            };
            d.bitscore = to_f32(ftz(sc - ftz(nullsc + d.dombias)) as f64 / LOG2);
            d.lnp = exp_logsurv(d.bitscore as f64, tau, lambda);
            if dcl[i].bitscore > dcl[best].bitscore {
                best = i;
            }
        }
        let mut hit = Hit {
            name: sq.name.clone(),
            acc: None,
            desc: (!sq.desc.is_empty()).then(|| sq.desc.clone()),
            seqidx,
            l: n,
            m: self.hmm.m,
            sortkey: if th.inc_by_e() {
                -lnp
            } else {
                seq_score as f64
            },
            score: seq_score,
            pre_score,
            sum_score,
            lnp,
            pre_lnp: exp_logsurv(pre_score as f64, tau, lambda),
            sum_lnp: exp_logsurv(sum_score as f64, tau, lambda),
            nexpected,
            nregions,
            nclustered,
            noverlaps,
            nenvelopes,
            reported: false,
            included: false,
            nreported: 0,
            nincluded: 0,
            best_domain: best,
            dcl,
        };
        // Model cutoffs are applied now (hmmscan has to; hmmsearch does the same).
        if th.use_bit_cutoffs {
            if th.target_reportable(hit.score, hit.lnp, z) {
                hit.reported = true;
                hit.included = th.target_includable(hit.score, hit.lnp, z);
            }
            let dom_z = th.dom_z.unwrap_or(0.0);
            for d in &mut hit.dcl {
                if th.domain_reportable(d.bitscore, d.lnp, dom_z) {
                    d.is_reported = true;
                    d.is_included = th.domain_includable(d.bitscore, d.lnp, dom_z);
                }
            }
        }
        self.hits.push(hit);
        Ok(())
    }

    /// Sort and threshold the hits once every target has been seen (`p7_tophits_SortBySortkey`,
    /// `p7_tophits_Threshold`).
    pub fn finish(self) -> QueryResult {
        finish(&self.th, self.hits, self.counts)
    }
}

fn finish(th: &Thresholds, hits: Vec<Hit>, counts: Counts) -> QueryResult {
    let z = th.z.unwrap_or(counts.nseqs as f64);
    let mut hits = TopHits {
        hits,
        ..TopHits::default()
    };
    hits.sort_by_sortkey();
    let dom_z = hits.threshold(th, z);
    QueryResult {
        hits,
        z,
        dom_z,
        counts,
    }
}

fn new_ddef(seed: u32) -> DomainDef {
    if seed == 0 {
        // one arbitrary seed, never reset (HMMER uses time())
        let t = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(1, |d| d.as_secs() as u32);
        let mut d = DomainDef::new(t.max(1));
        d.do_reseeding = false;
        d
    } else {
        DomainDef::new(seed)
    }
}

/// Searches one query against every target on this thread, as hmmsearch's serial loop does.
pub fn search_serial(hmm: &Hmm, seqs: &[Seq], opts: &Options) -> Result<QueryResult> {
    let mut s = Searcher::new(hmm, opts)?;
    for (i, sq) in seqs.iter().enumerate() {
        s.add(sq, i)?;
    }
    Ok(s.finish())
}

/// Searches one query against every target on the current rayon pool. The targets are cut
/// into chunks, each run by its own workspace, and the hits are joined in database order, so
/// the result is the one hmmsearch's serial loop gives (`--cpu 0`), whatever the threads.
pub fn search(hmm: &Hmm, seqs: &[Seq], opts: &Options) -> Result<QueryResult> {
    use rayon::prelude::*;
    let nt = rayon::current_num_threads();
    if nt == 1 || seqs.len() < 2 {
        return search_serial(hmm, seqs, opts);
    }
    let base = Searcher::new(hmm, opts)?;
    let chunk = seqs.len().div_ceil(nt * 8).max(1);
    let parts = seqs
        .par_chunks(chunk)
        .enumerate()
        .map(|(c, part)| {
            let mut w = base.worker();
            for (j, sq) in part.iter().enumerate() {
                w.add(sq, c * chunk + j)?;
            }
            Ok((w.hits, w.counts))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut hits = Vec::new();
    let mut counts = Counts::default();
    for (h, c) in parts {
        hits.extend(h);
        counts.nseqs += c.nseqs;
        counts.nres += c.nres;
        counts.n_past_msv += c.n_past_msv;
        counts.n_past_bias += c.n_past_bias;
        counts.n_past_vit += c.n_past_vit;
        counts.n_past_fwd += c.n_past_fwd;
    }
    Ok(finish(&base.th, hits, counts))
}

/// `esl_vec_FSum`: a Kahan-compensated float sum.
fn fsum(v: &[f32]) -> f32 {
    let (mut sum, mut c) = (0.0f32, 0.0f32);
    for &x in v {
        let y = ftz(x - c);
        let t = ftz(sum + y);
        c = ftz(ftz(t - sum) - y);
        sum = t;
    }
    sum
}
