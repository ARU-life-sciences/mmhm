//! cmsearch's pipeline for `--max` and `--nohmm` without truncated hits (`cm_Pipeline()` in
//! `cm_pipeline.c`, `serial_loop()` in `cmsearch.c`).
//!
//! Each target sequence is read in windows of 100,000 new residues with up to `maxW` residues
//! of the window before as context (`esl_sqio_ReadWindow()`), and each window is searched on
//! both strands. With `--nohmm`, a CYK scan with the tight bands (beta 1e-7) and a cutoff of
//! P = 1e-4 finds where hits may be; each of its hits widened by W-1 on both sides, merged
//! where they overlap, is scanned with Inside and the loose bands (beta 1e-15). With `--max`,
//! the whole window is scanned with Inside, without bands. Hits are kept above the score that
//! the reporting E-value implies, with the null3 correction.
//!
//! Windows are searched on the thread pool and their hits put back in Infernal's order (window
//! by window, top strand then bottom), which decides ties when the hits are sorted. Then, as
//! cmsearch: E-values, greedy removal of overlapping hits (from overlapping windows too),
//! sorting by E-value and the reporting and inclusion thresholds.

use rayon::prelude::*;

use super::config::{Configured, Mode};
use super::display::{AliDisplay, ModelDisplay, alidisplay};
use super::dpsmall::cyk_align;
use super::exp_mode;
use super::scan::{Bands, ScanModel, ScanOpts, cyk_scan, fcount, inside_scan, null3_of_seq};
use crate::alphabet::Alphabet;
use crate::error::{Error, Result};
use crate::evd::exp_surv;
use crate::seqfile::Seq;

/// New residues per window (`CM_MAX_RESIDUE_COUNT`).
pub const WINDOW: usize = 100_000;

/// Which of cmsearch's pipelines.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strategy {
    /// `--max`: Inside over every window, no bands.
    Max,
    /// `--nohmm`: banded CYK filter, then banded Inside.
    NoHmm,
}

/// cmsearch's options that this pipeline offers.
#[derive(Clone, Debug)]
pub struct SearchOpts {
    pub strategy: Strategy,
    pub mode: Mode,
    /// Report by E-value (`-E`, the default) or by bit score (`-T`).
    pub by_e: bool,
    pub e: f64,
    pub t: f64,
    /// Inclusion thresholds. As Infernal (`cm_pli_TargetIncludable()`), the E-value one applies
    /// when reporting is by E-value and the score one (default 0) when it is by score.
    pub inc_e: f64,
    pub inc_t: f64,
    /// Search space size in residues (`-Z` times 1e6); default both strands of the target.
    pub z: Option<i64>,
    pub top: bool,
    pub bottom: bool,
    pub null3: bool,
    /// P-value threshold of the CYK filter (`--F6`).
    pub f6: f64,
}

impl Default for SearchOpts {
    fn default() -> Self {
        SearchOpts {
            strategy: Strategy::NoHmm,
            mode: Mode::Glocal,
            by_e: true,
            e: 10.0,
            t: 0.0,
            inc_e: 0.01,
            inc_t: 0.0,
            z: None,
            top: true,
            bottom: true,
            null3: true,
            f6: 1e-4,
        }
    }
}

/// A hit, in the target's coordinates: `start > stop` on the bottom strand.
#[derive(Clone, Debug)]
pub struct CmHit {
    /// Index of the target sequence.
    pub seq: usize,
    pub start: i64,
    pub stop: i64,
    pub in_rc: bool,
    pub score: f32,
    /// The null3 correction of the whole hit (`hit->bias`).
    pub bias: f32,
    /// G+C fraction of the hit.
    pub gc: f32,
    /// First and last model positions of the alignment (`cfrom_emit`, `cto_emit`).
    pub cfrom: i32,
    pub cto: i32,
    pub pvalue: f64,
    pub evalue: f64,
    /// Removed as overlapping a better hit.
    pub removed: bool,
    pub reported: bool,
    pub included: bool,
}

/// What a search of one model found.
pub struct CmResult {
    /// Every hit in Infernal's order of discovery (`th->unsrt`), duplicates included.
    pub hits: Vec<CmHit>,
    /// Indexes into `hits`, sorted by E-value (`th->hit` after `cm_tophits_SortByEvalue`).
    pub order: Vec<usize>,
    pub nreported: usize,
    pub nincluded: usize,
    /// `maxW`, the context kept between windows.
    pub max_w: usize,
    /// The bit score a hit had to reach (`pli->T`).
    pub t: f64,
    pub z: i64,
    pub nseqs: usize,
    pub nres: u64,
    /// Windows that passed the CYK filter, and the residues in them (both strands).
    pub past_cyk: u64,
    pub past_cyk_res: u64,
    /// Residues searched: each residue once per strand searched.
    pub nres_searched: u64,
    /// The alignment of each reported hit, by index into `hits`.
    pub ali: Vec<Option<AliDisplay>>,
}

/// One window of a sequence (`esl_sqio_ReadWindow()`): residues `start..=end`, of which the
/// first `ctx` are context from the window before.
#[derive(Clone, Copy, Debug)]
struct Window {
    seq: usize,
    start: usize,
    end: usize,
}

fn windows(seqs: &[Seq], max_w: usize) -> Vec<Window> {
    let mut v = Vec::new();
    for (s, sq) in seqs.iter().enumerate() {
        let l = sq.dsq.len();
        let (mut end, mut prev_n) = (0usize, 0usize);
        while end < l {
            let ctx = if end == 0 { 0 } else { max_w.min(prev_n) };
            let read = WINDOW.min(l - end);
            let start = end - ctx + 1;
            end += read;
            prev_n = ctx + read;
            v.push(Window { seq: s, start, end });
        }
    }
    v
}

/// The search of one model, set up (`cm_pli_NewModel()`).
struct Plan<'a> {
    c: &'a Configured,
    sm: ScanModel,
    o: &'a SearchOpts,
    /// CYK filter cutoff, bits.
    fcyk_cutoff: f32,
    /// Final cutoff, bits (`pli->T`).
    t: f64,
    final_mu: f64,
    final_lambda: f64,
}

/// Hits of one strand of one window, in the window's coordinates, and the CYK filter counts.
struct StrandHits {
    hits: Vec<CmHit>,
    past_cyk: u64,
    past_cyk_res: u64,
}

impl Plan<'_> {
    /// `cm_Pipeline()` on one strand of a window: `w` is the window's residues on that strand.
    fn strand(&self, w: &[u8], seq: usize, in_rc: bool) -> StrandHits {
        let n = w.len() as i64;
        let cm = &self.c.cm;
        let mut out = StrandHits {
            hits: Vec::new(),
            past_cyk: 0,
            past_cyk_res: 0,
        };
        if n == 0 {
            return out;
        }
        // envelopes to search: pli_cyk_seq_filter(), or the whole window
        let mut env: Vec<(i64, i64)> = Vec::new();
        match self.o.strategy {
            Strategy::Max => env.push((1, n)),
            Strategy::NoHmm => {
                let o = ScanOpts {
                    bands: Bands::Tight,
                    cutoff: self.fcyk_cutoff,
                    null3: self.o.null3,
                };
                let mut hits = cyk_scan(self.c, &self.sm, w, 1, n, &o).hits;
                hits.sort_by(|a, b| a.start.cmp(&b.start).then(a.stop.cmp(&b.stop)));
                let wm1 = self.c.w as i64 - 1;
                let mut h = 0;
                while h < hits.len() {
                    let iwin = (hits[h].stop - wm1).max(1);
                    let mut jwin = (hits[h].start + wm1).min(n);
                    if h + 1 < hits.len() {
                        let next = |h: usize| {
                            if h + 1 < hits.len() {
                                (hits[h + 1].stop - wm1).max(1)
                            } else {
                                n + 1
                            }
                        };
                        let mut next_iwin = next(h);
                        while next_iwin <= jwin {
                            h += 1;
                            jwin = (hits[h].start + wm1).min(n);
                            next_iwin = next(h);
                        }
                    }
                    env.push((iwin, jwin));
                    out.past_cyk += 1;
                    out.past_cyk_res += (jwin - iwin + 1) as u64;
                    h += 1;
                }
            }
        }
        // pli_final_stage()
        let o = ScanOpts {
            bands: match self.o.strategy {
                Strategy::Max => Bands::None,
                Strategy::NoHmm => Bands::Loose,
            },
            cutoff: self.t as f32,
            null3: self.o.null3,
        };
        for &(es, ee) in &env {
            for h in inside_scan(self.c, &self.sm, w, es, ee, &o).hits {
                let res = &w[(h.start - 1) as usize..h.stop as usize];
                // pli_align_hit(): the null3 correction of the hit and its G+C, counted as
                // cm_alidisplay_Create() does
                let bias = if self.o.null3 {
                    null3_of_seq(&cm.null, res, cm.null3_omega)
                } else {
                    0.0
                };
                let mut act = [0.0f32; 4];
                for &x in res {
                    fcount(&mut act, x);
                }
                let gc = (act[1] + act[2]) / res.len() as f32;
                // the model coordinates come from the hit's alignment (align_reported())
                let (cfrom, cto) = (0, 0);
                out.hits.push(CmHit {
                    seq,
                    start: h.start,
                    stop: h.stop,
                    in_rc,
                    score: h.score,
                    bias,
                    gc,
                    cfrom,
                    cto,
                    pvalue: exp_surv(h.score as f64, self.final_mu, self.final_lambda),
                    evalue: 0.0,
                    removed: false,
                    reported: false,
                    included: false,
                });
            }
        }
        out
    }
}

/// Searches `seqs` (digital RNA) with one configured model, as cmsearch does.
pub fn cmsearch(c: &Configured, seqs: &[Seq], o: &SearchOpts) -> Result<CmResult> {
    let cm = &c.cm;
    let Some(exp) = &cm.exp else {
        return Err(Error::Input(format!(
            "model {} has no E-value parameters (ECM lines): run cmcalibrate on it first",
            cm.name
        )));
    };
    let nres: u64 = seqs.iter().map(|s| s.dsq.len() as u64).sum();
    let z = o.z.unwrap_or_else(|| {
        let both = o.top && o.bottom;
        nres as i64 * if both { 2 } else { 1 }
    });
    let (fmode, final_mode) = match c.mode {
        Mode::Glocal => (exp_mode::GC, exp_mode::GI),
        Mode::Local => (exp_mode::LC, exp_mode::LI),
    };
    let fe = &exp[fmode];
    let fe_final = &exp[final_mode];
    let eff = fe_final.eff_dbsize(z as f64);
    // E2ScoreGivenExpInfo(), in float
    let t = if o.by_e {
        (fe_final.mu_extrap + (o.e / eff).ln() / (-fe_final.lambda)) as f32 as f64
    } else {
        o.t
    };
    let fcyk_cutoff = (fe.mu_extrap + o.f6.ln() / (-fe.lambda)) as f32;
    let max_w = (1.0f32 * c.w as f32).max(1.25f32 * cm.clen as f32) as usize;
    let plan = Plan {
        c,
        sm: ScanModel::new(c),
        o,
        fcyk_cutoff,
        t,
        final_mu: fe_final.mu_extrap,
        final_lambda: fe_final.lambda,
    };

    let wins = windows(seqs, max_w);
    // one task per window and strand, collected in Infernal's order: each window's top
    // strand, then its bottom strand
    let tasks: Vec<(&Window, bool)> = wins
        .iter()
        .flat_map(|w| [(w, false), (w, true)])
        .filter(|&(_, rc)| if rc { o.bottom } else { o.top })
        .collect();
    // every residue once per strand searched: Infernal counts each window and then takes its
    // context back off (cm_pli_AdjustNresForOverlaps())
    let nres_searched = nres * (o.top as u64 + o.bottom as u64);
    let found: Vec<StrandHits> = tasks
        .par_iter()
        .map(|&(w, in_rc)| {
            let res = &seqs[w.seq].dsq[w.start - 1..w.end];
            if !in_rc {
                let mut top = plan.strand(res, w.seq, false);
                for h in &mut top.hits {
                    h.start += w.start as i64 - 1;
                    h.stop += w.start as i64 - 1;
                }
                top
            } else {
                let rc: Vec<u8> = res
                    .iter()
                    .rev()
                    .map(|&x| Alphabet::Rna.complement(x).unwrap_or(x))
                    .collect();
                let mut bot = plan.strand(&rc, w.seq, true);
                // cm_tophits_UpdateHitPositions(): the reverse complement starts at `end`
                for h in &mut bot.hits {
                    h.start = w.end as i64 - h.start + 1;
                    h.stop = w.end as i64 - h.stop + 1;
                }
                bot
            }
        })
        .collect();
    let mut hits = Vec::new();
    let (mut past_cyk, mut past_cyk_res) = (0, 0);
    for s in found {
        past_cyk += s.past_cyk;
        past_cyk_res += s.past_cyk_res;
        hits.extend(s.hits);
    }

    // cm_tophits_ComputeEvalues()
    for h in &mut hits {
        h.evalue = h.pvalue * eff;
    }
    // cm_tophits_SortForOverlapRemoval() and cm_tophits_RemoveOrMarkOverlaps(): stable sorts
    // from the order of discovery, as glibc's qsort (a merge sort) is
    let mut idx: Vec<usize> = (0..hits.len()).collect();
    idx.sort_by(|&a, &b| {
        let (x, y) = (&hits[a], &hits[b]);
        x.seq
            .cmp(&y.seq)
            .then(x.in_rc.cmp(&y.in_rc))
            .then(
                y.score
                    .partial_cmp(&x.score)
                    .unwrap_or(std::cmp::Ordering::Equal),
            )
            .then(x.start.cmp(&y.start))
    });
    let mut i = 0;
    while i < idx.len() {
        let mut j = i + 1;
        while j < idx.len()
            && hits[idx[j]].seq == hits[idx[i]].seq
            && hits[idx[j]].in_rc == hits[idx[i]].in_rc
        {
            j += 1;
        }
        let mut kept: std::collections::BTreeMap<i64, i64> = Default::default();
        for &k in &idx[i..j] {
            let h = &hits[k];
            let (lo, hi) = (h.start.min(h.stop), h.start.max(h.stop));
            if kept.range(..=hi).next_back().is_some_and(|(_, &e)| e >= lo) {
                hits[k].removed = true;
            } else {
                kept.insert(lo, hi);
            }
        }
        i = j;
    }
    // cm_tophits_SortByEvalue()
    let mut order: Vec<usize> = (0..hits.len()).collect();
    order.sort_by(|&a, &b| {
        let (x, y) = (&hits[a], &hits[b]);
        x.evalue
            .partial_cmp(&y.evalue)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(
                y.score
                    .partial_cmp(&x.score)
                    .unwrap_or(std::cmp::Ordering::Equal),
            )
            .then(x.seq.cmp(&y.seq))
            .then(x.start.cmp(&y.start))
    });
    // cm_tophits_Threshold()
    let (mut nreported, mut nincluded) = (0, 0);
    for h in &mut hits {
        if h.removed {
            continue;
        }
        h.reported = if o.by_e {
            h.evalue <= o.e
        } else {
            h.score as f64 >= o.t
        };
        if h.reported {
            h.included = if o.by_e {
                h.evalue <= o.inc_e
            } else {
                h.score as f64 >= o.inc_t
            };
        }
        nreported += h.reported as usize;
        nincluded += h.included as usize;
    }
    let mut res = CmResult {
        hits,
        order,
        nreported,
        nincluded,
        max_w,
        t,
        z,
        nseqs: seqs.len(),
        nres,
        past_cyk,
        past_cyk_res,
        nres_searched,
        ali: Vec::new(),
    };
    align_reported(c, seqs, o, &mut res);
    Ok(res)
}

/// The residues of a hit on its strand, digital.
pub fn hit_residues(h: &CmHit, seqs: &[Seq]) -> Vec<u8> {
    let dsq = &seqs[h.seq].dsq;
    if !h.in_rc {
        dsq[(h.start - 1) as usize..h.stop as usize].to_vec()
    } else {
        dsq[(h.stop - 1) as usize..h.start as usize]
            .iter()
            .rev()
            .map(|&x| Alphabet::Rna.complement(x).unwrap_or(x))
            .collect()
    }
}

/// `pli_align_hit()` for the reported hits: the CYK parse of each hit in small memory (within
/// the final stage's bands for `--nohmm`, unbanded for `--max`), its display, and the model
/// coordinates it spans. Infernal aligns every hit; only reported ones are shown, and the
/// alignment depends on nothing but the hit's residues.
fn align_reported(c: &Configured, seqs: &[Seq], o: &SearchOpts, res: &mut CmResult) {
    let md = ModelDisplay::new(c);
    let bands = match o.strategy {
        Strategy::NoHmm => Some((&c.cm.dmin2[..], &c.cm.dmax2[..])),
        Strategy::Max => None,
    };
    let todo: Vec<usize> = (0..res.hits.len())
        .filter(|&i| res.hits[i].reported)
        .collect();
    let done: Vec<(usize, AliDisplay)> = todo
        .par_iter()
        .map(|&i| {
            let h = &res.hits[i];
            let hs = hit_residues(h, seqs);
            let (sc, tr) = cyk_align(c, &hs, bands);
            let sc = if o.null3 { sc - h.bias } else { sc };
            let ad = alidisplay(
                c,
                &md,
                &tr,
                None,
                sc,
                0.0,
                &hs,
                &seqs[h.seq].name,
                h.start,
                h.stop,
            );
            (i, ad)
        })
        .collect();
    res.ali = vec![None; res.hits.len()];
    for (i, ad) in done {
        res.hits[i].cfrom = ad.cfrom_emit;
        res.hits[i].cto = ad.cto_emit;
        res.ali[i] = Some(ad);
    }
}
