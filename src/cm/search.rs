//! cmsearch's pipeline (`cm_Pipeline()` in `cm_pipeline.c`, `serial_loop()` in `cmsearch.c`):
//! the default, `--mid`, `--rfam`, `--nohmm` and `--max`, with or without the passes that look
//! for hits truncated at the ends of the targets (the HMM pipelines only; see
//! [`super::trunc`]).
//!
//! Each target sequence is read in windows of 100,000 new residues with up to `maxW` residues
//! of the window before as context (`esl_sqio_ReadWindow()`), and each window is searched on
//! both strands. With `--nohmm`, a CYK scan with the tight bands (beta 1e-7) and a cutoff of
//! P = 1e-4 finds where hits may be; each of its hits widened by W-1 on both sides, merged
//! where they overlap, is scanned with Inside and the loose bands (beta 1e-15). With `--max`,
//! the whole window is scanned with Inside, without bands. Hits are kept above the score that
//! the reporting E-value implies, with the null3 correction.
//!
//! The other pipelines start with the filter HMM ([`P7Filter`]), whose envelopes go to the CM
//! stages with HMM bands from the model's CP9 HMM (`pli_cyk_env_filter()`,
//! `pli_final_stage()`): banded CYK at tau 1e-4 keeps an envelope if its best score has
//! P <= F6 and narrows it to where the subsequences with P <= 10 F6 lie; banded Inside at
//! tau 5e-6 finds the hits, each aligned at once with the same bands (optimal accuracy, with
//! posteriors: `pli_align_hit()`). Bands are tightened up to tau 0.05 until their matrix fits
//! the size limit; an envelope whose matrix never fits is skipped, as in Infernal.
//!
//! Unless `--notrunc`, a window that holds the 5' end of its target is searched again, its
//! first maxW residues, for hits that the target's start truncates (pass 2); the 3' end
//! likewise (pass 3); and a window that holds both ends and is no longer than maxW, for hits
//! truncated at both (pass 4). These passes use the truncated profiles of the filter HMM,
//! the truncated CP9s for bands and the truncated CM scanners and alignment. With
//! `--anytrunc`, every window is searched once more, whole, for hits truncated anywhere
//! (pass 5, [`super::anytrunc`]).
//!
//! A local search of a model without base pairs, and of every model with `--hmmonly`, uses
//! the filter HMM alone ([`super::hmmonly`]), unless `--nohmmonly`.
//!
//! Windows are searched on the thread pool and their hits put back in Infernal's order (window
//! by window, top strand then bottom), which decides ties when the hits are sorted. Then, as
//! cmsearch: E-values, greedy removal of overlapping hits (from overlapping windows too),
//! sorting by E-value and the reporting and inclusion thresholds.

use std::sync::{Arc, Mutex, OnceLock};

use rayon::prelude::*;

use super::Cm;
use super::align_hb::{AlignWork, align_hit};
use super::align_trhb::{TrAlignWork, tr_align_hit};
use super::config::{Configured, Mode};
use super::cp9::Cp9;
use super::display::{AliDisplay, ModelDisplay, TrInfo, alidisplay, alidisplay_tr};
use super::dpsmall::cyk_align;
use super::exp_mode;
use super::hmmband::{self, BandWork, iterate_seq2bands_pass, mxsize_limit_from_w};
use super::hmmonly;
use super::p7filter::{Counts, Envelope, FilterWork, Overrides, P7Filter, Pipeline, Thresholds};
use super::parsetree::Parsetree;
use super::scan::{Bands, ScanModel, ScanOpts, cyk_scan, fcount, inside_scan, null3_of_seq};
use super::scan_hb::{cyk_scan_hb, inside_scan_hb};
use super::scan_trhb::{TrHbMx, ftr_inside_scan_hb, tr_cyk_scan_hb};
use super::trunc::{TrPenalties, cp9_for_pass, enforces_final_res, enforces_first_res, pass};
use crate::alphabet::Alphabet;
use crate::error::{Error, Result};
use crate::evd::exp_surv;
use crate::seqfile::Seq;

/// New residues per window (`CM_MAX_RESIDUE_COUNT`).
pub const WINDOW: usize = 100_000;

/// Which of cmsearch's pipelines.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Strategy {
    /// `--max`: Inside over every window, no bands.
    Max,
    /// `--nohmm`: banded CYK filter, then banded Inside.
    NoHmm,
    /// The default: HMM filters set by the search space size, then the HMM banded CM stages.
    Default,
    /// `--mid`: no SSV or Viterbi filter; the Forward filters at P <= `--Fmid`.
    Mid(f64),
    /// `--rfam`: the filters of a 20 Gb search space.
    Rfam,
}

impl Strategy {
    pub fn pipeline(self) -> Pipeline {
        match self {
            Strategy::Max => Pipeline::Max,
            Strategy::NoHmm => Pipeline::NoHmm,
            Strategy::Default => Pipeline::Default,
            Strategy::Mid(f) => Pipeline::Mid(f),
            Strategy::Rfam => Pipeline::Rfam,
        }
    }

    /// Whether the HMM filters and the HMM banded CM stages run.
    pub fn hmm(self) -> bool {
        !matches!(self, Strategy::Max | Strategy::NoHmm)
    }
}

/// HMM band tail losses of the CYK filter (`--ftau`) and the final stage (`--tau`), and the
/// most they are loosened to when a matrix is too big (`--maxtau`).
const FCYK_TAU: f64 = 1e-4;
const FINAL_TAU: f64 = 5e-6;
const MAXTAU: f64 = 0.05;
/// `--cykenvx`: envelopes are narrowed to the subsequences with P <= this times F6.
const CYKENVX: f64 = 10.0;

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
    /// P-value threshold of the CYK filter (`--F6`), if not the pipeline's.
    pub f6: Option<f64>,
    /// `--FZ`: the filters of a search space of this many Mb.
    pub fz: Option<f64>,
    /// Look for hits truncated at the ends of the targets too (cmsearch without
    /// `--notrunc`); the HMM pipelines only, as `--nohmm` and `--max` never do.
    pub trunc: bool,
    /// `--anytrunc`: and for hits truncated anywhere (pass 5); the HMM pipelines only.
    pub anytrunc: bool,
    /// When models are searched with their filter HMM alone, and its settings.
    pub hmmonly: HmmOnlyOpts,
}

/// cmsearch's options of the HMM-only pipeline ([`super::hmmonly`]): `--hmmonly` (every
/// model), `--nohmmonly` (none, not even those without base pairs), and `--hmmF1`, `--hmmF2`,
/// `--hmmF3`, `--hmmmax`, `--hmmnobias`, `--hmmnonull2`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HmmOnlyOpts {
    pub always: bool,
    pub never: bool,
    pub f1: Option<f64>,
    pub f2: Option<f64>,
    pub f3: Option<f64>,
    pub max: bool,
    pub nobias: bool,
    pub nonull2: bool,
}

impl SearchOpts {
    /// Whether a model with `nbp` base pairs is searched with its filter HMM alone
    /// (`cm_pli_NewModel()`): in a local search with the HMM filters, if it has none or with
    /// `--hmmonly`, unless `--nohmmonly`.
    pub fn hmmonly_for(&self, mode: Mode, nbp: usize) -> bool {
        self.strategy.hmm()
            && mode == Mode::Local
            && !self.hmmonly.never
            && (self.hmmonly.always || nbp == 0)
    }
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
            f6: None,
            fz: None,
            trunc: false,
            anytrunc: false,
            hmmonly: HmmOnlyOpts::default(),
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
    /// The pipeline pass that found it (`pass_idx`): 1 for the standard pass, 2 to 4 for
    /// hits truncated 5', 3' or both at the target's ends, 5 for hits truncated anywhere, 6
    /// for the filter HMM's ([`pass`]).
    pub pass: usize,
    /// Removed as overlapping a better hit.
    pub removed: bool,
    pub reported: bool,
    pub included: bool,
}

impl CmHit {
    /// The reports' `mdl` column: `hmm` for a hit of the filter HMM alone, else `cm`.
    pub fn mdl(&self) -> &'static str {
        if self.pass == pass::HMM_ONLY_ANY {
            "hmm"
        } else {
            "cm"
        }
    }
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
    /// The filters' switches and thresholds, and what passed the HMM stages.
    pub th: Thresholds,
    pub counts: Counts,
    /// Residues searched, by every pass: each residue once per strand searched, and the
    /// residues searched again for truncated hits.
    pub nres_searched: u64,
    /// The residues searched again for truncated hits (the passes after the first).
    pub nres_researched: u64,
    /// The alignment of each reported hit, by index into `hits`.
    pub ali: Vec<Option<AliDisplay>>,
    /// Searched with the filter HMM alone: the hits are pass 6's, `t` and the E-values the
    /// filter HMM's, and `counts` the HMM-only pipeline's.
    pub hmmonly: bool,
    /// What an HMM-only search with `--anytrunc` takes off pass 5's residue count, though it
    /// runs no pass 5: the windows' context, both strands (`cm_pli_AdjustNresForOverlaps()`
    /// subtracts it from pass 5 whenever `--anytrunc` is on). It shows in cmscan, whose
    /// statistics add every model's pipeline up.
    pub pass5_overlap: u64,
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
    /// The scanner of `--nohmm` and `--max` (the HMM banded stages make their own matrices).
    sm: Option<ScanModel>,
    o: &'a SearchOpts,
    /// CYK filter cutoff, bits.
    fcyk_cutoff: f32,
    /// Final cutoff, bits (`pli->T`).
    t: f64,
    final_mu: f64,
    final_lambda: f64,
    hb: Option<HbStages>,
    /// The model is searched with its filter HMM alone.
    hmmonly: bool,
}

/// The HMM filters and the HMM banded CM stages of one model.
struct HbStages {
    p7: Arc<P7Filter>,
    cp9: Arc<Cp9>,
    md: Arc<ModelDisplay>,
    /// The CYK filter's threshold and the score of P = 10 F6 (`cyk_env_cutoff`), with the
    /// filter's E-value parameters.
    f6: f64,
    cyk_env_cutoff: f32,
    fcyk_mu: f64,
    fcyk_lambda: f64,
    /// `pli_mxsize_limit_from_W()`, Mb.
    mxsize: f32,
    /// What the passes of truncated hits need, if they run.
    tr: Option<TrStages>,
}

/// The truncation penalties and the truncated CP9 HMMs (`Lcp9`, `Rcp9`, `Tcp9`).
struct TrStages {
    trp: TrPenalties,
    cp9s: [Cp9; 3],
}

/// What [`cmsearch`] sets up for a configured model before its HMM banded stages (the filter
/// HMM for given thresholds, the CP9 HMM, the display's model lines), kept for a caller that
/// searches one model many times, as cmscan does ([`cmsearch_cached`]): one per configured
/// model, small (a few times the model's size); the results are the same without it.
#[derive(Default)]
pub struct SearchCache {
    cp9: OnceLock<Arc<Cp9>>,
    md: OnceLock<Arc<ModelDisplay>>,
    /// The filter HMM made for some thresholds.
    p7: Mutex<Option<(Thresholds, Arc<P7Filter>)>>,
}

impl SearchCache {
    fn filter(&self, raw: &Cm, w: usize, th: Thresholds) -> Result<Arc<P7Filter>> {
        let mut p7 = self.p7.lock().unwrap_or_else(|e| e.into_inner());
        match &*p7 {
            Some((t, f)) if *t == th => Ok(f.clone()),
            _ => {
                let f = Arc::new(P7Filter::new(raw, w, th)?);
                *p7 = Some((th, f.clone()));
                Ok(f)
            }
        }
    }
}

/// Work space of the HMM banded path, one per task. The banded scanners fill `aw.mx`, the
/// alignment's Inside and optimal accuracy matrix, as Infernal's fill `cm->hb_mx` for both:
/// a scan's hits are taken from it before any of them is aligned.
struct HbWork {
    fw: FilterWork,
    b: hmmband::Bands,
    bw: BandWork,
    aw: AlignWork,
    trmx: TrHbMx,
    traw: TrAlignWork,
}

/// An alignment made in the final stage, for the display once the hit's place is known.
struct HbAli {
    tr: Parsetree,
    ppstr: Option<Vec<u8>>,
    avgpp: f32,
    sc: f32,
    tri: TrInfo,
}

/// A hit's alignment: the CM's, or the filter HMM's display made at once.
enum Ali {
    Cm(HbAli),
    Hmm(AliDisplay),
}

/// Hits of one strand of one window, in the window's coordinates, and the filter counts.
struct StrandHits {
    hits: Vec<CmHit>,
    /// The HMM banded path's alignment of each hit.
    ali: Vec<Option<Ali>>,
    past_cyk: u64,
    past_cyk_res: u64,
    counts: Counts,
    /// Residues searched by the standard pass and by the others (`nres_top`, `nres_bot`).
    nres_std: u64,
    nres_re: u64,
}

impl StrandHits {
    fn new() -> StrandHits {
        StrandHits {
            hits: Vec::new(),
            ali: Vec::new(),
            past_cyk: 0,
            past_cyk_res: 0,
            counts: Counts::default(),
            nres_std: 0,
            nres_re: 0,
        }
    }
}

/// The null3 correction of a hit's residues and their G+C fraction, as `pli_align_hit()` and
/// `cm_alidisplay_Create()` compute them.
fn bias_gc(c: &Configured, null3: bool, res: &[u8]) -> (f32, f32) {
    let cm = &c.cm;
    let bias = if null3 {
        null3_of_seq(&cm.null, res, cm.null3_omega)
    } else {
        0.0
    };
    let mut act = [0.0f32; 4];
    for &x in res {
        fcount(&mut act, x);
    }
    (bias, (act[1] + act[2]) / res.len() as f32)
}

impl Plan<'_> {
    /// `cm_Pipeline()` on one strand of a window: `w` is the window's residues on that strand.
    fn scanner(&self) -> &ScanModel {
        self.sm.as_ref().expect("the scanner of --nohmm and --max")
    }

    fn strand(&self, w: &[u8], seq: usize, in_rc: bool) -> StrandHits {
        let n = w.len() as i64;
        let mut out = StrandHits::new();
        if n == 0 {
            return out;
        }
        // envelopes to search: pli_cyk_seq_filter(), or the whole window
        let mut env: Vec<(i64, i64)> = Vec::new();
        match self.o.strategy {
            Strategy::NoHmm => {
                let o = ScanOpts {
                    bands: Bands::Tight,
                    cutoff: self.fcyk_cutoff,
                    null3: self.o.null3,
                };
                let mut hits = cyk_scan(self.c, self.scanner(), w, 1, n, &o).hits;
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
            _ => env.push((1, n)),
        }
        // pli_final_stage()
        let o = ScanOpts {
            bands: match self.o.strategy {
                Strategy::NoHmm => Bands::Loose,
                _ => Bands::None,
            },
            cutoff: self.t as f32,
            null3: self.o.null3,
        };
        for &(es, ee) in &env {
            for h in inside_scan(self.c, self.scanner(), w, es, ee, &o).hits {
                let res = &w[(h.start - 1) as usize..h.stop as usize];
                // pli_align_hit(): the null3 correction of the hit and its G+C
                let (bias, gc) = bias_gc(self.c, self.o.null3, res);
                // the model coordinates come from the hit's alignment (align_reported())
                let (cfrom, cto) = (0, 0);
                out.ali.push(None);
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
                    pass: pass::STD_ANY,
                    removed: false,
                    reported: false,
                    included: false,
                });
            }
        }
        out
    }

    /// `cm_Pipeline()` on one strand of a window for a model searched with its filter HMM
    /// alone: pass 6 only ([`hmmonly::strand`]).
    fn strand_hmmonly(
        &self,
        hb: &HbStages,
        wk: &mut HbWork,
        w: &[u8],
        seq: usize,
        in_rc: bool,
    ) -> Result<StrandHits> {
        let mut out = StrandHits::new();
        if w.is_empty() {
            return Ok(out);
        }
        let found = hmmonly::strand(&hb.p7, &mut wk.fw, &self.c.cm, w, self.t, &mut out.counts)?;
        for h in found {
            out.hits.push(CmHit {
                seq,
                start: h.start,
                stop: h.stop,
                in_rc,
                score: h.score,
                bias: h.bias,
                gc: h.ad.gc,
                cfrom: 0,
                cto: 0,
                pvalue: h.pvalue,
                evalue: 0.0,
                pass: pass::HMM_ONLY_ANY,
                removed: false,
                reported: false,
                included: false,
            });
            out.ali.push(Some(Ali::Hmm(h.ad)));
        }
        Ok(out)
    }

    /// `cm_Pipeline()` on one strand of a window with the HMM filters and the HMM banded CM
    /// stages (`pli_p7_filter()`, `pli_p7_env_def()`, `pli_cyk_env_filter()`,
    /// `pli_final_stage()` with `pli_align_hit()`), pass by pass. With truncated hits on,
    /// the passes that look for them run where the window holds an end of the target
    /// (`have5term`, `have3term`: the strand's 5' and 3' ends), and with `--anytrunc` the pass
    /// for hits truncated anywhere runs on every window, unless no window of the standard pass
    /// got past the local Forward filters. Their hits come after the standard pass's, as in
    /// Infernal, which runs the HMM stages of every pass before the CM stages of any: the order
    /// of the stages within a pass is all that matters.
    #[allow(clippy::too_many_arguments)]
    fn strand_hb(
        &self,
        hb: &HbStages,
        wk: &mut HbWork,
        w: &[u8],
        seq: usize,
        in_rc: bool,
        have5term: bool,
        have3term: bool,
    ) -> Result<StrandHits> {
        let mut out = StrandHits::new();
        if w.is_empty() {
            return Ok(out);
        }
        let n = w.len();
        let max_w = hb.p7.max_w;
        let (tr, any) = (self.o.trunc, self.o.anytrunc);
        // cm_pipeline_Reuse(), which cmsearch calls after each cm_Pipeline()
        hb.p7.reuse(&mut wk.fw);
        let mut nwin_pass_std_any = None;
        for p in [
            pass::STD_ANY,
            pass::P5_ONLY_FORCE,
            pass::P3_ONLY_FORCE,
            pass::P5_AND_3P_FORCE,
            pass::P5_AND_3P_ANY,
        ] {
            let on = match p {
                pass::STD_ANY => true,
                pass::P5_ONLY_FORCE => tr && have5term,
                pass::P3_ONLY_FORCE => tr && have3term,
                pass::P5_AND_3P_FORCE => tr && have5term && have3term && n <= max_w,
                _ => any,
            };
            if !on {
                continue;
            }
            // residues searched by the pass (nres_top/bot): all but in the terminal passes;
            // pass 5's, whole windows less their context, are the standard pass's, which
            // cmsearch_cached() counts
            if p == pass::STD_ANY {
                out.nres_std += n as u64;
            } else if p != pass::P5_AND_3P_ANY {
                out.nres_re += max_w.min(n) as u64;
            }
            // no window survived the local Forward filters: the ends won't have any either
            if p != pass::STD_ANY && nwin_pass_std_any == Some(0) {
                continue;
            }
            // sq2search, and the offset of its first residue in the window
            let whole = matches!(
                p,
                pass::STD_ANY | pass::P5_AND_3P_FORCE | pass::P5_AND_3P_ANY
            );
            let (sq, offset) = if whole || n <= max_w {
                (w, 0)
            } else if p == pass::P5_ONLY_FORCE {
                (&w[..max_w], 0)
            } else {
                (&w[n - max_w..], (n - max_w) as i64)
            };
            let (nwin, envs) = hb
                .p7
                .envelopes_pass(&mut wk.fw, sq, p, &mut out.counts, None)?;
            if p == pass::STD_ANY {
                nwin_pass_std_any = Some(nwin);
            }
            self.cm_stages(hb, wk, sq, offset, p, &envs, seq, in_rc, &mut out)?;
        }
        Ok(out)
    }

    /// The CM stages of pass `p` (`pli_cyk_env_filter()`, `pli_final_stage()` with
    /// `pli_align_hit()`) on `sq`, the sequence the pass searches, which starts `offset`
    /// residues into the window: the hits are added to `out` in the window's coordinates.
    /// The truncated passes use the truncated CP9 of the pass for bands, the truncated
    /// scanners and the truncated alignment; the envelope the CYK filter narrows keeps the
    /// end the pass forces into its hits.
    #[allow(clippy::too_many_arguments)]
    fn cm_stages(
        &self,
        hb: &HbStages,
        wk: &mut HbWork,
        sq: &[u8],
        offset: i64,
        p: usize,
        envs: &[Envelope],
        seq: usize,
        in_rc: bool,
        out: &mut StrandHits,
    ) -> Result<()> {
        let c = self.c;
        let tr = if p == pass::STD_ANY {
            None
        } else {
            Some(hb.tr.as_ref().expect("truncated passes need their CP9s"))
        };
        let cp9 = match tr {
            Some(t) => cp9_for_pass(&hb.cp9, &t.cp9s, p),
            None => &hb.cp9,
        };
        let (enforce_i0, enforce_j0) = (enforces_first_res(p), enforces_final_res(p));
        // pli_cyk_env_filter(): envelopes that pass, narrowed to the CYK hits' envelope
        let mut surv: Vec<(i64, i64)> = Vec::with_capacity(envs.len());
        for e in envs {
            if !hb.p7.th.do_fcyk {
                surv.push((e.start, e.end));
                continue;
            }
            let (i0, j0) = (e.start, e.end);
            if iterate_seq2bands_pass(
                c,
                cp9,
                sq,
                i0 as usize,
                j0 as usize,
                p,
                FCYK_TAU,
                MAXTAU,
                hb.mxsize,
                true,
                &mut wk.b,
                &mut wk.bw,
            )
            .is_err()
            {
                // the banded matrix is too big even at maxtau (n_overflow_fcyk)
                continue;
            }
            let (best, env) = match tr {
                Some(t) => {
                    let r = tr_cyk_scan_hb(
                        c,
                        &t.trp,
                        &wk.b,
                        &mut wk.trmx,
                        p,
                        sq,
                        i0,
                        j0,
                        0.0,
                        self.o.null3,
                        hb.cyk_env_cutoff,
                    );
                    (r.scan.best, r.env)
                }
                None => {
                    let r = cyk_scan_hb(
                        c,
                        &wk.b,
                        &mut wk.aw.mx,
                        sq,
                        i0,
                        j0,
                        0.0,
                        self.o.null3,
                        hb.cyk_env_cutoff,
                    );
                    (r.scan.best, r.env)
                }
            };
            let pv = exp_surv(best as f64, hb.fcyk_mu, hb.fcyk_lambda);
            if pv > hb.f6 {
                continue;
            }
            let (mut es, mut ee) = (i0, j0);
            if let Some((ei, ej)) = env {
                if !enforce_i0 {
                    es = ei;
                }
                if !enforce_j0 {
                    ee = ej;
                }
            }
            surv.push((es, ee));
        }
        if hb.p7.th.do_fcyk {
            out.past_cyk += surv.len() as u64;
            out.past_cyk_res += surv.iter().map(|&(s, e)| (e - s + 1) as u64).sum::<u64>();
        }
        // pli_final_stage()
        for &(es, ee) in &surv {
            if iterate_seq2bands_pass(
                c,
                cp9,
                sq,
                es as usize,
                ee as usize,
                p,
                FINAL_TAU,
                MAXTAU,
                hb.mxsize,
                true,
                &mut wk.b,
                &mut wk.bw,
            )
            .is_err()
            {
                // n_overflow_final
                continue;
            }
            let hits = match tr {
                Some(t) => {
                    ftr_inside_scan_hb(
                        c,
                        &t.trp,
                        &wk.b,
                        &mut wk.trmx,
                        p,
                        sq,
                        es,
                        ee,
                        self.t as f32,
                        self.o.null3,
                        0.0,
                    )
                    .scan
                    .hits
                }
                None => {
                    inside_scan_hb(
                        c,
                        &wk.b,
                        &mut wk.aw.mx,
                        sq,
                        es,
                        ee,
                        self.t as f32,
                        self.o.null3,
                        0.0,
                    )
                    .scan
                    .hits
                }
            };
            for h in hits {
                let res = &sq[(h.start - 1) as usize..h.stop as usize];
                let (bias, gc) = bias_gc(c, self.o.null3, res);
                // pli_align_hit() with the bands of the envelope's scan
                let a = match tr {
                    Some(t) => tr_align_hit(
                        c,
                        &t.trp,
                        &wk.b,
                        sq,
                        h.start,
                        h.stop,
                        h.mode,
                        p,
                        hb.mxsize,
                        &mut wk.traw,
                    )
                    .map(|(a, _)| a),
                    None => align_hit(c, &wk.b, sq, h.start, h.stop, hb.mxsize, &mut wk.aw),
                }
                .map_err(|e| {
                    Error::Input(format!(
                        "aligning a hit of {} residues needs a {:.1} Mb matrix, more than twice the {:.1} Mb its search used",
                        res.len(),
                        e.mb,
                        hb.mxsize
                    ))
                })?;
                let sc = if self.o.null3 { a.sc - bias } else { a.sc };
                out.ali.push(Some(Ali::Cm(HbAli {
                    tr: a.tr,
                    ppstr: a.ppstr,
                    avgpp: a.avgpp,
                    sc,
                    tri: TrInfo {
                        pass: p,
                        have_i0: h.start == 1,
                        have_j0: h.stop == sq.len() as i64,
                    },
                })));
                out.hits.push(CmHit {
                    seq,
                    start: h.start + offset,
                    stop: h.stop + offset,
                    in_rc,
                    score: h.score,
                    bias,
                    gc,
                    cfrom: 0,
                    cto: 0,
                    pvalue: exp_surv(h.score as f64, self.final_mu, self.final_lambda),
                    evalue: 0.0,
                    pass: p,
                    removed: false,
                    reported: false,
                    included: false,
                });
            }
        }
        Ok(())
    }
}

/// Searches `seqs` (digital RNA) with one model, `raw` as read and `c` configured, as
/// cmsearch does.
pub fn cmsearch(raw: &Cm, c: &Configured, seqs: &[Seq], o: &SearchOpts) -> Result<CmResult> {
    cmsearch_cached(&SearchCache::default(), raw, c, seqs, o)
}

/// [`cmsearch`], keeping what it sets up for the model in `cache` (one per configured model)
/// from one call to the next.
pub fn cmsearch_cached(
    cache: &SearchCache,
    raw: &Cm,
    c: &Configured,
    seqs: &[Seq],
    o: &SearchOpts,
) -> Result<CmResult> {
    let cm = &c.cm;
    // cm_pli_NewModel(): HMM-only or not; cmsearch needs the CM's E-value parameters unless
    // it is
    let hmmonly = o.hmmonly_for(c.mode, cm.nbp());
    let ecm = match &cm.exp {
        _ if hmmonly => None,
        Some(exp) => Some(exp),
        None => {
            return Err(Error::Input(format!(
                "model {} has no E-value parameters (ECM lines): run cmcalibrate on it first",
                cm.name
            )));
        }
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
    let ecm = ecm.map(|exp| (&exp[fmode], &exp[final_mode]));
    let h = &o.hmmonly;
    let ov = Overrides {
        f6: o.f6,
        hmm_f1: h.f1,
        hmm_f2: h.f2,
        hmm_f3: h.f3,
        hmm_max: h.max,
        hmm_nobias: h.nobias,
        hmm_nonull2: h.nonull2,
        ..Overrides::default()
    };
    let th = Thresholds::new(o.strategy.pipeline(), z, o.fz, &ov);
    let max_w = (1.0f32 * c.w as f32).max(1.25f32 * cm.clen as f32) as usize;
    let p7 = match o.strategy.hmm() {
        true => Some(cache.filter(raw, c.w, th)?),
        false => None,
    };
    // the final threshold (pli->T), the effective search space of the E-values, the CYK
    // filter's cutoff and the final stage's E-value parameters
    let (t, eff, fcyk_cutoff, final_mu, final_lambda) = match (ecm, &p7) {
        (Some((fe, fe_final)), _) => {
            let eff = fe_final.eff_dbsize(z as f64);
            // E2ScoreGivenExpInfo(), in float
            let t = if o.by_e {
                (fe_final.mu_extrap + (o.e / eff).ln() / (-fe_final.lambda)) as f32 as f64
            } else {
                o.t
            };
            let fcyk_cutoff = (fe.mu_extrap + th.f6.ln() / (-fe.lambda)) as f32;
            (t, eff, fcyk_cutoff, fe_final.mu_extrap, fe_final.lambda)
        }
        // HMM-only: cm_p7_E2Score(), and E-values over the hits of the filter HMM's MAXL
        (None, Some(f)) => {
            let maxl = hmmonly::max_length(f)?;
            let t = if o.by_e {
                hmmonly::e2score(o.e, z as f64, maxl, f.ev.lftau, f.ev.lflambda)
            } else {
                o.t
            };
            (t, hmmonly::eff_dbsize(z as f64, maxl), 0.0, 0.0, 0.0)
        }
        (None, None) => unreachable!("an HMM-only search has its filter HMM"),
    };
    let hb = p7.map(|p7| {
        // F6env = ESL_MIN(1.0, F6 * (float) cykenvx), and the score of that P-value
        let f6env = (th.f6 * CYKENVX).min(1.0);
        let (cyk_env_cutoff, fcyk_mu, fcyk_lambda) = match ecm {
            Some((fe, _)) => (
                (fe.mu_extrap + f6env.ln() / (-fe.lambda)) as f32,
                fe.mu_extrap,
                fe.lambda,
            ),
            None => (0.0, 0.0, 0.0),
        };
        HbStages {
            p7,
            cp9: cache
                .cp9
                .get_or_init(|| Arc::new(Cp9::for_model(raw, c)))
                .clone(),
            md: cache
                .md
                .get_or_init(|| Arc::new(ModelDisplay::new(c)))
                .clone(),
            f6: th.f6,
            cyk_env_cutoff,
            fcyk_mu,
            fcyk_lambda,
            mxsize: mxsize_limit_from_w(c.w),
            tr: ((o.trunc || o.anytrunc) && !hmmonly).then(|| TrStages {
                trp: TrPenalties::new(raw),
                cp9s: Cp9::truncated(raw, c),
            }),
        }
    });
    let plan = Plan {
        c,
        sm: (!o.strategy.hmm()).then(|| ScanModel::new(c)),
        o,
        fcyk_cutoff,
        t,
        final_mu,
        final_lambda,
        hb,
        hmmonly,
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
    let nres_std = nres * (o.top as u64 + o.bottom as u64);
    let found: Vec<(StrandHits, Vec<Option<AliDisplay>>)> = tasks
        .par_iter()
        .map_init(
            || {
                plan.hb.as_ref().map(|hb| HbWork {
                    fw: hb.p7.work(),
                    b: hmmband::Bands::new(hb.cp9.m, cm.m),
                    bw: BandWork::default(),
                    aw: AlignWork::default(),
                    trmx: TrHbMx::default(),
                    traw: TrAlignWork::default(),
                })
            },
            |wk, &(w, in_rc)| -> Result<_> {
                let res = &seqs[w.seq].dsq[w.start - 1..w.end];
                let rc: Vec<u8>;
                let strand = if in_rc {
                    rc = res
                        .iter()
                        .rev()
                        .map(|&x| Alphabet::Rna.complement(x).unwrap_or(x))
                        .collect();
                    &rc[..]
                } else {
                    res
                };
                // the ends of the target the window holds, on the strand searched
                // (sq->start == 1, sq->end == sq->L, swapped on the reverse strand)
                let srcl = seqs[w.seq].dsq.len();
                let (first, last) = (w.start == 1, w.end == srcl);
                let (have5term, have3term) = if in_rc { (last, first) } else { (first, last) };
                let mut sh = match (&plan.hb, wk.as_mut()) {
                    (Some(hb), Some(wk)) if plan.hmmonly => {
                        plan.strand_hmmonly(hb, wk, strand, w.seq, in_rc)?
                    }
                    (Some(hb), Some(wk)) => {
                        plan.strand_hb(hb, wk, strand, w.seq, in_rc, have5term, have3term)?
                    }
                    _ => plan.strand(strand, w.seq, in_rc),
                };
                let mut ads = Vec::with_capacity(sh.hits.len());
                for (h, a) in sh.hits.iter_mut().zip(sh.ali.iter_mut()) {
                    let (ws, we) = (h.start, h.stop);
                    if !in_rc {
                        h.start += w.start as i64 - 1;
                        h.stop += w.start as i64 - 1;
                    } else {
                        // cm_tophits_UpdateHitPositions(): the reverse complement starts at
                        // `end`
                        h.start = w.end as i64 - h.start + 1;
                        h.stop = w.end as i64 - h.stop + 1;
                    }
                    let ad = a.take().map(|a| {
                        let ad = match a {
                            Ali::Hmm(mut ad) => {
                                (ad.sqfrom, ad.sqto) = (h.start, h.stop);
                                ad.sqname = seqs[h.seq].name.clone();
                                ad
                            }
                            Ali::Cm(a) => {
                                let hb = plan.hb.as_ref().expect("HMM banded alignments");
                                alidisplay_tr(
                                    c,
                                    &hb.md,
                                    &a.tr,
                                    a.ppstr.as_deref(),
                                    a.sc,
                                    a.avgpp,
                                    &strand[(ws - 1) as usize..we as usize],
                                    &seqs[h.seq].name,
                                    h.start,
                                    h.stop,
                                    a.tri,
                                )
                            }
                        };
                        h.cfrom = ad.cfrom_emit;
                        h.cto = ad.cto_emit;
                        ad
                    });
                    ads.push(ad);
                }
                Ok((sh, ads))
            },
        )
        .collect::<Result<_>>()?;
    let mut hits = Vec::new();
    let mut alis = Vec::new();
    let (mut past_cyk, mut past_cyk_res) = (0, 0);
    let mut nres_researched = 0;
    let mut counts = Counts::default();
    for (s, ads) in found {
        past_cyk += s.past_cyk;
        past_cyk_res += s.past_cyk_res;
        nres_researched += s.nres_re;
        counts.add(&s.counts);
        hits.extend(s.hits);
        alis.extend(ads);
    }
    // pass 5 searches every residue again on each strand, as the standard pass does
    if o.anytrunc && plan.hb.as_ref().is_some_and(|hb| hb.tr.is_some()) {
        nres_researched += nres_std;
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
            .then(y.pass.cmp(&x.pass))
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
        th,
        counts,
        nres_searched: nres_std + nres_researched,
        nres_researched,
        ali: alis,
        hmmonly,
        pass5_overlap: if o.anytrunc && hmmonly {
            let searched: u64 = tasks
                .iter()
                .map(|(w, _)| (w.end - w.start + 1) as u64)
                .sum();
            searched - nres_std
        } else {
            0
        },
    };
    if !o.strategy.hmm() {
        align_reported(c, seqs, o, &mut res);
    }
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
        _ => None,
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
