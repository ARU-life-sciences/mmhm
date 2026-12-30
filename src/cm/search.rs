//! cmsearch's pipeline (`cm_Pipeline()` in `cm_pipeline.c`, `serial_loop()` in `cmsearch.c`):
//! the default, `--mid`, `--rfam`, `--nohmm` and `--max`, with or without the passes that look
//! for hits truncated at the ends of the targets (the HMM pipelines only; see
//! [`super::trunc`]).
//!
//! [`cmsearch`] searches sequences held in memory with one model, [`cmsearch_stream`] a
//! target read from a file a few windows at a time, and [`cmsearch_cached`] keeps per-model
//! set-up ([`SearchCache`]) between calls. [`SearchOpts`] holds cmsearch's options and
//! [`Strategy`] its pipelines; a search returns a [`CmResult`] of [`CmHit`]s with their
//! alignments, which [`crate::cm::report`], [`crate::cm::tblout`] and [`crate::cm::cmscan`]
//! write as Infernal does. The search's own description follows, for readers comparing it
//! with Infernal.
//!
//! Each target sequence is read in windows of 100,000 new residues with up to `maxW` residues
//! of the window before as context (`esl_sqio_ReadWindow()`), and each window is searched on
//! both strands. With `--nohmm`, a CYK scan with the tight bands (beta 1e-7) and a cutoff of
//! P = 1e-4 finds where hits may be; each of its hits widened by W-1 on both sides, merged
//! where they overlap, is scanned with Inside and the loose bands (beta 1e-15). With `--max`,
//! the whole window is scanned with Inside, without bands. Hits are kept above the score that
//! the reporting E-value implies, with the null3 correction.
//!
//! The other pipelines start with the filter HMM (`P7Filter`), whose envelopes go to the CM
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
//! (pass 5, `super::anytrunc`).
//!
//! A local search of a model without base pairs, and of every model with `--hmmonly`, uses
//! the filter HMM alone (`super::hmmonly`), unless `--nohmmonly`.
//!
//! Windows are searched on the thread pool and their hits put back in Infernal's order (window
//! by window, top strand then bottom), which decides ties when the hits are sorted. Then, as
//! cmsearch: E-values, greedy removal of overlapping hits (from overlapping windows too),
//! sorting by E-value and the reporting and inclusion thresholds.
//!
//! cmsearch reads its target file a window at a time, after a first pass that counts its
//! residues (the search space sets the filters' thresholds). [`cmsearch_stream`] does the
//! same, a segment of a few windows at a time read while the segments before it are searched
//! (window by window and strand by strand, with no wait between segments), so that the target
//! is never held whole; [`cmsearch`] searches sequences held in memory (cmscan's query, or a
//! target read from stdin). Both give the same results.

use std::collections::VecDeque;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, OnceLock};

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
use crate::pipeline::longtarget::Strands;
use crate::pipeline::ltstream::{Piece, Segment, SegmentReader};
use crate::seqfile::{FastaStream, Seq};

/// New residues per window (`CM_MAX_RESIDUE_COUNT`): targets are searched in windows of this
/// many residues, each with up to [`CmResult::max_w`] residues of the window before.
pub const WINDOW: usize = 100_000;

/// Which of cmsearch's pipelines a search runs: its acceleration options.
///
/// [`Strategy::Default`] is cmsearch's default. The HMM pipelines (all but `Max` and `NoHmm`)
/// screen each window with the model's filter HMM before the CM stages run.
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
    /// The filter settings of this pipeline ([`Pipeline`]), from which the filters'
    /// thresholds are set ([`Thresholds::new`]).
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
///
/// The [`Default`] is cmsearch `-g --nohmm --notrunc` (glocal, the query-dependent banded CYK
/// filter and Inside, no truncated hits), with cmsearch's default thresholds (`-E 10`,
/// `--incE 0.01`) on both strands.
///
/// # Examples
///
/// cmsearch's own defaults (local, the HMM filter pipeline, truncated hits at the ends):
///
/// ```
/// use mmhm::cm::Mode;
/// use mmhm::cm::search::{SearchOpts, Strategy};
///
/// let opts = SearchOpts {
///     strategy: Strategy::Default,
///     mode: Mode::Local,
///     trunc: true,
///     ..SearchOpts::default()
/// };
/// assert!(opts.by_e && opts.e == 10.0 && opts.top && opts.bottom);
/// ```
#[derive(Clone, Debug)]
pub struct SearchOpts {
    /// The pipeline: `--max`, `--nohmm`, `--mid`, `--rfam` or the default.
    pub strategy: Strategy,
    /// Local (cmsearch's default) or glocal (`-g`): the mode to configure the model in
    /// ([`crate::cm::config::configure`]). The search itself goes by the mode of the
    /// [`Configured`] model it is given.
    pub mode: Mode,
    /// Report by E-value (`-E`, the default) or by bit score (`-T`).
    pub by_e: bool,
    /// Reporting E-value threshold (`-E`, default 10): hits with an E-value at most this are
    /// reported, when `by_e`.
    pub e: f64,
    /// Reporting bit score threshold (`-T`): hits scoring at least this are reported, when not
    /// `by_e`.
    pub t: f64,
    /// Inclusion E-value threshold (`--incE`, default 0.01). As Infernal
    /// (`cm_pli_TargetIncludable()`), the E-value threshold applies when reporting is by
    /// E-value and the score one (`inc_t`) when it is by score.
    pub inc_e: f64,
    /// Inclusion bit score threshold (`--incT`, default 0), used when reporting is by score.
    pub inc_t: f64,
    /// Search space size in residues (`-Z` times 1e6); by default the target's residues times
    /// the number of strands searched.
    pub z: Option<i64>,
    /// Search the top strand (`false`: `--bottomonly`).
    pub top: bool,
    /// Search the bottom strand, the reverse complement (`false`: `--toponly`).
    pub bottom: bool,
    /// Correct hit scores with the null3 model (`false`: `--nonull3`).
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

/// cmsearch's options of the HMM-only pipeline, which searches a model with its filter HMM
/// alone: `--hmmonly` (every model), `--nohmmonly` (none, not even those without base pairs),
/// and `--hmmF1`, `--hmmF2`, `--hmmF3`, `--hmmmax`, `--hmmnobias`, `--hmmnonull2`.
///
/// The default is cmsearch's: the HMM-only pipeline for models without base pairs, in local
/// searches with the HMM pipelines ([`SearchOpts::hmmonly_for`]).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HmmOnlyOpts {
    /// `--hmmonly`: search every model with its filter HMM alone (in local searches with the
    /// HMM pipelines).
    pub always: bool,
    /// `--nohmmonly`: never search a model with its filter HMM alone.
    pub never: bool,
    /// `--hmmF1`: P-value threshold of the HMM-only SSV and MSV bias filters (default 0.02).
    pub f1: Option<f64>,
    /// `--hmmF2`: P-value threshold of the HMM-only Viterbi filter (default 1e-3).
    pub f2: Option<f64>,
    /// `--hmmF3`: P-value threshold of the HMM-only Forward filter (default 1e-5).
    pub f3: Option<f64>,
    /// `--hmmmax`: no Viterbi, Forward or bias filter, and SSV at P <= 0.3.
    pub max: bool,
    /// `--hmmnobias`: no bias filter.
    pub nobias: bool,
    /// `--hmmnonull2`: no null2 correction of the hits' scores.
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

/// One hit of a model to a target sequence (Infernal's `CM_HIT`), in the target's
/// coordinates.
///
/// Coordinates are 1-based and inclusive; on the bottom strand `start > stop`, both counted
/// on the top strand. A hit's E-value is its P-value times the expected number of hits in
/// the search space ([`crate::cm::ExpInfo::eff_dbsize`]).
#[derive(Clone, Debug)]
pub struct CmHit {
    /// Index of the target sequence (into the sequences searched, or [`Streamed::seqs`]).
    pub seq: usize,
    /// First residue of the hit (the greater coordinate on the bottom strand).
    pub start: i64,
    /// Last residue of the hit (the smaller coordinate on the bottom strand).
    pub stop: i64,
    /// Found on the bottom strand (the reverse complement).
    pub in_rc: bool,
    /// Bit score: the final stage's Inside score, minus the null3 correction `bias` when
    /// `null3` is on; for a hit of the filter HMM alone (pass 6), the filter HMM's score.
    pub score: f32,
    /// The null3 correction of the whole hit in bits (`hit->bias`; 0 with `--nonull3`).
    pub bias: f32,
    /// G+C fraction of the hit.
    pub gc: f32,
    /// First model (consensus) position of the alignment (`cfrom_emit`); 0 for a hit without
    /// an alignment.
    pub cfrom: i32,
    /// Last model (consensus) position of the alignment (`cto_emit`); 0 for a hit without an
    /// alignment.
    pub cto: i32,
    /// P-value of the score.
    pub pvalue: f64,
    /// E-value: the expected number of hits scoring this well by chance in the search space.
    pub evalue: f64,
    /// The pipeline pass that found it (`pass_idx`): 1 for the standard pass, 2 to 4 for
    /// hits truncated 5', 3' or both at the target's ends, 5 for hits truncated anywhere, 6
    /// for the filter HMM's ([`pass`]).
    pub pass: usize,
    /// Removed as overlapping a better hit.
    pub removed: bool,
    /// Passed the reporting threshold (and not removed).
    pub reported: bool,
    /// Passed the inclusion threshold (and reported).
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

/// What a search of one model found: the hits, their order, their alignments, and the
/// pipeline's counts for the statistics summary.
///
/// Read the hits in report order with `order`: `for &i in &res.order { let h = &res.hits[i];
/// ... }`, skipping hits that are not `reported`.
pub struct CmResult {
    /// Every hit in Infernal's order of discovery (`th->unsrt`), duplicates included.
    pub hits: Vec<CmHit>,
    /// Indexes into `hits`, sorted by E-value (`th->hit` after `cm_tophits_SortByEvalue`).
    pub order: Vec<usize>,
    /// Number of hits reported.
    pub nreported: usize,
    /// Number of hits included.
    pub nincluded: usize,
    /// `maxW`, the context kept between windows.
    pub max_w: usize,
    /// The bit score a hit had to reach (`pli->T`).
    pub t: f64,
    /// The search space in residues, which the filters' thresholds and the E-values used
    /// (`pli->Z`).
    pub z: i64,
    /// Number of target sequences.
    pub nseqs: usize,
    /// Number of residues in the target sequences (one strand).
    pub nres: u64,
    /// Windows that passed the CYK filter, and the residues in them (both strands).
    pub past_cyk: u64,
    /// Residues in the windows that passed the CYK filter (both strands).
    pub past_cyk_res: u64,
    /// The filters' switches and thresholds, and what passed the HMM stages.
    pub th: Thresholds,
    /// Windows and envelopes that passed each HMM filter stage, and the residues in them.
    pub counts: Counts,
    /// Residues searched, by every pass: each residue once per strand searched, and the
    /// residues searched again for truncated hits.
    pub nres_searched: u64,
    /// The residues searched again for truncated hits (the passes after the first).
    pub nres_researched: u64,
    /// The alignment of each hit, by index into `hits`: `Some` for every reported hit (the HMM
    /// pipelines align every hit, `--nohmm` and `--max` only the reported ones).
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
    /// `maxW`, the context kept between windows.
    max_w: usize,
    /// The search space, residues, and the effective one of the E-values.
    z: i64,
    eff: f64,
    th: Thresholds,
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
/// searches one model many times, as cmscan does ([`cmsearch_cached`]).
///
/// Use one cache per configured model, and only with that model: what it holds is not
/// checked against the model it is given. It is small (a few times the model's size), can be
/// shared between threads, and starts empty ([`SearchCache::default`]). The results are the
/// same without it.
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

/// What one strand of one window found, in the target's coordinates.
struct Found {
    sh: StrandHits,
    /// The alignment of each hit made at once (the HMM banded path's).
    ads: Vec<Option<AliDisplay>>,
    /// The residues of each hit on its strand, for the alignments of `--nohmm` and `--max`,
    /// made for the reported hits at the end ([`align_reported`]); empty on the HMM banded
    /// path.
    res: Vec<Vec<u8>>,
    /// Residues of the window, its context included.
    wlen: u64,
}

/// What the windows found, added up in Infernal's order.
#[derive(Default)]
struct Tally {
    hits: Vec<CmHit>,
    alis: Vec<Option<AliDisplay>>,
    res: Vec<Vec<u8>>,
    past_cyk: u64,
    past_cyk_res: u64,
    nres_researched: u64,
    counts: Counts,
    /// Residues of the windows searched, context included, once per strand.
    searched: u64,
}

impl Tally {
    /// A window's counts (sums, so in any order).
    fn count(&mut self, f: &Found) {
        self.past_cyk += f.sh.past_cyk;
        self.past_cyk_res += f.sh.past_cyk_res;
        self.nres_researched += f.sh.nres_re;
        self.counts.add(&f.sh.counts);
        self.searched += f.wlen;
    }

    /// A window's hits, after those of the windows before it.
    fn extend(&mut self, f: Found) {
        self.hits.extend(f.sh.hits);
        self.alis.extend(f.ads);
        self.res.extend(f.res);
    }
}

/// The search space: `-Z`, or the target's `nres` residues on each strand searched.
fn search_space(o: &SearchOpts, nres: u64) -> i64 {
    o.z.unwrap_or_else(|| {
        let both = o.top && o.bottom;
        nres as i64 * if both { 2 } else { 1 }
    })
}

impl<'a> Plan<'a> {
    /// `cm_pli_NewModel()` for a search space of `z` residues.
    fn new(
        cache: &SearchCache,
        raw: &Cm,
        c: &'a Configured,
        z: i64,
        o: &'a SearchOpts,
    ) -> Result<Plan<'a>> {
        let cm = &c.cm;
        // HMM-only or not; cmsearch needs the CM's E-value parameters unless it is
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
        Ok(Plan {
            c,
            sm: (!o.strategy.hmm()).then(|| ScanModel::new(c)),
            o,
            fcyk_cutoff,
            t,
            final_mu,
            final_lambda,
            hb,
            hmmonly,
            max_w,
            z,
            eff,
            th,
        })
    }

    /// A work space for the HMM banded path (none for `--nohmm` and `--max`).
    fn work(&self) -> Option<HbWork> {
        self.hb.as_ref().map(|hb| HbWork {
            fw: hb.p7.work(),
            b: hmmband::Bands::new(hb.cp9.m, self.c.cm.m),
            bw: BandWork::default(),
            aw: AlignWork::default(),
            trmx: TrHbMx::default(),
            traw: TrAlignWork::default(),
        })
    }

    /// `cm_Pipeline()` on one strand of one window, whose residues on the top strand are `res`
    /// and whose sequence is called `name`. `ends`: the window holds the first and the last
    /// residue of its sequence (`sq->start == 1`, `sq->end == sq->L`).
    fn window(
        &self,
        wk: &mut Option<HbWork>,
        res: &[u8],
        w: &Window,
        in_rc: bool,
        ends: (bool, bool),
        name: &str,
    ) -> Result<Found> {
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
        // the ends of the target the window holds, on the strand searched (swapped on the
        // reverse strand)
        let (first, last) = ends;
        let (have5term, have3term) = if in_rc { (last, first) } else { (first, last) };
        let mut sh = match (&self.hb, wk.as_mut()) {
            (Some(hb), Some(wk)) if self.hmmonly => {
                self.strand_hmmonly(hb, wk, strand, w.seq, in_rc)?
            }
            (Some(hb), Some(wk)) => {
                self.strand_hb(hb, wk, strand, w.seq, in_rc, have5term, have3term)?
            }
            _ => self.strand(strand, w.seq, in_rc),
        };
        let keep_res = self.hb.is_none();
        let mut ads = Vec::with_capacity(sh.hits.len());
        let mut hres = Vec::new();
        for (h, a) in sh.hits.iter_mut().zip(sh.ali.iter_mut()) {
            let (ws, we) = (h.start, h.stop);
            if keep_res {
                hres.push(strand[(ws - 1) as usize..we as usize].to_vec());
            }
            if !in_rc {
                h.start += w.start as i64 - 1;
                h.stop += w.start as i64 - 1;
            } else {
                // cm_tophits_UpdateHitPositions(): the reverse complement starts at `end`
                h.start = w.end as i64 - h.start + 1;
                h.stop = w.end as i64 - h.stop + 1;
            }
            let ad = a.take().map(|a| {
                let ad = match a {
                    Ali::Hmm(mut ad) => {
                        (ad.sqfrom, ad.sqto) = (h.start, h.stop);
                        ad.sqname = name.to_string();
                        ad
                    }
                    Ali::Cm(a) => {
                        let hb = self.hb.as_ref().expect("HMM banded alignments");
                        alidisplay_tr(
                            self.c,
                            &hb.md,
                            &a.tr,
                            a.ppstr.as_deref(),
                            a.sc,
                            a.avgpp,
                            &strand[(ws - 1) as usize..we as usize],
                            name,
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
        sh.ali = Vec::new();
        Ok(Found {
            sh,
            ads,
            res: hres,
            wlen: res.len() as u64,
        })
    }

    /// cmsearch once every window is searched: E-values, overlapping hits removed, the hits
    /// sorted by E-value, the thresholds, and the alignments of the reported hits of `--nohmm`
    /// and `--max`. `nres` and `nseqs` are the target's residues and sequences; `seqs` holds
    /// the sequences of the hits (`hits[i].seq`), for the alignments' names.
    fn finish(self, t: Tally, nres: u64, nseqs: usize, seqs: &[Seq]) -> CmResult {
        let o = self.o;
        let Tally {
            mut hits,
            alis,
            res: hres,
            past_cyk,
            past_cyk_res,
            mut nres_researched,
            counts,
            searched,
        } = t;
        // every residue once per strand searched: Infernal counts each window and then takes
        // its context back off (cm_pli_AdjustNresForOverlaps())
        let nres_std = nres * (o.top as u64 + o.bottom as u64);
        // pass 5 searches every residue again on each strand, as the standard pass does
        if o.anytrunc && self.hb.as_ref().is_some_and(|hb| hb.tr.is_some()) {
            nres_researched += nres_std;
        }

        // cm_tophits_ComputeEvalues()
        for h in &mut hits {
            h.evalue = h.pvalue * self.eff;
        }
        // cm_tophits_SortForOverlapRemoval() and cm_tophits_RemoveOrMarkOverlaps(): stable
        // sorts from the order of discovery, as glibc's qsort (a merge sort) is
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
            max_w: self.max_w,
            t: self.t,
            z: self.z,
            nseqs,
            nres,
            past_cyk,
            past_cyk_res,
            th: self.th,
            counts,
            nres_searched: nres_std + nres_researched,
            nres_researched,
            ali: alis,
            hmmonly: self.hmmonly,
            pass5_overlap: if o.anytrunc && self.hmmonly {
                searched - nres_std
            } else {
                0
            },
        };
        if !o.strategy.hmm() {
            align_reported(self.c, seqs, o, &mut res, &hres);
        }
        res
    }
}

/// Searches `seqs` with one model as cmsearch does: `raw` the model as read, `c` the same
/// model configured ([`crate::cm::config::configure`]), `o` the options.
///
/// `seqs` are digital RNA or DNA sequences ([`Alphabet::Rna`] codes, as
/// [`crate::seqfile::read_fasta`] reads them with that alphabet), searched on both strands
/// unless `o` says otherwise, in windows of [`WINDOW`] residues. The search space is `o.z`,
/// or the residues of `seqs` times the strands searched. Each window and strand is a task on
/// the current rayon thread pool; the result does not depend on the number of threads.
/// cmsearch's statistics summary and reports are written from the result by
/// [`crate::cm::report`] and [`crate::cm::tblout`].
///
/// # Errors
///
/// [`Error::Input`] if the model has no E-value parameters (no `ECM` lines: it was not
/// calibrated with cmcalibrate) and is not searched with its filter HMM alone; if the HMM
/// pipelines need its filter HMM and it is missing, has no `STATS LOCAL` lines or no `MAXL`
/// line, or is not an RNA model; or if aligning a hit needs a matrix more than twice the
/// size limit its search used. [`Error::Format`] if the filter HMM's text cannot be parsed.
///
/// # Examples
///
/// cmsearch `-g --nohmm --notrunc` (the [`SearchOpts`] default), whose hits Infernal 1.1.5
/// gives as these:
///
/// ```
/// use mmhm::Alphabet;
/// use mmhm::cm::search::{SearchOpts, cmsearch};
/// use mmhm::cm::{config::configure, read_cms};
/// use mmhm::seqfile::read_fasta;
///
/// # fn main() -> mmhm::Result<()> {
/// # let (cm_path, fa_path) = ("tests/data/cm/tRNA5.c.cm", "tests/data/cm/targets.fa");
/// let cm = read_cms(cm_path)?.remove(0);
/// let opts = SearchOpts::default();
/// let c = configure(&cm, opts.mode, Some((1e-7, 1e-15)))?;
/// let seqs = read_fasta(fa_path, Alphabet::Rna)?;
/// let res = cmsearch(&cm, &c, &seqs, &opts)?;
/// assert_eq!((res.nreported, res.nincluded), (11, 11));
/// let best = &res.hits[res.order[0]];
/// assert_eq!(seqs[best.seq].name, "trna_flank");
/// assert_eq!((best.start, best.stop, best.in_rc), (301, 373, false));
/// assert_eq!(format!("{:.1} {:.1e}", best.score, best.evalue), "81.3 4.2e-16");
/// // the alignment of every reported hit
/// let ali = res.ali[res.order[0]].as_ref().expect("reported");
/// assert_eq!((ali.cfrom_emit, ali.cto_emit), (1, 72));
/// # Ok(())
/// # }
/// ```
pub fn cmsearch(raw: &Cm, c: &Configured, seqs: &[Seq], o: &SearchOpts) -> Result<CmResult> {
    cmsearch_cached(&SearchCache::default(), raw, c, seqs, o)
}

/// [`cmsearch`], keeping what it sets up for the model in `cache` from one call to the next.
///
/// The results are those of [`cmsearch`]. Use one [`SearchCache`] per configured model: a
/// search of many short sequences one at a time with one model (as cmscan's) then sets the
/// model up once.
///
/// # Errors
///
/// As [`cmsearch`].
///
/// # Examples
///
/// ```
/// use mmhm::Alphabet;
/// use mmhm::cm::search::{SearchCache, SearchOpts, Strategy, cmsearch_cached};
/// use mmhm::cm::{config::configure, read_cms};
/// use mmhm::seqfile::read_fasta;
///
/// # fn main() -> mmhm::Result<()> {
/// # let (cm_path, fa_path) = ("tests/data/cm/tRNA5.c.cm", "tests/data/cm/targets.fa");
/// let cm = read_cms(cm_path)?.remove(0);
/// let opts = SearchOpts { strategy: Strategy::Default, ..SearchOpts::default() };
/// let c = configure(&cm, opts.mode, None)?;
/// let cache = SearchCache::default();
/// // each sequence searched on its own, the model set up once
/// let mut with_hits = Vec::new();
/// for sq in &read_fasta(fa_path, Alphabet::Rna)?[..10] {
///     let res = cmsearch_cached(&cache, &cm, &c, std::slice::from_ref(sq), &opts)?;
///     if res.nreported > 0 {
///         with_hits.push(sq.name.clone());
///     }
/// }
/// assert!(with_hits.iter().any(|n| n == "mrum-tRNA.1"));
/// # Ok(())
/// # }
/// ```
pub fn cmsearch_cached(
    cache: &SearchCache,
    raw: &Cm,
    c: &Configured,
    seqs: &[Seq],
    o: &SearchOpts,
) -> Result<CmResult> {
    let nres: u64 = seqs.iter().map(|s| s.dsq.len() as u64).sum();
    let plan = Plan::new(cache, raw, c, search_space(o, nres), o)?;
    let wins = windows(seqs, plan.max_w);
    // one task per window and strand, collected in Infernal's order: each window's top
    // strand, then its bottom strand
    let tasks: Vec<(&Window, bool)> = wins
        .iter()
        .flat_map(|w| [(w, false), (w, true)])
        .filter(|&(_, rc)| if rc { o.bottom } else { o.top })
        .collect();
    let found: Vec<Found> = tasks
        .par_iter()
        .map_init(
            || plan.work(),
            |wk, &(w, in_rc)| {
                let sq = &seqs[w.seq];
                let ends = (w.start == 1, w.end == sq.dsq.len());
                plan.window(wk, &sq.dsq[w.start - 1..w.end], w, in_rc, ends, &sq.name)
            },
        )
        .collect::<Result<_>>()?;
    let mut tally = Tally::default();
    for f in found {
        tally.count(&f);
        tally.extend(f);
    }
    Ok(plan.finish(tally, nres, seqs.len(), seqs))
}

/// How [`cmsearch_stream`] reads its target: segments of `seg_windows` windows (of
/// [`WINDOW`] new residues; a segment may hold many short sequences), up to `in_flight` of
/// them searched at once while the next is read.
///
/// The results do not depend on these settings; memory use and speed do. Make one with
/// [`StreamOpts::for_threads`].
#[derive(Clone, Copy, Debug)]
pub struct StreamOpts {
    /// Windows per segment (at least 1 is used).
    pub seg_windows: usize,
    /// Segments searched at once while the next is read (at least 1 is used).
    pub in_flight: usize,
}

impl StreamOpts {
    /// For a search on `threads` threads: half a window a thread to a segment, and four
    /// segments searched at once, i.e. about two windows a thread (cmsearch's work queue holds
    /// two blocks of up to 100,000 residues a thread).
    pub fn for_threads(threads: usize) -> StreamOpts {
        StreamOpts {
            seg_windows: threads.div_ceil(2).max(1),
            in_flight: 4,
        }
    }
}

/// The residues a work space of [`cmsearch_stream`] searches before it is dropped. Its
/// HMM-banded matrices grow to the largest envelope it has met; kept for the whole run (as
/// Infernal keeps one a thread) they took `-g --mid` on 8 Mb at 4 threads to 307-334 MB, against
/// 237-251 MB with this (main 233-298 MB, which dropped them with each split of its task list).
/// Making one again costs nothing measurable at three windows (a sequence of 2 kb makes one
/// for every 150; one for every window took snR75 x 166 Mb in 2 kb pieces from 3.6 to 7.8 s).
const WORK_RESIDUES: usize = 3 * WINDOW;

/// What [`cmsearch_stream`] found: the search's result and the target sequences its hits
/// are on.
pub struct Streamed {
    /// The result, as [`cmsearch`] gives it for the whole target, except that each hit's
    /// [`CmHit::seq`] indexes `seqs`.
    pub res: CmResult,
    /// The target sequences that have hits, which `res.hits[i].seq` indexes: names and
    /// descriptions, without their residues, and their lengths in `lens`.
    pub seqs: Vec<Seq>,
    /// Length in residues of each sequence in `seqs`.
    pub lens: Vec<usize>,
}

/// A target sequence's name and description, and its length once its last residue is read.
struct Meta {
    name: String,
    desc: String,
    len: AtomicUsize,
}

/// A window of a segment: the piece that holds it, and whether it holds the sequence's last
/// residue.
struct Win {
    piece: usize,
    w: Window,
    last: bool,
    meta: Arc<Meta>,
}

/// A segment's pieces and windows, shared by its tasks (and freed when the last one ends).
struct Job {
    pieces: Vec<Piece>,
    wins: Vec<Win>,
}

/// What the tasks of [`cmsearch_stream`] share.
struct Shared {
    /// Every window's counts, and the windows with hits: (task, what it found, its sequence).
    tally: Mutex<Tally>,
    found: Mutex<Vec<(usize, Found, Arc<Meta>)>>,
    /// The first task (in order) that failed, and why.
    err: Mutex<Option<(usize, Error)>>,
    failed: AtomicBool,
    /// Segments being searched, and a signal when one is done.
    busy: Mutex<usize>,
    room: Condvar,
    /// Work spaces not in use, with the residues each has searched.
    works: Mutex<Vec<(HbWork, usize)>>,
}

/// A lock that a panicked holder doesn't poison (a panic is reported anyway).
fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

/// A task's end, even by a panic: the last one of a segment makes room for the next.
struct Done<'s> {
    left: Arc<AtomicUsize>,
    sh: &'s Shared,
}

impl Drop for Done<'_> {
    fn drop(&mut self) {
        if self.left.fetch_sub(1, Ordering::AcqRel) == 1 {
            *lock(&self.sh.busy) -= 1;
            self.sh.room.notify_one();
        }
    }
}

/// [`cmsearch_cached`] on a target read from `stream` a segment at a time, as cmsearch reads
/// its target in windows (`esl_sqio_ReadWindow()`), so that it is never held whole: the same
/// results, with the sequences of the hits ([`Streamed::seqs`]).
///
/// `nres` is the target's size in residues from a first pass over it
/// ([`FastaStream::count`]), which the search space needs before any search
/// (`dbsize_and_seq_lengths()`). Each window and strand is a task on the current rayon pool,
/// started as soon as its segment is read; the calling thread reads, and waits while
/// `so.in_flight` segments are searched (best not one of the pool's threads, which then runs
/// the pool's tasks while it waits). Memory use is a few segments of the target and one work
/// space per thread. `progress` is called with [`FastaStream::text_read`] as segments are
/// read.
///
/// # Errors
///
/// As [`cmsearch`]; and the errors of reading `stream` ([`Error::Io`], or the FASTA errors
/// of [`crate::seqfile::parse_fasta`]), which are reported before an error of the search;
/// and [`Error::Input`] if the target holds another number of residues than `nres` (the
/// file changed between the two passes).
///
/// # Examples
///
/// ```
/// use mmhm::Alphabet;
/// use mmhm::cm::search::{SearchCache, SearchOpts, StreamOpts, Strategy, cmsearch_stream};
/// use mmhm::cm::{config::configure, read_cms};
/// use mmhm::seqfile::FastaStream;
///
/// # fn main() -> mmhm::Result<()> {
/// # let (cm_path, fa_path) = ("tests/data/cm/tRNA5.c.cm", "tests/data/cm/targets.fa");
/// let cm = read_cms(cm_path)?.remove(0);
/// let opts = SearchOpts { strategy: Strategy::Default, ..SearchOpts::default() };
/// let c = configure(&cm, opts.mode, None)?;
/// // the first pass counts the residues, the second searches
/// let (_nseqs, nres) = FastaStream::open(fa_path, Alphabet::Rna)?.count(|_| {})?;
/// let stream = FastaStream::open(fa_path, Alphabet::Rna)?;
/// let so = StreamOpts::for_threads(4);
/// let cache = SearchCache::default();
/// let found = cmsearch_stream(&cache, &cm, &c, stream, nres, &opts, so, &mut |_| {})?;
/// let best = &found.res.hits[found.res.order[0]];
/// assert_eq!(found.seqs[best.seq].name, "trna_flank");
/// assert_eq!(found.lens[best.seq], 676);
/// assert_eq!((best.start, best.stop), (301, 373));
/// # Ok(())
/// # }
/// ```
#[allow(clippy::too_many_arguments)]
pub fn cmsearch_stream(
    cache: &SearchCache,
    raw: &Cm,
    c: &Configured,
    stream: FastaStream,
    nres: u64,
    o: &SearchOpts,
    so: StreamOpts,
    progress: &mut dyn FnMut(u64),
) -> Result<Streamed> {
    let plan = Plan::new(cache, raw, c, search_space(o, nres), o)?;
    let seg_windows = so.seg_windows.max(1);
    let mut reader = SegmentReader::new(
        stream,
        Alphabet::Rna,
        WINDOW,
        seg_windows,
        plan.max_w,
        Strands::Top,
    )
    .text_chunk(seg_windows * WINDOW);
    let strands: Vec<bool> = [false, true]
        .into_iter()
        .filter(|&rc| if rc { o.bottom } else { o.top })
        .collect();
    let shared = Shared {
        tally: Mutex::new(Tally::default()),
        found: Mutex::new(Vec::new()),
        err: Mutex::new(None),
        failed: AtomicBool::new(false),
        busy: Mutex::new(0),
        room: Condvar::new(),
        works: Mutex::new(Vec::new()),
    };
    let (plan_ref, sh, strands) = (&plan, &shared, &strands[..]);
    let mut read_err = None;
    let (mut nseqs, mut seen) = (0usize, 0u64);
    rayon::in_place_scope(|sc| {
        // sequences started and not yet ended, by index
        let mut open: VecDeque<(usize, Arc<Meta>)> = VecDeque::new();
        // window reading of the current sequence: (sequence, residues read, residues of the
        // last window with its context), as windows() keeps them
        let mut rd = (usize::MAX, 0usize, 0usize);
        let mut ntask = 0usize;
        while !sh.failed.load(Ordering::Relaxed) {
            let Segment {
                pieces,
                new_seqs,
                text_end,
            } = match reader.next_segment() {
                Ok(Some(s)) => s,
                Ok(None) => break,
                Err(e) => {
                    read_err = Some(e);
                    break;
                }
            };
            for (name, desc) in new_seqs {
                let len = AtomicUsize::new(0);
                open.push_back((nseqs, Arc::new(Meta { name, desc, len })));
                nseqs += 1;
            }
            let mut wins = Vec::new();
            for (pi, p) in pieces.iter().enumerate() {
                let l = p.top_off + p.top.len();
                seen += (l + 1 - p.new_start) as u64;
                while open.front().is_some_and(|(i, _)| *i < p.seq) {
                    open.pop_front();
                }
                let meta = match open.front() {
                    Some((i, m)) if *i == p.seq => m.clone(),
                    _ => unreachable!("a piece of a sequence that has not started"),
                };
                if rd.0 != p.seq {
                    rd = (p.seq, 0, 0);
                }
                // as windows() cuts a whole sequence: a piece is whole windows of new
                // residues, with the context the first of them needs
                let (mut end, mut prev_n) = (rd.1, rd.2);
                debug_assert_eq!(end + 1, p.new_start);
                while end < l {
                    let ctx = if end == 0 {
                        0
                    } else {
                        plan_ref.max_w.min(prev_n)
                    };
                    let read = WINDOW.min(l - end);
                    let start = end - ctx + 1;
                    end += read;
                    prev_n = ctx + read;
                    debug_assert!(start > p.top_off);
                    wins.push(Win {
                        piece: pi,
                        w: Window {
                            seq: p.seq,
                            start,
                            end,
                        },
                        last: p.last && end == l,
                        meta: meta.clone(),
                    });
                }
                if p.last {
                    // read by the tasks' owner after they all end (the scope's join)
                    meta.len.store(l, Ordering::Relaxed);
                }
                rd = (p.seq, end, prev_n);
            }
            progress(text_end);
            if wins.is_empty() || strands.is_empty() {
                continue;
            }
            let job = Arc::new(Job { pieces, wins });
            {
                let in_flight = so.in_flight.max(1);
                let mut busy = lock(&sh.busy);
                while *busy >= in_flight {
                    // a caller on one of the pool's threads runs its tasks meanwhile
                    drop(busy);
                    let ran = rayon::yield_now() == Some(rayon::Yield::Executed);
                    busy = lock(&sh.busy);
                    if !ran && *busy >= in_flight {
                        // the tasks run on other threads; the last of a segment's signals
                        busy = sh.room.wait(busy).unwrap_or_else(|e| e.into_inner());
                    }
                }
                *busy += 1;
            }
            let left = Arc::new(AtomicUsize::new(job.wins.len() * strands.len()));
            for wi in 0..job.wins.len() {
                for &in_rc in strands {
                    let (job, left) = (job.clone(), left.clone());
                    let task = ntask;
                    ntask += 1;
                    sc.spawn(move |_| {
                        let _done = Done { left, sh };
                        if sh.failed.load(Ordering::Relaxed) {
                            return;
                        }
                        let win = &job.wins[wi];
                        let p = &job.pieces[win.piece];
                        let res = &p.top[win.w.start - 1 - p.top_off..win.w.end - p.top_off];
                        let (mut wk, used) = match lock(&sh.works).pop() {
                            Some((wk, used)) => (Some(wk), used),
                            None => (plan_ref.work(), 0),
                        };
                        let ends = (win.w.start == 1, win.last);
                        let r = plan_ref.window(&mut wk, res, &win.w, in_rc, ends, &win.meta.name);
                        if let Some(wk) = wk {
                            let used = used + res.len();
                            if used < WORK_RESIDUES {
                                lock(&sh.works).push((wk, used));
                            }
                        }
                        match r {
                            Ok(f) => {
                                lock(&sh.tally).count(&f);
                                if !f.sh.hits.is_empty() {
                                    lock(&sh.found).push((task, f, win.meta.clone()));
                                }
                            }
                            Err(e) => {
                                let mut err = lock(&sh.err);
                                if err.as_ref().is_none_or(|(t, _)| task < *t) {
                                    *err = Some((task, e));
                                }
                                sh.failed.store(true, Ordering::Relaxed);
                            }
                        }
                    });
                }
            }
        }
    });
    // a target that can't be read is reported before a search that failed on what was read
    if let Some(e) = read_err {
        return Err(e);
    }
    let Shared {
        tally, found, err, ..
    } = shared;
    if let Some((_, e)) = err.into_inner().unwrap_or_else(|e| e.into_inner()) {
        return Err(e);
    }
    if seen != nres {
        return Err(Error::Input(format!(
            "the target sequence file changed while it was searched: {nres} residues, then {seen}"
        )));
    }
    let mut tally = tally.into_inner().unwrap_or_else(|e| e.into_inner());
    let mut found = found.into_inner().unwrap_or_else(|e| e.into_inner());
    found.sort_unstable_by_key(|(t, _, _)| *t);
    // the sequences with hits, in order, numbered from 0: the order of the hits' sequences,
    // which the sorts compare, is kept
    let (mut seqs, mut lens): (Vec<Seq>, Vec<usize>) = (Vec::new(), Vec::new());
    let mut last = usize::MAX;
    for (_, mut f, m) in found {
        if f.sh.hits[0].seq != last {
            last = f.sh.hits[0].seq;
            seqs.push(Seq {
                name: m.name.clone(),
                desc: m.desc.clone(),
                dsq: Vec::new(),
            });
            lens.push(m.len.load(Ordering::Relaxed));
        }
        for h in &mut f.sh.hits {
            h.seq = seqs.len() - 1;
        }
        tally.extend(f);
    }
    let res = plan.finish(tally, nres, nseqs, &seqs);
    Ok(Streamed { res, seqs, lens })
}

/// `pli_align_hit()` for the reported hits: the CYK parse of each hit in small memory (within
/// the final stage's bands for `--nohmm`, unbanded for `--max`), its display, and the model
/// coordinates it spans. Infernal aligns every hit; only reported ones are shown, and the
/// alignment depends on nothing but the hit's residues (`hres[i]`, on its strand).
fn align_reported(
    c: &Configured,
    seqs: &[Seq],
    o: &SearchOpts,
    res: &mut CmResult,
    hres: &[Vec<u8>],
) {
    debug_assert_eq!(hres.len(), res.hits.len());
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
            let hs = &hres[i];
            let (sc, tr) = cyk_align(c, hs, bands);
            let sc = if o.null3 { sc - h.bias } else { sc };
            let ad = alidisplay(
                c,
                &md,
                &tr,
                None,
                sc,
                0.0,
                hs,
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

#[cfg(test)]
mod tests {
    use std::fmt::Write;
    use std::io::Read;

    use super::*;
    use crate::cm::CmReader;
    use crate::cm::config::configure;
    use crate::seqfile::{open_input, parse_fasta, read_fasta};

    fn data(f: &str) -> String {
        format!("{}/tests/data/cm/{f}", env!("CARGO_MANIFEST_DIR"))
    }

    fn model(f: &str) -> Cm {
        CmReader::open(data(f)).unwrap().read().unwrap().unwrap()
    }

    fn text(path: &str) -> Vec<u8> {
        let mut t = Vec::new();
        open_input(path, 1).unwrap().read_to_end(&mut t).unwrap();
        t
    }

    fn stream(text: &[u8]) -> FastaStream {
        let r = Box::new(std::io::Cursor::new(text.to_vec()));
        // a small buffer, so that records and lines are cut between reads
        FastaStream::with_buffer(r, "t", Alphabet::Rna, 4099)
    }

    /// What a search found, each hit with its sequence's name and length (a streamed search
    /// numbers only the sequences with hits).
    fn summary(r: &CmResult, seqs: &[Seq], lens: &[usize]) -> String {
        let mut s = String::new();
        for (h, a) in r.hits.iter().zip(&r.ali) {
            let mut h = h.clone();
            let (name, len) = (&seqs[h.seq].name, lens[h.seq]);
            h.seq = 0;
            let _ = writeln!(s, "{name} {len} {h:?} {a:?}");
        }
        let _ = writeln!(
            s,
            "{:?} {} {} {} {} {} {} {} {} {} {:?} {:?} {} {} {} {}",
            r.order,
            r.nreported,
            r.nincluded,
            r.max_w,
            r.t,
            r.z,
            r.nseqs,
            r.nres,
            r.past_cyk,
            r.past_cyk_res,
            r.th,
            r.counts,
            r.nres_searched,
            r.nres_researched,
            r.hmmonly,
            r.pass5_overlap
        );
        s
    }

    /// [`cmsearch_stream`] on `text` in each of `runs` (threads, windows a segment, segments
    /// searched at once), called on a thread of the pool (which runs tasks while it waits),
    /// against [`cmsearch`] on the whole target.
    fn check(cm: &Cm, o: &SearchOpts, text: &[u8], runs: &[(usize, usize, usize)]) -> usize {
        let betas = match o.strategy {
            Strategy::NoHmm => Some((1e-7, 1e-15)),
            _ => None,
        };
        let c = configure(cm, o.mode, betas).unwrap();
        let seqs = parse_fasta(text, Alphabet::Rna).unwrap();
        let lens: Vec<usize> = seqs.iter().map(|s| s.dsq.len()).collect();
        let (_, nres) = stream(text).count(|_| ()).unwrap();
        let pool = |nt| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(nt)
                .build()
                .unwrap()
        };
        let held = pool(4).install(|| cmsearch(cm, &c, &seqs, o).unwrap());
        let want = summary(&held, &seqs, &lens);
        for &(nt, seg_windows, in_flight) in runs {
            let so = StreamOpts {
                seg_windows,
                in_flight,
            };
            let mut at = Vec::new();
            let got = pool(nt).install(|| {
                let cache = SearchCache::default();
                let mut p = |t| at.push(t);
                cmsearch_stream(&cache, cm, &c, stream(text), nres, o, so, &mut p).unwrap()
            });
            assert!(at.windows(2).all(|w| w[0] <= w[1]), "progress went back");
            assert_eq!(at.last().copied(), Some(text.len() as u64));
            assert_eq!(
                summary(&got.res, &got.seqs, &got.lens),
                want,
                "{} {o:?}, {nt} threads, {seg_windows} windows a segment, {in_flight} at once",
                cm.name
            );
        }
        held.nreported
    }

    /// The streamed search finds what the search of the whole target finds, whatever the
    /// segments (from one window), threads and segments searched at once, on the target of
    /// the window-boundary goldens: sequences of up to four windows, hits across and beside
    /// their boundaries and cut by both ends of the sequences, short and empty sequences.
    #[test]
    fn streamed_matches_held() {
        let text = text(&data("windows.fa.gz"));
        let (trna, snr) = (model("tRNA5.c.cm"), model("snR75.c.cm"));
        let o = SearchOpts {
            strategy: Strategy::Default,
            mode: Mode::Local,
            e: 1000.0,
            trunc: true,
            ..SearchOpts::default()
        };
        let all = [
            (1, 1, 1),
            (1, 3, 4),
            (4, 1, 4),
            (4, 2, 1),
            (3, 1, 2),
            (4, 64, 4),
        ];
        let few = [(1, 1, 2), (4, 1, 4), (4, 3, 4)];
        let cases = [
            (&trna, o.clone(), &all[..]),
            (
                &trna,
                SearchOpts {
                    mode: Mode::Glocal,
                    ..o.clone()
                },
                &few[..],
            ),
            // tRNAscan-SE's second pass (-g --mid --notrunc), one strand
            (
                &trna,
                SearchOpts {
                    mode: Mode::Glocal,
                    strategy: Strategy::Mid(0.02),
                    trunc: false,
                    top: false,
                    ..o.clone()
                },
                &few[..],
            ),
            // snR75 has no base pairs: searched with its filter HMM alone
            (&snr, o.clone(), &all[..]),
            // and with --anytrunc, whose statistics take the windows' context off
            (
                &snr,
                SearchOpts {
                    anytrunc: true,
                    bottom: false,
                    ..o.clone()
                },
                &few[..],
            ),
            // --hmmonly, one strand
            (
                &trna,
                SearchOpts {
                    hmmonly: HmmOnlyOpts {
                        always: true,
                        ..HmmOnlyOpts::default()
                    },
                    top: false,
                    ..o.clone()
                },
                &few[..],
            ),
        ];
        let mut nhits = 0;
        for (cm, o, runs) in cases {
            nhits += check(cm, &o, &text, runs);
        }
        assert!(nhits > 30, "{nhits} hits reported");
    }

    /// The same with `--nohmm`, whose hits are aligned after the search from the residues
    /// the windows keep: on a target of two windows, hits on both strands at and across the
    /// boundary (the first 100,150 residues of the long sequence of windows.fa.gz).
    #[test]
    fn streamed_matches_held_nohmm() {
        let seqs = read_fasta(&data("windows.fa.gz"), Alphabet::Rna).unwrap();
        let mut text = b">cut part of win4\n".to_vec();
        for chunk in seqs[0].dsq[..100_150].chunks(70) {
            text.extend(chunk.iter().map(|&x| Alphabet::Rna.symbols()[x as usize]));
            text.push(b'\n');
        }
        let o = SearchOpts {
            e: 1000.0,
            ..SearchOpts::default()
        };
        let n = check(&model("tRNA5.c.cm"), &o, &text, &[(4, 1, 1), (3, 2, 4)]);
        assert!(n >= 3, "{n} hits reported");
    }

    /// A target that reads differently the second time is an error, as is one that can't be
    /// read; a reading error is reported as the whole target's reading reports it.
    #[test]
    fn streamed_target_errors() {
        let cm = model("snR75.c.cm");
        let o = SearchOpts {
            strategy: Strategy::Default,
            mode: Mode::Local,
            ..SearchOpts::default()
        };
        let c = configure(&cm, o.mode, None).unwrap();
        let text = text(&data("windows.fa.gz"));
        let (_, nres) = stream(&text).count(|_| ()).unwrap();
        let so = StreamOpts::for_threads(2);
        let cache = SearchCache::default();
        let run = |t: &[u8], n| {
            cmsearch_stream(&cache, &cm, &c, stream(t), n, &o, so, &mut |_| ()).map(|_| ())
        };
        assert!(run(&text, nres).is_ok());
        let e = run(&text, nres + 1).unwrap_err().to_string();
        assert!(e.contains("changed while it was searched"), "{e}");
        let mut bad = text.clone();
        bad.extend_from_slice(b">bad\nACGU\nAC!GU\n");
        let want = parse_fasta(&bad, Alphabet::Rna).unwrap_err();
        let got = run(&bad, nres + 4).unwrap_err().to_string();
        assert_eq!(got, format!("t: {want}"));
    }
}
