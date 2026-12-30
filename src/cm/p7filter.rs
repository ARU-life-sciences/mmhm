//! The HMM filter stages of cmsearch's default pipeline (Infernal 1.1.5, `cm_pipeline.c`): the
//! filter HMM stored with each CM screens a window of target sequence before any CM stage runs.
//!
//! The API part of the module is the pipelines' settings and counters: [`Pipeline`] (from
//! [`Strategy::pipeline`](crate::cm::search::Strategy::pipeline)), the single-filter options
//! ([`Overrides`]), the thresholds a search used ([`Thresholds`], in
//! [`CmResult::th`](crate::cm::search::CmResult::th)) and the windows and residues that passed
//! each stage ([`Counts`], in [`CmResult::counts`](crate::cm::search::CmResult::counts)). The
//! filter itself (`P7Filter`) is the search engine's and hidden from the documentation.
//!
//! `P7Filter::envelopes` is `pli_p7_filter()` followed by `pli_p7_env_def()` for the standard
//! pass (no truncated hits): SSV over the window (HMMER's long-target scan, windows extended,
//! merged and split into pieces of at most 2W), then on each piece the Viterbi filter, local
//! Forward and their bias filters; the surviving pieces merged; then on each merged window the
//! glocal Forward filter (and its bias filter), glocal Backward, and envelope definition by
//! posterior decoding, each envelope scored and kept if its P-value passes F5. The thresholds
//! F1..F5 come from the search space size and the options ([`Thresholds::new`]), as in
//! `cm_pipeline_Create()`.
//!
//! `P7Filter::envelopes_pass` does the same for any pass of `cm_Pipeline()`: the passes that
//! look for hits truncated at the ends of the target define envelopes with the truncated
//! profiles (`TruncProfiles`), only in windows that reach the end(s) of the target the pass
//! forces into its hits, and score them with the local Forward statistics; the pass that
//! allows truncated hits anywhere (`--anytrunc`) defines them in local mode
//! (`super::anytrunc`). `P7Filter::hmmonly_windows` runs the local stages with the
//! HMM-only pipeline's settings, for models searched with the filter HMM alone
//! (`super::hmmonly`).
//!
//! Not covered: `--null2`, `--localenv` and `--seed 0`.
//!
//! The counters ([`Counts`]) are `CM_PLI_ACCT`'s `n_past_*` and `pos_past_*`, from which
//! cmsearch's "Internal CM pipeline statistics summary" is printed.

use std::io::Cursor;

use super::Cm;
use super::gdp::{GMatrix, g_backward, g_forward};
use super::p7envdef::GlocalDef;
use super::trunc::{
    TruncProfiles, enforces_final_res, enforces_first_res, pass, reconfig_length_3p_trunc,
    reconfig_length_5p_trunc,
};
use crate::alphabet::Alphabet;
use crate::bg::Bg;
use crate::domaindef::DomainDef;
use crate::dp::Filters;
use crate::dp::fwdback::{DpRange, FMatrix, FwdJob, Xf, forward_batch};
use crate::dp::longtarget::{self as lt, ScoreData, SsvParams, Window};
use crate::dp::ssvlt::{A64, SsvRows, ssv_scan};
use crate::error::{Error, Result};
use crate::evd::{exp_surv, gumbel_invsurv, gumbel_surv};
use crate::float::{ftz, log, to_f32};
use crate::hmm::Hmm;
use crate::hmmfile::HmmReader;
use crate::oprofile::OProfile;
use crate::profile::{Mode, Profile};

const LOG2: f64 = std::f64::consts::LN_2;

/// Which acceleration pipeline (`--max`, `--nohmm`, `--mid`, `--rfam`, or none of them).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Pipeline {
    /// The default: thresholds set by the search space size.
    Default,
    /// `--mid`: no SSV or Viterbi; the Forward stages at P <= `--Fmid` (default 0.02).
    Mid(f64),
    /// `--rfam`: the thresholds of a search space of 20 Gb or more.
    Rfam,
    /// `--nohmm`: no HMM stages; the CYK filter stays.
    NoHmm,
    /// `--max`: no filters at all.
    Max,
}

/// cmsearch's options that change single filters, each `None` or `false` when not given:
/// `--F1` ... `--F6` (capped at 1), `--noF1`, `--noF2`, `--noF3`, `--noF4`, `--noF6`, `--doF1b`,
/// `--noF2b`, `--noF3b`, `--noF4b`, `--doF5b`; and the HMM-only pipeline's `--hmmF1`,
/// `--hmmF2`, `--hmmF3`, `--hmmmax`, `--hmmnobias` and `--hmmnonull2`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Overrides {
    /// `--F1`: the SSV filter's P-value threshold (and turns the filter on).
    pub f1: Option<f64>,
    /// `--F1b`: the SSV bias filter's threshold (and turns it on).
    pub f1b: Option<f64>,
    /// `--F2`: the Viterbi filter's threshold (and turns it on).
    pub f2: Option<f64>,
    /// `--F2b`: the Viterbi bias filter's threshold.
    pub f2b: Option<f64>,
    /// `--F3`: the local Forward filter's threshold.
    pub f3: Option<f64>,
    /// `--F3b`: the local Forward bias filter's threshold.
    pub f3b: Option<f64>,
    /// `--F4`: the glocal Forward filter's threshold.
    pub f4: Option<f64>,
    /// `--F4b`: the glocal Forward bias filter's threshold.
    pub f4b: Option<f64>,
    /// `--F5`: the envelope definition filter's threshold.
    pub f5: Option<f64>,
    /// `--F5b`: the envelope definition bias filter's threshold.
    pub f5b: Option<f64>,
    /// `--F6`: the CYK filter's threshold.
    pub f6: Option<f64>,
    /// `--noF1`: no SSV filter.
    pub no_f1: bool,
    /// `--noF2`: no Viterbi filter.
    pub no_f2: bool,
    /// `--noF3`: no local Forward filter.
    pub no_f3: bool,
    /// `--noF4`: the glocal Forward filter reported as off (F4 still applies, as in Infernal).
    pub no_f4: bool,
    /// `--noF6`: no CYK filter.
    pub no_f6: bool,
    /// `--doF1b`: the SSV bias filter on (off by default).
    pub do_f1b: bool,
    /// `--noF2b`: no Viterbi bias filter.
    pub no_f2b: bool,
    /// `--noF3b`: no local Forward bias filter.
    pub no_f3b: bool,
    /// `--noF4b`: no glocal Forward bias filter.
    pub no_f4b: bool,
    /// `--doF5b`: the envelope definition bias filter on (off by default).
    pub do_f5b: bool,
    /// `--hmmF1`: the HMM-only pipeline's SSV threshold (default 0.02).
    pub hmm_f1: Option<f64>,
    /// `--hmmF2`: the HMM-only pipeline's Viterbi threshold (default 1e-3).
    pub hmm_f2: Option<f64>,
    /// `--hmmF3`: the HMM-only pipeline's Forward threshold (default 1e-5).
    pub hmm_f3: Option<f64>,
    /// `--hmmmax`: the HMM-only pipeline with SSV at 0.3, no bias filter, and Viterbi and
    /// Forward at 1.
    pub hmm_max: bool,
    /// `--hmmnobias`: no MSV bias filter in the HMM-only pipeline.
    pub hmm_nobias: bool,
    /// `--hmmnonull2`: no null2 correction of the HMM-only pipeline's scores.
    pub hmm_nonull2: bool,
}

/// The HMM-only pipeline's switches and thresholds (`pli->do_max_hmmonly`,
/// `do_bias_hmmonly`, `do_null2_hmmonly`, `F1_hmmonly` ... `F3_hmmonly`): SSV at `f1`, the
/// MSV bias filter at `f1` too, Viterbi at `f2` and Forward at `f3` (neither with `--hmmmax`),
/// and the null2 correction of the hits' scores.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HmmOnly {
    /// `--hmmmax` was given (`pli->do_max_hmmonly`).
    pub do_max: bool,
    /// The MSV bias filter is on (`pli->do_bias_hmmonly`).
    pub do_bias: bool,
    /// Hit scores get HMMER's null2 correction (`pli->do_null2_hmmonly`).
    pub do_null2: bool,
    /// SSV and MSV bias filter P-value threshold (`pli->F1_hmmonly`).
    pub f1: f64,
    /// Viterbi filter P-value threshold (`pli->F2_hmmonly`).
    pub f2: f64,
    /// Forward filter P-value threshold (`pli->F3_hmmonly`).
    pub f3: f64,
}

/// Filter switches and P-value thresholds (`pli->do_*`, `pli->F*`).
///
/// Infernal reads `do_gfwd` only for its statistics: F4 applies whether it is on or not
/// (`--noF4` changes nothing else), and so it does here. The HMM stages run only when
/// `do_edef` is on; with `--max` and `--nohmm` the CM stages see whole windows.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Thresholds {
    /// The SSV filter (F1) is on.
    pub do_msv: bool,
    /// The SSV bias filter (F1b) is on.
    pub do_msvbias: bool,
    /// The local Viterbi filter (F2) is on.
    pub do_vit: bool,
    /// The local Viterbi bias filter (F2b) is on.
    pub do_vitbias: bool,
    /// The local Forward filter (F3) is on.
    pub do_fwd: bool,
    /// The local Forward bias filter (F3b) is on.
    pub do_fwdbias: bool,
    /// The glocal Forward filter (F4) is reported as on (see above).
    pub do_gfwd: bool,
    /// The glocal Forward bias filter (F4b) is on.
    pub do_gfwdbias: bool,
    /// Envelope definition (F5) is on; off means no HMM stages at all.
    pub do_edef: bool,
    /// The envelope definition bias filter (F5b) is on.
    pub do_edefbias: bool,
    /// The CYK filter, and its threshold `f6`: CM stages, set here as `cm_pipeline_Create()`
    /// sets them.
    pub do_fcyk: bool,
    /// SSV P-value threshold.
    pub f1: f64,
    /// SSV bias filter P-value threshold.
    pub f1b: f64,
    /// Viterbi P-value threshold.
    pub f2: f64,
    /// Viterbi bias filter P-value threshold.
    pub f2b: f64,
    /// Local Forward P-value threshold.
    pub f3: f64,
    /// Local Forward bias filter P-value threshold.
    pub f3b: f64,
    /// Glocal Forward P-value threshold.
    pub f4: f64,
    /// Glocal Forward bias filter P-value threshold.
    pub f4b: f64,
    /// Envelope definition P-value threshold.
    pub f5: f64,
    /// Envelope definition bias filter P-value threshold.
    pub f5b: f64,
    /// CYK filter P-value threshold.
    pub f6: f64,
    /// The HMM-only pipeline's, which models without base pairs use (`cm_pipeline_Create()`).
    pub hmmonly: HmmOnly,
}

impl Thresholds {
    /// `cm_pipeline_Create()`'s settings for `pipeline`, with `z` the search space in residues
    /// (`pli->Z`: both strands of the target unless `--toponly` or `--bottomonly`, or `-Z`
    /// times 1e6), `fz` the `--FZ` size in Mb if given, and the single-filter options `ov`.
    ///
    /// The default pipeline's F1 to F5 step with the search space in Mb (`--FZ`, else
    /// `z` / 1e6): below 2 Mb F1 0.35, no Viterbi filter, F3 to F5 0.02; 20,000 Mb and more
    /// F1 0.06, F2 0.02, F3 to F5 2e-4, as `--rfam`. F6 is 1e-4 in every pipeline but `--max`.
    /// Thresholds given in `ov` are capped at 1.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::cm::p7filter::{Overrides, Pipeline, Thresholds};
    ///
    /// // both strands of 7,756 residues
    /// let th = Thresholds::new(Pipeline::Default, 2 * 7756, None, &Overrides::default());
    /// assert_eq!((th.f1, th.f3, th.f6), (0.35, 0.02, 1e-4));
    /// assert!(th.do_msv && !th.do_vit && th.do_edef);
    ///
    /// let ov = Overrides { f3: Some(1e-3), ..Overrides::default() };
    /// let th = Thresholds::new(Pipeline::Rfam, 0, None, &ov);
    /// assert_eq!((th.f1, th.f2, th.f3, th.f4), (0.06, 0.02, 1e-3, 2e-4));
    /// ```
    pub fn new(pipeline: Pipeline, z: i64, fz: Option<f64>, ov: &Overrides) -> Thresholds {
        let mut t = Thresholds {
            do_msv: true,
            do_msvbias: false,
            do_vit: true,
            do_vitbias: true,
            do_fwd: true,
            do_fwdbias: true,
            do_gfwd: true,
            do_gfwdbias: true,
            do_edef: true,
            do_edefbias: false,
            do_fcyk: true,
            f1: 0.0,
            f1b: 0.0,
            f2: 0.0,
            f2b: 0.0,
            f3: 0.0,
            f3b: 0.0,
            f4: 0.0,
            f4b: 0.0,
            f5: 0.0,
            f5b: 0.0,
            f6: 0.0,
            hmmonly: HmmOnly {
                do_max: false,
                do_bias: true,
                do_null2: true,
                f1: 0.02,
                f2: 1e-3,
                f3: 1e-5,
            },
        };
        let all = |t: &mut Thresholds, f: f64| {
            (t.f1, t.f2, t.f3, t.f4, t.f5) = (f, f, f, f, f);
            (t.f1b, t.f2b, t.f3b, t.f4b, t.f5b) = (f, f, f, f, f);
        };
        let hmm_off = |t: &mut Thresholds| {
            (t.do_msv, t.do_vit, t.do_fwd, t.do_gfwd, t.do_edef) =
                (false, false, false, false, false);
            (
                t.do_msvbias,
                t.do_vitbias,
                t.do_fwdbias,
                t.do_gfwdbias,
                t.do_edefbias,
            ) = (false, false, false, false, false);
        };
        match pipeline {
            Pipeline::Max => {
                hmm_off(&mut t);
                t.do_fcyk = false;
                all(&mut t, 1.0);
                t.f6 = 1.0;
            }
            Pipeline::NoHmm => {
                hmm_off(&mut t);
                all(&mut t, 1.0);
                t.f6 = 0.0001;
            }
            Pipeline::Mid(fmid) => {
                (t.do_msv, t.do_vit, t.do_msvbias, t.do_vitbias) = (false, false, false, false);
                (t.f1, t.f2, t.f1b, t.f2b) = (1.0, 1.0, 1.0, 1.0);
                (t.f3, t.f3b, t.f4, t.f4b, t.f5, t.f5b) = (fmid, fmid, fmid, fmid, fmid, fmid);
                t.f6 = 0.0001;
            }
            Pipeline::Rfam => {
                t.f1 = 0.06;
                (t.f2, t.f2b) = (0.02, 0.02);
                (t.f3, t.f3b, t.f4, t.f4b, t.f5, t.f5b) =
                    (0.0002, 0.0002, 0.0002, 0.0002, 0.0002, 0.0002);
                t.f6 = 0.0001;
            }
            Pipeline::Default => {
                let z_mb = fz.unwrap_or(z as f64 / 1_000_000.0);
                const SMALLX1: f64 = 5e-9;
                (t.do_msvbias, t.do_edefbias) = (false, false);
                (t.f1b, t.f5b) = (1.0, 1.0);
                let (f1, f2, f345, vit) = if z_mb >= 20000.0 - SMALLX1 {
                    (0.06, 0.02, 0.0002, true)
                } else if z_mb >= 2000.0 - SMALLX1 {
                    (0.15, 0.15, 0.0002, true)
                } else if z_mb >= 200.0 - SMALLX1 {
                    (0.15, 0.15, 0.0008, true)
                } else if z_mb >= 20.0 - SMALLX1 {
                    t.f1b = 0.35;
                    (0.35, 0.15, 0.003, true)
                } else if z_mb >= 2.0 - SMALLX1 {
                    (0.35, 1.0, 0.005, false)
                } else {
                    (0.35, 1.0, 0.02, false)
                };
                t.f1 = f1;
                (t.f2, t.f2b) = (f2, f2);
                (t.f3, t.f3b, t.f4, t.f4b, t.f5, t.f5b) = (f345, f345, f345, f345, f345, f345);
                t.f6 = 0.0001;
                if !vit {
                    (t.do_vit, t.do_vitbias) = (false, false);
                }
            }
        }
        let (max, nohmm, mid) = (
            pipeline == Pipeline::Max,
            pipeline == Pipeline::NoHmm,
            matches!(pipeline, Pipeline::Mid(_)),
        );
        // ESL_MIN(1.0, x)
        let set = |on: &mut bool, f: &mut f64, v: Option<f64>| {
            if let Some(v) = v {
                *on = true;
                *f = if 1.0 < v { 1.0 } else { v };
            }
        };
        if !max && !nohmm && !mid {
            set(&mut t.do_msv, &mut t.f1, ov.f1);
            set(&mut t.do_msvbias, &mut t.f1b, ov.f1b);
            set(&mut t.do_vit, &mut t.f2, ov.f2);
            set(&mut t.do_vitbias, &mut t.f2b, ov.f2b);
        }
        if !max && !nohmm {
            set(&mut t.do_fwd, &mut t.f3, ov.f3);
            set(&mut t.do_fwdbias, &mut t.f3b, ov.f3b);
            set(&mut t.do_gfwd, &mut t.f4, ov.f4);
            set(&mut t.do_gfwdbias, &mut t.f4b, ov.f4b);
            set(&mut t.do_edef, &mut t.f5, ov.f5);
            set(&mut t.do_edefbias, &mut t.f5b, ov.f5b);
        }
        if !max {
            set(&mut t.do_fcyk, &mut t.f6, ov.f6);
        }
        t.do_msv &= !ov.no_f1;
        t.do_vit &= !ov.no_f2;
        t.do_fwd &= !ov.no_f3;
        t.do_gfwd &= !ov.no_f4;
        t.do_fcyk &= !ov.no_f6;
        if !max && !nohmm && !mid && ov.do_f1b {
            t.do_msvbias = true;
        }
        t.do_vitbias &= !ov.no_f2b;
        t.do_fwdbias &= !ov.no_f3b;
        t.do_gfwdbias &= !ov.no_f4b;
        t.do_edefbias |= ov.do_f5b;
        // ESL_MIN(1.0, x) of --hmmF1, --hmmF2, --hmmF3; --hmmmax turns the bias filter off and
        // sets F1 0.3, F2 and F3 1
        let h = &mut t.hmmonly;
        let min1 = |v: f64| if 1.0 < v { 1.0 } else { v };
        h.f1 = min1(ov.hmm_f1.unwrap_or(0.02));
        h.f2 = min1(ov.hmm_f2.unwrap_or(1e-3));
        h.f3 = min1(ov.hmm_f3.unwrap_or(1e-5));
        if ov.hmm_max {
            (h.do_max, h.do_bias) = (true, false);
            (h.f1, h.f2, h.f3) = (0.3, 1.0, 1.0);
        }
        h.do_null2 &= !ov.hmm_nonull2;
        h.do_bias &= !ov.hmm_nobias;
        t
    }
}

/// Windows and envelopes passing each stage, and the residues in them (`CM_PLI_ACCT`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    /// Windows that passed SSV.
    pub n_past_msv: u64,
    /// Windows that passed the SSV bias filter.
    pub n_past_msvbias: u64,
    /// Windows that passed Viterbi.
    pub n_past_vit: u64,
    /// Windows that passed the Viterbi bias filter.
    pub n_past_vitbias: u64,
    /// Windows that passed local Forward.
    pub n_past_fwd: u64,
    /// Windows that passed the local Forward bias filter.
    pub n_past_fwdbias: u64,
    /// Windows that passed glocal Forward.
    pub n_past_gfwd: u64,
    /// Windows that passed the glocal Forward bias filter.
    pub n_past_gfwdbias: u64,
    /// Envelopes that passed envelope definition.
    pub n_past_edef: u64,
    /// Envelopes that passed the envelope definition bias filter.
    pub n_past_edefbias: u64,
    /// Residues in the windows that passed SSV.
    pub pos_past_msv: i64,
    /// Residues in the windows that passed the SSV bias filter.
    pub pos_past_msvbias: i64,
    /// Residues in the windows that passed Viterbi.
    pub pos_past_vit: i64,
    /// Residues in the windows that passed the Viterbi bias filter.
    pub pos_past_vitbias: i64,
    /// Residues in the windows that passed local Forward.
    pub pos_past_fwd: i64,
    /// Residues in the windows that passed the local Forward bias filter.
    pub pos_past_fwdbias: i64,
    /// Residues in the windows that passed glocal Forward.
    pub pos_past_gfwd: i64,
    /// Residues in the windows that passed the glocal Forward bias filter.
    pub pos_past_gfwdbias: i64,
    /// Residues in the envelopes that passed envelope definition.
    pub pos_past_edef: i64,
    /// Residues in the envelopes that passed the envelope definition bias filter.
    pub pos_past_edefbias: i64,
}

impl Counts {
    /// Adds `o`'s counts to these, field by field (summing windows or passes).
    pub fn add(&mut self, o: &Counts) {
        self.n_past_msv += o.n_past_msv;
        self.n_past_msvbias += o.n_past_msvbias;
        self.n_past_vit += o.n_past_vit;
        self.n_past_vitbias += o.n_past_vitbias;
        self.n_past_fwd += o.n_past_fwd;
        self.n_past_fwdbias += o.n_past_fwdbias;
        self.n_past_gfwd += o.n_past_gfwd;
        self.n_past_gfwdbias += o.n_past_gfwdbias;
        self.n_past_edef += o.n_past_edef;
        self.n_past_edefbias += o.n_past_edefbias;
        self.pos_past_msv += o.pos_past_msv;
        self.pos_past_msvbias += o.pos_past_msvbias;
        self.pos_past_vit += o.pos_past_vit;
        self.pos_past_vitbias += o.pos_past_vitbias;
        self.pos_past_fwd += o.pos_past_fwd;
        self.pos_past_fwdbias += o.pos_past_fwdbias;
        self.pos_past_gfwd += o.pos_past_gfwd;
        self.pos_past_gfwdbias += o.pos_past_gfwdbias;
        self.pos_past_edef += o.pos_past_edef;
        self.pos_past_edefbias += o.pos_past_edefbias;
    }

    /// The counts in `CM_PLI_ACCT` order: the ten `n_past_*`, then the ten `pos_past_*`.
    pub fn as_array(&self) -> [i64; 20] {
        [
            self.n_past_msv as i64,
            self.n_past_msvbias as i64,
            self.n_past_vit as i64,
            self.n_past_vitbias as i64,
            self.n_past_fwd as i64,
            self.n_past_fwdbias as i64,
            self.n_past_gfwd as i64,
            self.n_past_gfwdbias as i64,
            self.n_past_edef as i64,
            self.n_past_edefbias as i64,
            self.pos_past_msv,
            self.pos_past_msvbias,
            self.pos_past_vit,
            self.pos_past_vitbias,
            self.pos_past_fwd,
            self.pos_past_fwdbias,
            self.pos_past_gfwd,
            self.pos_past_gfwdbias,
            self.pos_past_edef,
            self.pos_past_edefbias,
        ]
    }
}

/// An envelope for the CM stages: residues `start..=end` of the window (1-based), and its
/// score in bits (`eb`, what its P-value was computed from).
// public for the search engine, not API
#[doc(hidden)]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Envelope {
    pub start: i64,
    pub end: i64,
    pub score: f32,
}

/// The filter HMM's E-value parameters (`cm->fp7_evparam`, `CM_p7_*`).
// public for the search engine and dev/cmp7dump_fmt.rs, not API
#[doc(hidden)]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EvParam {
    pub lmmu: f32,
    pub lmlambda: f32,
    pub lvmu: f32,
    pub lvlambda: f32,
    pub lftau: f32,
    pub lflambda: f32,
    pub gfmu: f32,
    pub gflambda: f32,
}

/// What each stage saw, for comparison with Infernal's internals (see `dev/ref`).
// public for dev/cmp7dump_fmt.rs (tests/cm_p7_ref.rs, examples/cmp7dump.rs), not API
#[doc(hidden)]
#[derive(Clone, Debug, Default)]
pub struct Detail {
    /// Every SSV window (after the split into pieces of at most 2W), with the stages it
    /// passed (F1, F1b, F2, F2b, F3, F3b) and its scores in nats; None where not computed.
    pub wins: Vec<WinDetail>,
    /// Counts after the local stages, as `pli_p7_filter()` leaves them.
    pub after_local: Counts,
    /// The windows that passed, merged: start, end, best bit score.
    pub merged: Vec<(i64, i64, f32)>,
    /// The glocal stages of each merged window that was searched.
    pub glocal: Vec<GlocalDetail>,
}

// public for dev/cmp7dump_fmt.rs (tests/cm_p7_ref.rs, examples/cmp7dump.rs), not API
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct WinDetail {
    pub ws: i64,
    pub we: i64,
    pub surv: [bool; 6],
    pub nullsc: f32,
    pub vfsc: Option<f32>,
    pub fwdsc: Option<f32>,
    pub filtersc: Option<f32>,
}

// public for dev/cmp7dump_fmt.rs (tests/cm_p7_ref.rs, examples/cmp7dump.rs), not API
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct GlocalDetail {
    pub i: usize,
    pub ws: i64,
    pub we: i64,
    pub nullsc: f32,
    pub fwdsc: f32,
    pub p: f64,
    /// The bias filter's score and P-value, when it ran.
    pub bias: Option<(f32, f64)>,
    /// Backward score and the envelope definition's cumulative counters (regions,
    /// clustered, overlaps, envelopes) and envelopes found, when it ran.
    pub edef: Option<(f32, [usize; 5])>,
    /// Each envelope the envelope definition found.
    pub doms: Vec<DomDetail>,
}

// public for dev/cmp7dump_fmt.rs (tests/cm_p7_ref.rs, examples/cmp7dump.rs), not API
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct DomDetail {
    /// Residues of the window, and the unihit glocal Forward score in nats.
    pub ienv: usize,
    pub jenv: usize,
    pub envsc: f32,
    /// The score its P-value is computed from, in bits, and the P-value.
    pub score: f32,
    pub p: f64,
    /// The envelope handed on, if it passed.
    pub kept: Option<Envelope>,
}

/// Windows whose local stages run together: the Forward filters of a chunk's windows go to
/// [`forward_batch`] at once (several side by side, the same scores as one at a time).
const FWD_CHUNK: usize = 32;

/// One model's filter HMM, configured as `setup_hmm_filter()` and `cm_pli_NewModel()` do.
// public for the search engine and dev/cmp7dump_fmt.rs (tests/cm_p7_ref.rs,
// examples/cmp7dump.rs), not API
#[doc(hidden)]
pub struct P7Filter {
    pub th: Thresholds,
    pub ev: EvParam,
    pub hmm: Hmm,
    /// `pli->maxW` and `pli->cmW`.
    pub max_w: usize,
    pub cm_w: usize,
    om: OProfile,
    gm: Profile,
    /// `Rgm`, `Lgm` and `Tgm`.
    tr: TruncProfiles,
    bg: Bg,
    sd: ScoreData,
    ssv_rows: Option<SsvRows>,
    ssv_thresh: u8,
    /// The SSV threshold of the HMM-only pass, from its own F1.
    ssv_thresh_hmmonly: u8,
    /// cmsearch's `--seed` for the envelope definition's sampling (default 181).
    pub seed: u32,
}

/// Reusable work space for `P7Filter::envelopes` (one per thread).
// public for the search engine and dev/cmp7dump_fmt.rs, not API
#[doc(hidden)]
pub struct FilterWork {
    pub(super) om: OProfile,
    gm: Profile,
    tr: TruncProfiles,
    pub(super) bg: Bg,
    filters: Filters,
    /// The Forward filter's matrices, one per window of a chunk ([`FWD_CHUNK`]).
    fwds: Vec<FMatrix>,
    gxf: GMatrix,
    gxb: GMatrix,
    ssv_dp: Vec<A64>,
    pub ddef: GlocalDef,
    /// The local envelope definition's (passes 5 and 6), made when first needed.
    pub(super) local: Option<Box<LocalDef>>,
}

/// Work space of HMMER's local domain definition, which the passes that allow truncated
/// hits anywhere and the HMM-only pass use: `pli->ddef` and the Forward and Backward
/// parser matrices `pli->oxf`, `pli->oxb`.
pub(super) struct LocalDef {
    pub ddef: DomainDef,
    pub fwd: FMatrix,
    pub bck: FMatrix,
}

/// The local stages' switches and thresholds in one pass (`pli_p7_filter()`'s `cur_do_*`
/// and `cur_F*`): the CM pipeline's, or in the HMM-only pass the HMM-only pipeline's, whose
/// SSV is always on, whose bias filter is MSV's at F1, and whose Viterbi and Forward have no
/// bias filters.
#[derive(Clone, Copy)]
struct Stages {
    msv: bool,
    msvbias: bool,
    vit: bool,
    vitbias: bool,
    fwd: bool,
    fwdbias: bool,
    f1b: f64,
    f2: f64,
    f2b: f64,
    f3: f64,
    f3b: f64,
}

impl P7Filter {
    /// Sets up `cm`'s filter HMM for windows of a model whose window length is `cm_w`
    /// (`cm->W` after configuration), with thresholds `th`.
    pub fn new(cm: &Cm, cm_w: usize, th: Thresholds) -> Result<P7Filter> {
        let bad = |what: &str| Error::Input(format!("model {}: filter HMM {what}", cm.name));
        if cm.fp7_text.is_empty() {
            return Err(bad("missing"));
        }
        let mut rd = HmmReader::new(Cursor::new(cm.fp7_text.as_bytes()));
        let hmm = rd.read()?.ok_or_else(|| bad("missing"))?;
        let Some(e) = hmm.evparams else {
            return Err(bad("has no STATS LOCAL lines"));
        };
        if hmm.alphabet != Alphabet::Rna {
            return Err(bad("is not an RNA model"));
        }
        let ev = EvParam {
            lmmu: e.msv_mu,
            lmlambda: e.msv_lambda,
            lvmu: e.vit_mu,
            lvlambda: e.vit_lambda,
            lftau: e.fwd_tau,
            lflambda: e.fwd_lambda,
            gfmu: cm.fp7_gfmu,
            gflambda: cm.fp7_gflambda,
        };
        let mut bg = Bg::new(hmm.alphabet);
        let lgm = Profile::config(&hmm, &bg, 100, Mode::Local);
        let mut om = OProfile::convert(&lgm);
        let gm = Profile::config(&hmm, &bg, 100, Mode::Glocal);
        let tr = TruncProfiles::new(&lgm, &gm);
        if th.do_msvbias || th.do_vitbias || th.do_fwdbias || th.do_gfwdbias || th.do_edefbias {
            let compo = hmm
                .compo
                .clone()
                .unwrap_or_else(|| vec![-1.0; hmm.alphabet.k()]);
            bg.set_filter(hmm.m, &compo);
        }
        let sd = ScoreData::new(&om);
        let ssv_rows = crate::dp::ssvlt::best_lanes().map(|w| SsvRows::new(&sd, w));
        // pli->maxW = ESL_MAX(wmult * W, cmult * clen), float multipliers, truncated to int
        let max_w = (1.0f32 * cm_w as f32).max(1.25f32 * cm.clen as f32) as usize;
        // the threshold p7_SSVFilter_longtarget() computes with om->max_length = maxW
        let mut bg2 = bg.clone();
        om.reconfig_msv_length(max_w);
        bg2.set_length(max_w);
        let nullsc = bg2.null_one(max_w);
        let invp = to_f32(gumbel_invsurv(th.f1, e.msv_mu as f64, e.msv_lambda as f64));
        let ssv_thresh = lt::ssv_threshold(&om, nullsc, invp);
        let f1 = th.hmmonly.f1;
        let invp = to_f32(gumbel_invsurv(f1, e.msv_mu as f64, e.msv_lambda as f64));
        let ssv_thresh_hmmonly = lt::ssv_threshold(&om, nullsc, invp);
        Ok(P7Filter {
            th,
            ev,
            hmm,
            max_w,
            cm_w,
            om,
            gm,
            tr,
            bg,
            sd,
            ssv_rows,
            ssv_thresh,
            ssv_thresh_hmmonly,
            seed: 181,
        })
    }

    /// Work space for one thread.
    pub fn work(&self) -> FilterWork {
        FilterWork {
            om: self.om.clone(),
            gm: self.gm.clone(),
            tr: self.tr.clone(),
            bg: self.bg.clone(),
            filters: Filters::new(&self.om),
            fwds: Vec::new(),
            gxf: GMatrix::new(),
            gxb: GMatrix::new(),
            ssv_dp: Vec::new(),
            ddef: GlocalDef::new(self.seed),
            local: None,
        }
    }

    /// The local stages' settings in pass `p` ([`Stages`]).
    fn stages(&self, p: usize) -> Stages {
        let t = &self.th;
        if p == pass::HMM_ONLY_ANY {
            let h = &t.hmmonly;
            return Stages {
                msv: true,
                msvbias: h.do_bias,
                vit: !h.do_max,
                vitbias: false,
                fwd: !h.do_max,
                fwdbias: false,
                f1b: h.f1,
                f2: h.f2,
                f2b: 1.0,
                f3: h.f3,
                f3b: 1.0,
            };
        }
        Stages {
            msv: t.do_msv,
            msvbias: t.do_msv && t.do_msvbias,
            vit: t.do_vit,
            vitbias: t.do_vitbias,
            fwd: t.do_fwd,
            fwdbias: t.do_fwdbias,
            f1b: t.f1b,
            f2: t.f2,
            f2b: t.f2b,
            f3: t.f3,
            f3b: t.f3b,
        }
    }

    /// The SSV windows of `dsq` (`p7_SSVFilter_longtarget` and
    /// `p7_pli_ExtendAndMergeWindows`) at SSV threshold `thresh`, split into pieces of at most
    /// 2W overlapping by W: 1-based (start, end).
    fn ssv_windows(&self, ws: &mut FilterWork, dsq: &[u8], thresh: u8) -> Vec<(i64, i64)> {
        let ml = self.max_w;
        let om = &mut ws.om;
        om.reconfig_msv_length(ml);
        let mut wins: Vec<Window> = Vec::new();
        match &self.ssv_rows {
            Some(rows) => {
                let p = SsvParams::new(om);
                ssv_scan(&p, &self.sd, rows, dsq, thresh, &mut ws.ssv_dp, &mut wins);
            }
            None => lt::ssv_longtarget_scalar(om, &self.sd, dsq, thresh, &mut wins),
        }
        if !wins.is_empty() {
            lt::extend_and_merge(&mut wins, &self.sd, ml, 0.0);
        }
        let w2 = 2 * self.cm_w as i64;
        let w1 = self.cm_w as i64;
        let mut out = Vec::with_capacity(wins.len());
        for w in &wins {
            let (s, e) = (w.n, w.n + w.length - 1);
            if e - s + 1 > w2 {
                let (mut ns, mut ne) = (s, (s + w2 - 1).min(e));
                out.push((ns, ne));
                while ne < e {
                    ns = (ns + w1).min(e);
                    ne = (ne + w1).min(e);
                    out.push((ns, ne));
                }
            } else {
                out.push((s, e));
            }
        }
        out
    }

    /// The standard pass of the HMM stages on one window of target sequence (`dsq`, digital,
    /// unpadded; one strand: the caller reverse complements): the envelopes for the CM
    /// stages, in Infernal's order. Counts are added to `counts`; `detail`, if given, records
    /// what each stage saw. An error if the thresholds turn the HMM stages off (`do_edef`:
    /// `--max`, `--nohmm`), when cmsearch doesn't run them.
    pub fn envelopes(
        &self,
        ws: &mut FilterWork,
        dsq: &[u8],
        counts: &mut Counts,
        detail: Option<&mut Detail>,
    ) -> Result<Vec<Envelope>> {
        // cm_pipeline_Reuse() after each call of cm_Pipeline(): the envelope definition's
        // counters start again
        self.reuse(ws);
        Ok(self
            .envelopes_pass(ws, dsq, pass::STD_ANY, counts, detail)?
            .1)
    }

    /// Clears what the envelope definition keeps between windows and passes
    /// (`cm_pipeline_Reuse()`, after each window and strand).
    pub fn reuse(&self, ws: &mut FilterWork) {
        ws.ddef.reuse();
    }

    /// Pass `p` of the HMM stages (`pli_p7_filter()` and `pli_p7_env_def()` with
    /// `pli->cur_pass_idx` = `p`) on `dsq`, the sequence that pass searches: the number of
    /// windows that survived the local Forward filters, merged (`nwin`), and the envelopes.
    /// Passes 1 to 5. The caller calls [`Self::reuse`] once per window and strand, before its
    /// first pass, as cmsearch calls `cm_pipeline_Reuse()` after each `cm_Pipeline()`.
    pub fn envelopes_pass(
        &self,
        ws: &mut FilterWork,
        dsq: &[u8],
        p: usize,
        counts: &mut Counts,
        mut detail: Option<&mut Detail>,
    ) -> Result<(usize, Vec<Envelope>)> {
        if !self.th.do_edef {
            return Err(Error::Input(
                "the HMM filter stages are off (--max or --nohmm)".into(),
            ));
        }
        if !(pass::STD_ANY..=pass::P5_AND_3P_ANY).contains(&p) {
            return Err(Error::Input(format!("pipeline pass {p} is not offered")));
        }
        let n = dsq.len() as i64;
        if n == 0 {
            return Ok((0, Vec::new()));
        }
        let st = self.stages(p);
        let merged =
            self.local_stages(ws, dsq, &st, self.ssv_thresh, counts, detail.as_deref_mut())?;

        // pli_p7_env_def()
        let mut envs = Vec::new();
        for (i, &(s, e, _)) in merged.iter().enumerate() {
            // a window without the residue the pass forces into its hits doesn't survive
            if enforces_first_res(p) && s != 1 || enforces_final_res(p) && e != n {
                continue;
            }
            let sub = &dsq[(s - 1) as usize..e as usize];
            if p == pass::P5_AND_3P_ANY {
                super::anytrunc::local_envelopes(self, ws, sub, s, counts, &mut envs)?;
                continue;
            }
            let g = self.glocal_stages(ws, sub, i, s, e, p, counts, &mut envs)?;
            if let Some(d) = detail.as_deref_mut() {
                d.glocal.push(g);
            }
        }
        Ok((merged.len(), envs))
    }

    /// The HMM-only pass's local stages (`pli_p7_filter()` with `pli->cur_pass_idx` =
    /// `PLI_PASS_HMM_ONLY_ANY`) on `dsq`: the windows that survived them, merged, 1-based.
    pub fn hmmonly_windows(
        &self,
        ws: &mut FilterWork,
        dsq: &[u8],
        counts: &mut Counts,
    ) -> Result<Vec<(i64, i64)>> {
        if dsq.is_empty() {
            return Ok(Vec::new());
        }
        let st = self.stages(pass::HMM_ONLY_ANY);
        let merged = self.local_stages(ws, dsq, &st, self.ssv_thresh_hmmonly, counts, None)?;
        Ok(merged.into_iter().map(|(s, e, _)| (s, e)).collect())
    }

    /// `pli_p7_filter()` with the settings `st` and SSV threshold `ssv_thresh`: the windows
    /// of `dsq` (non-empty) that survive the local stages, overlapping ones merged, with the
    /// best score each reached.
    fn local_stages(
        &self,
        ws: &mut FilterWork,
        dsq: &[u8],
        st: &Stages,
        ssv_thresh: u8,
        counts: &mut Counts,
        mut detail: Option<&mut Detail>,
    ) -> Result<Vec<(i64, i64, f32)>> {
        let n = dsq.len() as i64;
        // pli_p7_filter(): windows
        let wins: Vec<(i64, i64)> = if st.msv {
            self.ssv_windows(ws, dsq, ssv_thresh)
        } else {
            let mw = self.max_w as i64;
            let mut nwin = 1i64;
            if n > 2 * mw {
                let span = 2 * mw - (mw - 1);
                nwin += ((n - 2 * mw) as i32 / span as i32) as i64;
                if (n - 2 * mw) % span > 0 {
                    nwin += 1;
                }
            }
            (0..nwin)
                .map(|i| {
                    let s = 1 + i * (mw + 1);
                    (s, (s + 2 * mw - 1).min(n))
                })
                .collect()
        };
        counts.n_past_msv += wins.len() as u64;

        let mut surv = vec![[false; 6]; wins.len()];
        let mut wb = vec![-999.0f32; wins.len()];
        let mut wds: Vec<(WinDetail, Option<f32>, bool)> = Vec::with_capacity(FWD_CHUNK);
        let mut need: Vec<usize> = Vec::with_capacity(FWD_CHUNK);
        let mut fwdsc: Vec<std::result::Result<f32, DpRange>> = Vec::with_capacity(FWD_CHUNK);
        for c0 in (0..wins.len()).step_by(FWD_CHUNK) {
            let chunk = &wins[c0..(c0 + FWD_CHUNK).min(wins.len())];
            let sub = |(s, e): (i64, i64)| &dsq[(s - 1) as usize..e as usize];
            // F1b to F2b, window by window
            wds.clear();
            need.clear();
            for (k, &w) in chunk.iter().enumerate() {
                let wlen = sub(w).len();
                ws.bg.set_length(wlen);
                let nullsc = ws.bg.null_one(wlen);
                let mut wd = WinDetail {
                    ws: w.0,
                    we: w.1,
                    surv: [false; 6],
                    nullsc,
                    vfsc: None,
                    fwdsc: None,
                    filtersc: None,
                };
                let mut filtersc: Option<f32> = None;
                let on = self.pre_fwd_stages(
                    ws,
                    sub(w),
                    st,
                    &mut filtersc,
                    &mut wd,
                    &mut wb[c0 + k],
                    counts,
                );
                if on {
                    need.push(k);
                }
                wds.push((wd, filtersc, on));
            }
            // F3: the Forward filters of the windows that got this far, together (each with the
            // N, C and J transitions of its length, as p7_oprofile_ReconfigLength() sets them)
            fwdsc.clear();
            fwdsc.resize(need.len(), Ok(0.0));
            if st.fwd && !need.is_empty() {
                let FilterWork { om, fwds, .. } = &mut *ws;
                if fwds.len() < need.len() {
                    fwds.resize_with(need.len(), FMatrix::new);
                }
                let xfs: Vec<Xf> = need
                    .iter()
                    .map(|&k| {
                        om.reconfig_rest_length(sub(chunk[k]).len());
                        om.xf
                    })
                    .collect();
                let mut jobs: Vec<FwdJob> = need
                    .iter()
                    .zip(fwds.iter_mut())
                    .zip(&xfs)
                    .map(|((&k, mx), &xf)| FwdJob {
                        dsq: sub(chunk[k]),
                        xf,
                        rf: None,
                        mx,
                        sc: Ok(0.0),
                    })
                    .collect();
                forward_batch(om, &mut jobs, false);
                for (f, j) in fwdsc.iter_mut().zip(&jobs) {
                    *f = j.sc;
                }
            }
            // F3 and F3b's verdicts, window by window
            let mut nf = 0;
            for (k, (mut wd, mut filtersc, on)) in wds.drain(..).enumerate() {
                let i = c0 + k;
                let mut r = Ok(());
                if on {
                    r = self.post_fwd_stages(
                        ws,
                        sub(chunk[k]),
                        st,
                        fwdsc[nf],
                        &mut filtersc,
                        &mut wd,
                        &mut wb[i],
                        counts,
                    );
                    nf += 1;
                }
                wd.filtersc = filtersc;
                surv[i] = wd.surv;
                if let Some(d) = detail.as_deref_mut() {
                    d.wins.push(wd);
                }
                r?;
            }
        }
        for (i, &(s, e)) in wins.iter().enumerate() {
            let wlen = e - s + 1;
            let f = &surv[i];
            let pos = [
                &mut counts.pos_past_msv,
                &mut counts.pos_past_msvbias,
                &mut counts.pos_past_vit,
                &mut counts.pos_past_vitbias,
                &mut counts.pos_past_fwd,
                &mut counts.pos_past_fwdbias,
            ];
            let overlap = if i > 0 { wins[i - 1].1 - s + 1 } else { 0 };
            for (st, p) in pos.into_iter().enumerate() {
                if f[st] {
                    *p += wlen;
                    if overlap > 0 && surv[i - 1][st] {
                        *p -= overlap;
                    }
                }
            }
        }
        // the survivors of F3b, overlapping ones merged
        let mut kept: Vec<(i64, i64, f32)> = Vec::new();
        for (i, &(s, e)) in wins.iter().enumerate() {
            if surv[i][5] {
                kept.push((s, e, wb[i]));
            }
        }
        let mut merged: Vec<(i64, i64, f32)> = Vec::with_capacity(kept.len());
        let mut i = 0;
        while i < kept.len() {
            let mut cur = kept[i];
            let mut i2 = i + 1;
            while i2 < kept.len() && cur.1 + 1 >= kept[i2].0 {
                cur.1 = kept[i2].1;
                cur.2 = if cur.2 > kept[i2].2 {
                    cur.2
                } else {
                    kept[i2].2
                };
                i2 += 1;
            }
            merged.push(cur);
            i = i2;
        }
        if let Some(d) = detail {
            d.after_local = *counts;
            d.merged = merged.clone();
        }
        Ok(merged)
    }

    /// One window's local stages before Forward: F1b (MSV bias, off by default), F2 and F2b
    /// (Viterbi). `wd.surv` and `wb` record how far it got; true if it passed them.
    #[allow(clippy::too_many_arguments)]
    fn pre_fwd_stages(
        &self,
        ws: &mut FilterWork,
        sub: &[u8],
        st: &Stages,
        filtersc: &mut Option<f32>,
        wd: &mut WinDetail,
        wb: &mut f32,
        counts: &mut Counts,
    ) -> bool {
        let ev = &self.ev;
        let wlen = sub.len();
        let nullsc = wd.nullsc;
        let bits = |sc: f32, null: f32| to_f32(ftz(sc - null) as f64 / LOG2);
        let FilterWork {
            om, bg, filters, ..
        } = ws;
        wd.surv[0] = true;
        let msvbias = st.msvbias;
        if msvbias {
            om.reconfig_msv_length(wlen);
            let mfsc = filters.msv(om, sub).score().unwrap();
            let fs = bg.filter_score(sub);
            *filtersc = Some(fs);
            let p = gumbel_surv(bits(mfsc, fs) as f64, ev.lmmu as f64, ev.lmlambda as f64);
            if p > st.f1b {
                return false;
            }
        }
        counts.n_past_msvbias += 1;
        wd.surv[1] = true;
        if msvbias {
            om.reconfig_rest_length(wlen);
        } else {
            om.reconfig_length(wlen);
        }
        let mut vfsc = 0.0f32;
        if st.vit {
            vfsc = filters.vit(om, sub).score().unwrap();
            wd.vfsc = Some(vfsc);
            let wsc = bits(vfsc, nullsc);
            *wb = wsc;
            let p = gumbel_surv(wsc as f64, ev.lvmu as f64, ev.lvlambda as f64);
            if p > st.f2 {
                return false;
            }
        }
        counts.n_past_vit += 1;
        wd.surv[2] = true;
        if st.vit && st.vitbias {
            let fs = *filtersc.get_or_insert_with(|| bg.filter_score(sub));
            let wsc = bits(vfsc, fs);
            *wb = wsc;
            let p = gumbel_surv(wsc as f64, ev.lvmu as f64, ev.lvlambda as f64);
            if p > st.f2b {
                return false;
            }
        }
        counts.n_past_vitbias += 1;
        wd.surv[3] = true;
        true
    }

    /// The rest of a window's local stages, given its local Forward score `fwd` (unused if
    /// the Forward filter is off): F3 and F3b (its bias filter).
    #[allow(clippy::too_many_arguments)]
    fn post_fwd_stages(
        &self,
        ws: &mut FilterWork,
        sub: &[u8],
        st: &Stages,
        fwd: std::result::Result<f32, DpRange>,
        filtersc: &mut Option<f32>,
        wd: &mut WinDetail,
        wb: &mut f32,
        counts: &mut Counts,
    ) -> Result<()> {
        let ev = &self.ev;
        let wlen = sub.len();
        let nullsc = wd.nullsc;
        let bits = |sc: f32, null: f32| to_f32(ftz(sc - null) as f64 / LOG2);
        let bg = &mut ws.bg;
        let mut fwdsc = 0.0f32;
        if st.fwd {
            // HMMER raises an exception on a NaN, zero or infinite score, which cmsearch's
            // default handler makes fatal
            fwdsc = fwd.map_err(|e: DpRange| {
                Error::Input(format!(
                    "local Forward filter of a {wlen}-residue window: {e:?}"
                ))
            })?;
            wd.fwdsc = Some(fwdsc);
            let wsc = bits(fwdsc, nullsc);
            *wb = wsc;
            let p = exp_surv(wsc as f64, ev.lftau as f64, ev.lflambda as f64);
            if p > st.f3 {
                return Ok(());
            }
        }
        counts.n_past_fwd += 1;
        wd.surv[4] = true;
        if st.fwd && st.fwdbias {
            let fs = match *filtersc {
                Some(fs) => fs,
                None => {
                    // the window's length, which the bias filter's null model depends on
                    bg.set_length(wlen);
                    *filtersc.insert(bg.filter_score(sub))
                }
            };
            let wsc = bits(fwdsc, fs);
            *wb = wsc;
            let p = exp_surv(wsc as f64, ev.lftau as f64, ev.lflambda as f64);
            if p > st.f3b {
                return Ok(());
            }
        }
        counts.n_past_fwdbias += 1;
        wd.surv[5] = true;
        Ok(())
    }

    /// One merged window's glocal stages (`pli_p7_env_def()`) in pass `pidx`: glocal Forward
    /// (F4) and its bias filter (F4b), then envelope definition and each envelope's P-value
    /// (F5; F5b off by default). Kept envelopes are appended to `envs`, in window coordinates.
    /// The standard pass uses the glocal profile and the glocal Forward statistics; the
    /// passes of truncated hits use `Rgm`, `Lgm` or `Tgm` and the local Forward statistics,
    /// `Lgm`'s scores corrected by log(1/M) for its begins, which are not equiprobable.
    #[allow(clippy::too_many_arguments)]
    fn glocal_stages(
        &self,
        ws: &mut FilterWork,
        sub: &[u8],
        i: usize,
        s: i64,
        e: i64,
        pidx: usize,
        counts: &mut Counts,
        envs: &mut Vec<Envelope>,
    ) -> Result<GlocalDetail> {
        let (th, ev) = (&self.th, &self.ev);
        let wlen = sub.len();
        let FilterWork {
            gm,
            tr,
            bg,
            gxf,
            gxb,
            ddef,
            ..
        } = ws;
        let bits = |sc: f32, null: f32| to_f32(ftz(sc - null) as f64 / LOG2);
        let gsurv = |x: f32| exp_surv(x as f64, ev.gfmu as f64, ev.gflambda as f64);
        let lsurv = |x: f32| exp_surv(x as f64, ev.lftau as f64, ev.lflambda as f64);
        bg.set_length(wlen);
        let nullsc = bg.null_one(wlen);
        // use_gm, use_Rgm, use_Lgm or use_Tgm, and for Rgm and Lgm the correction of their
        // scores (Rgm_correction is 0)
        let (gm, rl_corr): (&mut Profile, Option<f32>) = match pidx {
            pass::P5_ONLY_FORCE => {
                reconfig_length_5p_trunc(&mut tr.rgm, wlen);
                (&mut tr.rgm, Some(0.0))
            }
            pass::P3_ONLY_FORCE => {
                reconfig_length_3p_trunc(&mut tr.lgm, wlen);
                // Lgm_correction = log(1./Lgm->M)
                let corr = to_f32(log(1.0 / tr.lgm.m as i32 as f64));
                (&mut tr.lgm, Some(corr))
            }
            // Tgm: no length reconfiguration
            pass::P5_AND_3P_FORCE => (&mut tr.tgm, None),
            _ => {
                gm.reconfig_length(wlen);
                (gm, None)
            }
        };
        let local_stats = pidx != pass::STD_ANY;
        let surv = |x: f32| if local_stats { lsurv(x) } else { gsurv(x) };
        let fwdsc = g_forward(sub, gm, gxf);
        // safe_lfwdsc, a score <= the local Forward score
        let safe_lfwdsc = rl_corr.map(|c| ftz(fwdsc + c));
        let p = surv(bits(safe_lfwdsc.unwrap_or(fwdsc), nullsc));
        let mut g = GlocalDetail {
            i,
            ws: s,
            we: e,
            nullsc,
            fwdsc,
            p,
            bias: None,
            edef: None,
            doms: Vec::new(),
        };
        if p > th.f4 {
            return Ok(g);
        }
        counts.n_past_gfwd += 1;
        counts.pos_past_gfwd += wlen as i64;
        if th.do_gfwdbias {
            let fs = bg.filter_score(sub);
            // with Rgm and Lgm, Infernal's bias filter leaves the bias score out
            let p = match safe_lfwdsc {
                Some(safe) => surv(bits(safe, nullsc)),
                None => surv(bits(fwdsc, fs)),
            };
            g.bias = Some((fs, p));
            if p > th.f4b {
                return Ok(g);
            }
            counts.n_past_gfwdbias += 1;
            counts.pos_past_gfwdbias += wlen as i64;
        }
        let bcksc = g_backward(sub, gm, gxb);
        ddef.dcl.clear();
        ddef.by_posterior_heuristics(sub, gm, gxf, gxb)?;
        g.edef = Some((
            bcksc,
            [
                ddef.nregions,
                ddef.nclustered,
                ddef.noverlaps,
                ddef.nenvelopes,
                ddef.dcl.len(),
            ],
        ));
        if ddef.nregions == 0 || ddef.nenvelopes == 0 {
            return Ok(g);
        }
        // env_sc_for_pvalue += Rgm_correction (or Lgm_correction) / eslCONST_LOG2
        let correct = |sc: f32| match rl_corr {
            Some(c) => to_f32(sc as f64 + c as f64 / LOG2),
            None => sc,
        };
        // log((float) wlen / (float) (wlen+3)), the length penalty for residues outside
        let lpen = log((wlen as i32 as f32 / (wlen as i32 + 3) as f32) as f64);
        for dom in ddef.dcl.iter() {
            let env_len = dom.jenv - dom.ienv + 1;
            let env_sc = to_f32(dom.envsc as f64 + (wlen - env_len) as f64 * lpen);
            let mut sc = correct(bits(env_sc, nullsc));
            let p = surv(sc);
            g.doms.push(DomDetail {
                ienv: dom.ienv,
                jenv: dom.jenv,
                envsc: dom.envsc,
                score: sc,
                p,
                kept: None,
            });
            if p > th.f5 {
                continue;
            }
            counts.n_past_edef += 1;
            counts.pos_past_edef += env_len as i64;
            if th.do_edefbias {
                // the bias filter's score of the whole window; the envelope keeps the
                // score of this stage
                let fs = bg.filter_score(sub);
                sc = correct(bits(env_sc, fs));
                let p = surv(sc);
                if p > th.f5b {
                    continue;
                }
            }
            counts.n_past_edefbias += 1;
            counts.pos_past_edefbias += env_len as i64;
            let env = Envelope {
                start: dom.ienv as i64 + s - 1,
                end: dom.jenv as i64 + s - 1,
                score: sc,
            };
            g.doms.last_mut().unwrap().kept = Some(env);
            envs.push(env);
        }
        Ok(g)
    }
}
