//! Truncated hits: the pipeline passes that look for them (`PLI_PASS_*`, `cm_pipeline.c`), the
//! truncation modes of parse tree nodes (`TRMODE_*`) and the truncated begin penalties
//! (`CM_TR_PENALTIES`, `cm_trunc.c`).
//!
//! A hit is truncated when the target sequence ends inside it: its 5' end is missing (the
//! sequence starts within the hit, mode R: only the right halves of the model's states emit),
//! its 3' end (mode L) or both (mode T, rooted at a bifurcation). Infernal searches the ends
//! of every target again for such hits, with the first and/or final residue of the target
//! forced into the hit, and a truncated begin into any state scores a penalty.
//!
//! The [`pass`] constants number the passes, as [`CmHit::pass`](crate::cm::search::CmHit::pass)
//! and cmsearch's `--tblout` `pass` column give them, and [`enforces_first_res`],
//! [`enforces_final_res`] and [`allows_truncation`] say what each pass allows. The rest of the
//! module (modes, penalties, the truncated profiles of the filter HMM) is the search engine's
//! and hidden from the documentation.

#![allow(clippy::needless_range_loop)]

use super::config::sre_log2;
use super::cp9::{Cp9, emit_map, expected_occupancy};
use super::{Cm, IMPOSSIBLE, nd, not_impossible, sid, st};
use crate::float::{ftz, log, logf_via_double, to_f32};
use crate::profile::{Mode, Profile, ts, xs};

/// Pipeline passes (`PLI_PASS_*` in `infernal.h`), the values of
/// [`CmHit::pass`](crate::cm::search::CmHit::pass). 0 sums the others in the statistics.
///
/// # Examples
///
/// ```
/// use mmhm::cm::trunc::{allows_truncation, enforces_first_res, pass};
///
/// assert!(!allows_truncation(pass::STD_ANY));
/// assert!(allows_truncation(pass::P5_ONLY_FORCE) && enforces_first_res(pass::P5_ONLY_FORCE));
/// assert!(!allows_truncation(pass::HMM_ONLY_ANY));
/// ```
pub mod pass {
    /// The statistics summed over every CM pass (`PLI_PASS_CM_SUMMED`); no hit has it.
    pub const CM_SUMMED: usize = 0;
    /// The standard pass over whole windows: no truncated hits (`PLI_PASS_STD_ANY`).
    pub const STD_ANY: usize = 1;
    /// Hits truncated at the 5' end, which must include the target's first residue: the first
    /// maxW residues of each target (`PLI_PASS_5P_ONLY_FORCE`).
    pub const P5_ONLY_FORCE: usize = 2;
    /// Hits truncated at the 3' end, which must include the target's final residue: the last
    /// maxW residues of each target (`PLI_PASS_3P_ONLY_FORCE`).
    pub const P3_ONLY_FORCE: usize = 3;
    /// Hits truncated at both ends, which must include the first and the final residue: a
    /// target no longer than maxW (`PLI_PASS_5P_AND_3P_FORCE`).
    pub const P5_AND_3P_FORCE: usize = 4;
    /// Hits truncated anywhere, at either or both ends (`--anytrunc`,
    /// `PLI_PASS_5P_AND_3P_ANY`).
    pub const P5_AND_3P_ANY: usize = 5;
    /// The HMM-only pipeline's pass (`--hmmonly`, or a local search of a model without base
    /// pairs; `PLI_PASS_HMM_ONLY_ANY`). Its hits are reported as `hmm` and never as
    /// truncated.
    pub const HMM_ONLY_ANY: usize = 6;
    /// Number of passes (`NPLI_PASSES`).
    pub const N: usize = 7;
}

/// Whether hits of pass `p` must include the window's first residue
/// (`cm_pli_PassEnforcesFirstRes()`): passes [`pass::P5_ONLY_FORCE`] and
/// [`pass::P5_AND_3P_FORCE`].
pub fn enforces_first_res(p: usize) -> bool {
    matches!(p, pass::P5_ONLY_FORCE | pass::P5_AND_3P_FORCE)
}

/// Whether hits of pass `p` must include the window's final residue
/// (`cm_pli_PassEnforcesFinalRes()`): passes [`pass::P3_ONLY_FORCE`] and
/// [`pass::P5_AND_3P_FORCE`].
pub fn enforces_final_res(p: usize) -> bool {
    matches!(p, pass::P3_ONLY_FORCE | pass::P5_AND_3P_FORCE)
}

/// Whether pass `p` looks for truncated hits with the CM (`cm_pli_PassAllowsTruncation()`):
/// passes 2 to 5. The HMM-only pass is not one of them.
pub fn allows_truncation(p: usize) -> bool {
    matches!(
        p,
        pass::P5_ONLY_FORCE | pass::P3_ONLY_FORCE | pass::P5_AND_3P_FORCE | pass::P5_AND_3P_ANY
    )
}

/// Truncation modes of parse tree nodes and DP matrices (Infernal's values): T (both halves
/// missing, a bifurcation's children both truncated), R (left half missing), L (right half
/// missing), J (joint, not truncated).
// public for cm::display and the truncated scanners and alignment, not API
#[doc(hidden)]
pub mod trmode {
    pub const T: u8 = 0;
    pub const R: u8 = 1;
    pub const L: u8 = 2;
    pub const J: u8 = 3;
    pub const UNKNOWN: u8 = 4;
}

// public for the truncated scanners and alignment, not API
#[doc(hidden)]
/// `cm_TrFillFromPassIdx()`: which of the L, R and T matrices a truncated pass fills;
/// None for a pass without truncation.
pub fn fill_from_pass(p: usize) -> Option<(bool, bool, bool)> {
    match p {
        pass::P5_AND_3P_FORCE | pass::P5_AND_3P_ANY => Some((true, true, true)),
        pass::P5_ONLY_FORCE => Some((false, true, false)),
        pass::P3_ONLY_FORCE => Some((true, false, false)),
        _ => None,
    }
}

// public for the truncated scanners and alignment, not API
#[doc(hidden)]
/// `cm_TrFillFromMode()`: which of the L, R and T matrices an alignment in mode `mode` fills.
pub fn fill_from_mode(mode: u8) -> (bool, bool, bool) {
    match mode {
        trmode::J => (false, false, false),
        trmode::L => (true, false, false),
        trmode::R => (false, true, false),
        _ => (true, true, true),
    }
}

/// Indices of the penalty arrays (`TRPENALTY_*`).
// public for the search engine, not API
#[doc(hidden)]
pub const TRPENALTY_5P_AND_3P: usize = 0;
// public for the search engine, not API
#[doc(hidden)]
pub const TRPENALTY_5P_ONLY: usize = 1;
// public for the search engine, not API
#[doc(hidden)]
pub const TRPENALTY_3P_ONLY: usize = 2;

/// `cm_tr_penalties_IdxForPass()`.
// public for the search engine, not API
#[doc(hidden)]
pub fn penalty_idx_for_pass(p: usize) -> Option<usize> {
    match p {
        pass::P5_ONLY_FORCE => Some(TRPENALTY_5P_ONLY),
        pass::P3_ONLY_FORCE => Some(TRPENALTY_3P_ONLY),
        pass::P5_AND_3P_FORCE | pass::P5_AND_3P_ANY => Some(TRPENALTY_5P_AND_3P),
        _ => None,
    }
}

/// Truncated begin penalties in bits (`CM_TR_PENALTIES`): `g[idx][v]` in glocal mode,
/// `l[idx][v]` in local mode, `IMPOSSIBLE` where no truncated begin into v is allowed.
// public for cm::search and dev/cmdump_hb_fmt.rs (tests/cm_hb_ref.rs), not API
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct TrPenalties {
    pub g: [Vec<f32>; 3],
    pub l: [Vec<f32>; 3],
}

impl TrPenalties {
    /// `cm_tr_penalties_Create(cm, FALSE, ...)` for `cm` as read (cm_Configure() makes the
    /// penalties before it localises the model).
    pub fn new(cm: &Cm) -> TrPenalties {
        let mm = cm.m;
        let mut g: [Vec<f32>; 3] = std::array::from_fn(|_| vec![IMPOSSIBLE; mm]);
        let mut l: [Vec<f32>; 3] = std::array::from_fn(|_| vec![IMPOSSIBLE; mm]);
        let emap = emit_map(cm);
        let clen = emap.clen;

        // cm_CalculateLocalBeginProbs(cm, cm->pbegin, cm->t, begin)
        let starts = |t: u8| matches!(t, nd::MATP | nd::MATL | nd::MATR | nd::BIF);
        let nstarts = (2..cm.nodes).filter(|&n| starts(cm.ndtype[n])).count();
        let mut begin = vec![0.0f32; mm];
        begin[cm.nodemap[1]] = (1.0 - cm.pbegin as f64) as f32;
        let p = cm.pbegin / nstarts as f32;
        for n in 2..cm.nodes {
            if starts(cm.ndtype[n]) {
                begin[cm.nodemap[n]] = p;
            }
        }
        let psi = expected_occupancy(cm);

        let g_5and3 = (2.0 / (clen * (clen + 1)) as f64) as f32;
        let g_5or3 = (1.0 / clen as f64) as f32;
        let (mut prv5, mut prv3, mut prv53) = (0.0f32, 0.0f32, 0.0f32);
        const P53: usize = TRPENALTY_5P_AND_3P;
        const P5: usize = TRPENALTY_5P_ONLY;
        const P3: usize = TRPENALTY_3P_ONLY;
        for n in 0..cm.nodes {
            let t = cm.ndtype[n];
            let lpos = if matches!(t, nd::MATP | nd::MATL) {
                emap.lpos[n]
            } else {
                emap.lpos[n] + 1
            };
            let rpos = if matches!(t, nd::MATP | nd::MATR) {
                emap.rpos[n]
            } else {
                emap.rpos[n] - 1
            };
            if t == nd::END {
                prv5 = 0.0;
                prv3 = 0.0;
                prv53 = 0.0;
            } else if t == nd::BEGL || t == nd::BEGR {
                let b = cm.plast[cm.nodemap[n]] as usize;
                prv5 = if t == nd::BEGL { 0.0 } else { l[P5][b] };
                prv3 = if t == nd::BEGR { 0.0 } else { l[P3][b] };
                prv53 = l[P53][b];
            } else if matches!(t, nd::MATP | nd::MATL | nd::MATR | nd::BIF) {
                let m = cm.nodemap[n];
                let (i1, i2) = inserts_given_node_index(cm, n - 1);
                // Infernal compares ndtype with MATP_MP here (== ROOT_nd), never true
                let m_psi = psi[m] as f32;
                let i1_psi = i1.map_or(0.0, |i| psi[i] as f32);
                let i2_psi = i2.map_or(0.0, |i| psi[i] as f32);
                let summed_psi = m_psi + i1_psi + i2_psi;
                assert!(!not_impossible(g[P53][m]), "truncation penalty set twice");
                let set = |a: &mut Vec<f32>, prob: f32| {
                    a[m] = (m_psi / summed_psi) * prob;
                    if let Some(i) = i1 {
                        a[i] = (i1_psi / summed_psi) * prob;
                    }
                    if let Some(i) = i2 {
                        a[i] = (i2_psi / summed_psi) * prob;
                    }
                };
                set(&mut g[P53], g_5and3);
                if rpos == clen {
                    set(&mut g[P5], g_5or3);
                }
                if lpos == 1 {
                    set(&mut g[P3], g_5or3);
                }
                let subtree_clen = rpos - lpos + 1;
                let nfrag5 = subtree_clen;
                let nfrag3 = subtree_clen;
                let nfrag53 = (subtree_clen * (subtree_clen + 1)) / 2;
                let cur5 = begin[m] / nfrag5 as f32 + prv5;
                let cur3 = begin[m] / nfrag3 as f32 + prv3;
                let cur53 = begin[m] / nfrag53 as f32 + prv53;
                set(&mut l[P53], cur53);
                set(&mut l[P5], cur5);
                set(&mut l[P3], cur3);
                prv5 = if t == nd::MATL { cur5 } else { 0.0 };
                prv3 = if t == nd::MATR { cur3 } else { 0.0 };
                prv53 = cur53;
            }
        }
        let lg2 = |x: f32| sre_log2(x as f64) as f32;
        for v in 0..mm {
            let s = cm.stid[v];
            let ok = matches!(s, sid::MATP_MP | sid::MATL_ML | sid::MATR_MR | sid::BIF_B)
                || (matches!(cm.sttype[v], st::IL | st::IR) && !state_is_detached(cm, v));
            if !ok {
                continue;
            }
            if s == sid::MATP_IL && cm.ndtype[cm.ndidx[v] + 1] == nd::END {
                continue;
            }
            assert!(
                not_impossible(g[P53][v]),
                "truncation penalty of state {v} unset"
            );
            g[P53][v] = lg2(g[P53][v]);
            for idx in [P5, P3] {
                if not_impossible(g[idx][v]) {
                    g[idx][v] = lg2(g[idx][v]);
                }
            }
            for idx in [P53, P5, P3] {
                l[idx][v] = lg2(l[idx][v]);
            }
        }
        TrPenalties { g, l }
    }

    /// The penalties a truncated pass uses: local or glocal, by the pass's penalty index.
    pub fn for_pass(&self, p: usize, local: bool) -> &[f32] {
        let idx = penalty_idx_for_pass(p).expect("pass without truncation");
        if local { &self.l[idx] } else { &self.g[idx] }
    }
}

// public for the search engine, not API
#[doc(hidden)]
/// `InsertsGivenNodeIndex()`: the insert states of node `n`.
pub fn inserts_given_node_index(cm: &Cm, n: usize) -> (Option<usize>, Option<usize>) {
    let v = cm.nodemap[n];
    match cm.ndtype[n] {
        nd::MATP => (Some(v + 4), Some(v + 5)),
        nd::MATL | nd::MATR => (Some(v + 2), None),
        nd::BEGR => (Some(v + 1), None),
        nd::ROOT => (Some(v + 1), Some(v + 2)),
        _ => (None, None),
    }
}

// public for the search engine, not API
#[doc(hidden)]
/// `StateIsDetached()`: an insert state just before an END_E, which no parse can use.
pub fn state_is_detached(cm: &Cm, v: usize) -> bool {
    v + 1 < cm.m && cm.stid[v + 1] == sid::END_E
}

// public for cm::search and dev/cmdump_hb_fmt.rs (tests/cm_hb_ref.rs), not API
#[doc(hidden)]
/// The CP9 HMM that pass `p` derives bands from (`cp9_Seq2Bands()`): `std` (`cm->cp9`) for
/// the standard pass, else of `tr` (`[Lcp9, Rcp9, Tcp9]`, [`Cp9::truncated`]) Rcp9 for 5'
/// truncation, Lcp9 for 3' and Tcp9 for both.
pub fn cp9_for_pass<'a>(std: &'a Cp9, tr: &'a [Cp9; 3], p: usize) -> &'a Cp9 {
    match p {
        pass::P5_ONLY_FORCE => &tr[1],
        pass::P3_ONLY_FORCE => &tr[0],
        pass::P5_AND_3P_FORCE | pass::P5_AND_3P_ANY => &tr[2],
        _ => std,
    }
}

/// The filter HMM's profiles for envelopes of truncated hits (`setup_hmm_filter()` in
/// `cmsearch.c`, `cm_p7_modelconfig_trunc.c`): `Rgm` for hits truncated 5' (pass 2), `Lgm` for
/// 3' (pass 3) and `Tgm` for both (pass 4). All three are unihit and score a hit as
/// `pli_p7_env_def()` wants: Rgm begins anywhere with probability 1/M at the window's first
/// residue and ends at node M; Lgm begins at node 1 (with the glocal wing retraction) and ends
/// anywhere at the window's final residue; Tgm is the local profile, made to begin at the
/// first residue and end at the final one.
// public for cm::p7filter, not API
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct TruncProfiles {
    pub rgm: Profile,
    pub lgm: Profile,
    pub tgm: Profile,
}

impl TruncProfiles {
    /// From the local (`lgm_local`) and the glocal (`gm`) profiles of the filter HMM, both
    /// configured for length 100 as `setup_hmm_filter()` configures them.
    pub fn new(gm_local: &Profile, gm: &Profile) -> TruncProfiles {
        let mut tgm = gm_local.clone();
        config_5p_and_3p_trunc(&mut tgm, 100);
        let mut rgm = gm.clone();
        config_5p_trunc(&mut rgm, 100);
        let mut lgm = gm.clone();
        config_3p_trunc(&mut lgm, 100);
        TruncProfiles { rgm, lgm, tgm }
    }
}

// public for the filter HMM's set-up, not API
#[doc(hidden)]
/// `p7_ProfileConfig5PrimeTrunc(gm, L)` on a glocal profile: uniform entry 1/M into every
/// match state, unihit (no J), and no N->N loop, so the hit starts at the first residue; the
/// mode is `p7_UNIGLOCAL` so ends are only out of node M. `nj` stays as it was (1, multihit),
/// which [`reconfig_length_5p_trunc`] uses.
pub fn config_5p_trunc(gm: &mut Profile, l: usize) {
    debug_assert!(!gm.mode.is_local());
    // log(1. / gm->M), in double
    let entry = to_f32(log(1.0 / gm.m as i32 as f64));
    for k in 1..=gm.m {
        gm.tsc[k - 1][ts::BM] = entry;
    }
    gm.mode = Mode::UniGlocal;
    gm.xsc[xs::N][xs::MOVE] = 0.0;
    gm.xsc[xs::E][xs::MOVE] = 0.0;
    gm.xsc[xs::N][xs::LOOP] = f32::NEG_INFINITY;
    gm.xsc[xs::E][xs::LOOP] = f32::NEG_INFINITY;
    gm.l = 0;
    reconfig_length_5p_trunc(gm, l);
}

// public for the filter HMM's set-up, not API
#[doc(hidden)]
/// `p7_ProfileConfig3PrimeTrunc(hmm, gm, L)` on a glocal profile: glocal entry (the wing
/// retraction this recomputes is the one `gm` already has, the same code on the same HMM),
/// unihit, no C->C loop so the hit ends at the final residue, and mode `p7_UNILOCAL` so it may
/// end out of any node.
pub fn config_3p_trunc(gm: &mut Profile, l: usize) {
    debug_assert!(!gm.mode.is_local());
    gm.mode = Mode::UniLocal;
    gm.xsc[xs::C][xs::MOVE] = 0.0;
    gm.xsc[xs::E][xs::MOVE] = 0.0;
    gm.xsc[xs::C][xs::LOOP] = f32::NEG_INFINITY;
    gm.xsc[xs::E][xs::LOOP] = f32::NEG_INFINITY;
    gm.l = 0;
    reconfig_length_3p_trunc(gm, l);
}

// public for the filter HMM's set-up, not API
#[doc(hidden)]
/// `p7_ProfileConfig5PrimeAnd3PrimeTrunc(gm, L)` on a local profile: unihit, no N->N or C->C
/// loops, `nj` 0 and no length configuration.
pub fn config_5p_and_3p_trunc(gm: &mut Profile, l: usize) {
    debug_assert!(gm.mode == Mode::Local);
    for s in [xs::N, xs::C, xs::E] {
        gm.xsc[s][xs::MOVE] = 0.0;
        gm.xsc[s][xs::LOOP] = f32::NEG_INFINITY;
    }
    gm.nj = 0.0;
    gm.l = l;
    gm.mode = Mode::UniLocal;
}

/// The C and J move and loop probabilities of the truncated profiles for target length `l`:
/// `(1 + nj) / (L + 1 + nj)` and its complement, in float.
fn trunc_length_probs(nj: f32, l: usize) -> (f32, f32) {
    let pmove = ftz((1.0 + nj) / ((l as i32 as f32 + 1.0) + nj));
    (pmove, 1.0 - pmove)
}

// public for the filter HMM's set-up, not API
#[doc(hidden)]
/// `p7_ReconfigLength5PrimeTrunc(gm, L)`: C (and J) transitions for a target of length `l`.
pub fn reconfig_length_5p_trunc(gm: &mut Profile, l: usize) {
    debug_assert!(gm.mode == Mode::UniGlocal);
    let (pmove, ploop) = trunc_length_probs(gm.nj, l);
    let (lp, mv) = (logf_via_double(ploop), logf_via_double(pmove));
    gm.xsc[xs::C] = [lp, mv];
    gm.xsc[xs::J] = [lp, mv];
    gm.l = l;
}

// public for the filter HMM's set-up, not API
#[doc(hidden)]
/// `p7_ReconfigLength3PrimeTrunc(gm, L)`: N (and J) transitions for a target of length `l`.
pub fn reconfig_length_3p_trunc(gm: &mut Profile, l: usize) {
    debug_assert!(gm.mode == Mode::UniLocal);
    let (pmove, ploop) = trunc_length_probs(gm.nj, l);
    let (lp, mv) = (logf_via_double(ploop), logf_via_double(pmove));
    gm.xsc[xs::N] = [lp, mv];
    gm.xsc[xs::J] = [lp, mv];
    gm.l = l;
}
