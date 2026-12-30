//! HMM banded truncated alignment of a hit, as cmsearch's `pli_align_hit()` does it in the
//! truncated pipeline passes: the envelope's bands shifted to the hit with truncation
//! (`cp9_ShiftCMBands(.., TRUE)`), then `cm_TrAlignHB()` in the hit's mode with optimal
//! accuracy and posteriors: truncated banded Inside (`cm_TrInsideAlignHB()`), Outside
//! (`cm_TrOutsideAlignHB()`), posteriors (`cm_TrPosteriorHB()`, `cm_TrEmitterPosteriorHB()`),
//! the optimally accurate parse (`cm_TrOptAccAlignHB()`, `cm_tr_alignT_hb()`) and its
//! posterior annotation (`cm_TrPostCodeHB()`); or, if those matrices would exceed the size
//! limit, truncated banded CYK (`cm_TrCYKInsideAlignHB()`) at twice the limit. All from
//! Infernal 1.1.5's `cm_dpalign_trunc.c`; the matrix sizes from `cm_mx.c`.
//!
//! The parse tree of a truncated alignment carries a mode per node (`Parsetree::mode`,
//! [`trmode`] values): node 0 is the root `ROOT_S` in the alignment's mode, node 1 the state
//! of the truncated begin (every truncated parse uses one; its penalty is
//! `trp.for_pass(p, local)[tr.state[1]]`, Infernal's `tr->trpenalty`). A node in mode L
//! spans `emitl..=emitr` but only its left emissions are aligned (right ones are missing,
//! beyond the sequence end); R the reverse; J both; T only at a B state (left child R, right
//! child L). A marginal node with `emitl > emitr` spans nothing. A truncated end (the
//! residues run out inside the model) adds no node: the last node's subtree simply stops,
//! as with a local end that emits nothing, but no EL node is added.

// public for dev/cmdump_hb_fmt.rs (tests/cm_hb_ref.rs, examples/cmdump_hb.rs), not API
#![doc(hidden)]
#![allow(
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::collapsible_else_if,
    clippy::collapsible_if,
    clippy::collapsible_match,
    clippy::explicit_counter_loop // the counters of Infernal's loops, kept as they are there
)]

use super::align_hb::{AlignTooBig, HbAlignment, USED_EL};
use super::config::{Configured, KP, sre_exp2};
use super::hmmband::Bands;
use super::parsetree::{LEFT, Parsetree, RIGHT};
use super::scan::{flogsum_table, logsum2_t};
use super::trunc::{TrPenalties, fill_from_mode, state_is_detached, trmode};
use super::{
    IMPOSSIBLE, not_impossible, sid, st, state_delta, state_left_delta, state_right_delta,
};

/// `sizeof(CM_TR_HB_SHADOW_MX)` in Infernal 1.1.5 on x86-64.
pub const SIZEOF_CM_TR_HB_SHADOW_MX: usize = 320;
/// `sizeof(CM_TR_HB_EMIT_MX)` in Infernal 1.1.5 on x86-64.
pub const SIZEOF_CM_TR_HB_EMIT_MX: usize = 128;

/// Shadow value: the root's truncated begin (`USED_TRUNC_BEGIN`).
pub const USED_TRUNC_BEGIN: u8 = 103;
/// Shadow value: a truncated end, the residues run out here (`USED_TRUNC_END`).
pub const USED_TRUNC_END: u8 = 104;
/// Child offsets in the shadows carry the child's mode (`TRMODE_{J,L,R}_OFFSET`).
const J_OFFSET: u8 = 0;
const L_OFFSET: u8 = 10;
const R_OFFSET: u8 = 20;

/// Deck indices (not Infernal's mode values).
const DJ: usize = 0;
const DL: usize = 1;
const DR: usize = 2;
const DT: usize = 3;
/// No deck for this state.
const NONE: usize = usize::MAX;

/// The deck of a mode.
#[inline]
fn deck(mode: u8) -> usize {
    match mode {
        trmode::J => DJ,
        trmode::L => DL,
        trmode::R => DR,
        trmode::T => DT,
        _ => panic!("bogus truncation mode {mode}"),
    }
}

/// An HMM banded truncated DP matrix (`CM_TR_HB_MX`): a J, L, R and T deck, each with the
/// states the bands mark valid in that mode. Cell (v, j, d) of deck k is
/// `dp[k][start[k][v] + rel[v][j - jmin[v]] + d - hdmin[v][..]]`; with local ends, the EL
/// deck of J, L and R (if valid) starts at `start[k][M]`, row j (0..=L) holding d in 0..=j.
#[derive(Clone, Debug, Default)]
pub struct TrHbMx {
    pub dp: [Vec<f32>; 4],
    pub start: [Vec<usize>; 4],
    pub rel: Vec<Vec<usize>>,
    /// Cells per state.
    pub vsize: Vec<usize>,
}

impl TrHbMx {
    /// `cm_tr_hb_mx_GrowTo()`: lay the decks out for bands `b` and `l` residues; every cell
    /// is IMPOSSIBLE.
    pub fn grow(&mut self, b: &Bands, l: usize, local_end: bool) {
        let m = b.cm_m;
        self.rel.resize(m, Vec::new());
        self.vsize.clear();
        for v in 0..m {
            let n = (b.jmax[v] - b.jmin[v] + 1).max(0) as usize;
            let r = &mut self.rel[v];
            r.clear();
            let mut cur = 0usize;
            for jp in 0..n {
                r.push(cur);
                cur += (b.hdmax[v][jp] - b.hdmin[v][jp] + 1).max(0) as usize;
            }
            self.vsize.push(cur);
        }
        let valid = [&b.jvalid, &b.lvalid, &b.rvalid, &b.tvalid];
        for k in 0..4 {
            let s = &mut self.start[k];
            s.clear();
            let mut cur = 0usize;
            for v in 0..m {
                if valid[k][v] {
                    s.push(cur);
                    cur += self.vsize[v];
                } else {
                    s.push(NONE);
                }
            }
            if k != DT && local_end && valid[k][m] {
                s.push(cur);
                cur += (l + 1) * (l + 2) / 2;
            } else {
                s.push(NONE);
            }
            self.dp[k].clear();
            self.dp[k].resize(cur, IMPOSSIBLE);
        }
    }

    /// The cell of state v in deck k at j offset `jp` and d offset `dp`.
    #[inline(always)]
    pub fn at(&self, k: usize, v: usize, jp: i32, dp: i32) -> usize {
        self.start[k][v] + self.rel[v][jp as usize] + dp as usize
    }
}

/// The shadow matrices (`CM_TR_HB_SHADOW_MX`): J, L and R child choices of non-B states
/// (`{J,L,R}yshadow`, laid out as the matrix decks), and for B states the right subtree
/// lengths (`{J,L,R,T}kshadow`) and the modes of an L or R parse's other child
/// (`Lkmode`, `Rkmode`), at `kstart[k][v] + rel[v][jp] + dp`.
#[derive(Clone, Debug, Default)]
pub struct TrHbShadow {
    pub ysh: [Vec<u8>; 3],
    pub ksh: [Vec<i32>; 4],
    pub kmode: [Vec<u8>; 2],
    pub kstart: [Vec<usize>; 4],
}

impl TrHbShadow {
    /// `cm_tr_hb_shadow_mx_GrowTo()` for matrix `mx` (already grown), with the initial values
    /// of the alignment functions: USED_EL, k = 0 and mode J.
    fn grow(&mut self, c: &Configured, b: &Bands, mx: &TrHbMx) {
        let m = b.cm_m;
        for k in 0..3 {
            self.ysh[k].clear();
            self.ysh[k].resize(mx.dp[k].len(), USED_EL);
        }
        let valid = [&b.jvalid, &b.lvalid, &b.rvalid, &b.tvalid];
        for k in 0..4 {
            let s = &mut self.kstart[k];
            s.clear();
            let mut cur = 0usize;
            for v in 0..m {
                if c.cm.sttype[v] == st::B && valid[k][v] {
                    s.push(cur);
                    cur += mx.vsize[v];
                } else {
                    s.push(NONE);
                }
            }
            self.ksh[k].clear();
            self.ksh[k].resize(cur, 0);
            if k == DL || k == DR {
                let km = &mut self.kmode[k - 1];
                km.clear();
                km.resize(cur, trmode::J);
            }
        }
    }
}

/// Posterior probabilities of residues being emitted (`CM_TR_HB_EMIT_MX`): per left emitter
/// `jl_pp[v][i-imin[v]]` (J mode) and `ll_pp` (L mode), per right emitter `jr_pp[v][j-jmin[v]]`
/// and `rr_pp`; with local ends `jl_pp[M]`, `ll_pp[M]` and `rr_pp[M]` are the EL state's, by
/// residue (0..=L).
#[derive(Clone, Debug, Default)]
pub struct TrHbEmitMx {
    pub jl_pp: Vec<Vec<f32>>,
    pub ll_pp: Vec<Vec<f32>>,
    pub jr_pp: Vec<Vec<f32>>,
    pub rr_pp: Vec<Vec<f32>>,
    pub sum: Vec<f32>,
}

/// Reusable matrices for [`tr_align_hit`].
#[derive(Clone, Debug, Default)]
pub struct TrAlignWork {
    /// Inside (`cm->trhb_mx`), later the optimal accuracy matrix.
    pub mx: TrHbMx,
    /// Outside, then posteriors (`cm->trhb_omx`).
    pub omx: TrHbMx,
    pub sh: TrHbShadow,
    pub emit: TrHbEmitMx,
}

/// The cell count of state v's rows `0..=jbw`.
fn state_cells(b: &Bands, v: usize) -> i64 {
    let jbw = b.jmax[v] - b.jmin[v];
    let mut n = 0i64;
    for jp in 0..=jbw.max(-1) {
        n += (b.hdmax[v][jp as usize] - b.hdmin[v][jp as usize] + 1) as i64;
    }
    n
}

/// `cm_tr_hb_shadow_mx_SizeNeeded()`, in megabytes.
pub fn tr_shadow_mx_mb(c: &Configured, b: &Bands) -> f32 {
    let m = b.cm_m;
    let mut mb = (SIZEOF_CM_TR_HB_SHADOW_MX + 3 * m * 8 + 4 * m * 8 + 4 * m * 4) as f32;
    let (mut jy, mut ly, mut ry) = (0i64, 0i64, 0i64);
    let (mut jk, mut lk, mut rk, mut tk) = (0i64, 0i64, 0i64, 0i64);
    for v in 0..m {
        let jbw = b.jmax[v] - b.jmin[v];
        let ptrs = (8u64.wrapping_mul((jbw + 1) as i64 as u64)) as f32;
        if c.cm.sttype[v] == st::B {
            if b.jvalid[v] {
                mb += ptrs;
                jk += state_cells(b, v);
            }
            if b.lvalid[v] {
                mb += ptrs;
                mb += ptrs;
                lk += state_cells(b, v);
            }
            if b.rvalid[v] {
                mb += ptrs;
                mb += ptrs;
                rk += state_cells(b, v);
            }
            if b.tvalid[v] {
                mb += ptrs;
                tk += state_cells(b, v);
            }
        } else {
            if b.jvalid[v] {
                mb += ptrs;
                jy += state_cells(b, v);
            }
            if b.lvalid[v] {
                mb += ptrs;
                ly += state_cells(b, v);
            }
            if b.rvalid[v] {
                mb += ptrs;
                ry += state_cells(b, v);
            }
        }
    }
    for n in [jk, lk, rk, tk] {
        mb += (4i64.wrapping_mul(n)) as u64 as f32;
    }
    for n in [lk, rk, jy, ly, ry] {
        mb += n as u64 as f32;
    }
    (mb as f64 * 0.000001) as f32
}

/// `cm_tr_hb_emit_mx_SizeNeeded()`, in megabytes.
pub fn tr_emit_mx_mb(c: &Configured, b: &Bands, l: usize) -> f32 {
    let cm = &c.cm;
    let mut mb = (SIZEOF_CM_TR_HB_EMIT_MX + 4 * (cm.m + 1) * 8) as f32;
    let (mut nl, mut nr) = (0i64, 0i64);
    for v in 0..cm.m {
        let t = cm.sttype[v];
        if matches!(t, st::MP | st::ML | st::IL) {
            nl += (b.imax[v] - b.imin[v] + 1) as i64;
        }
        if matches!(t, st::MP | st::MR | st::IR) {
            nr += (b.jmax[v] - b.jmin[v] + 1) as i64;
        }
    }
    if c.local() {
        nl += l as i64 + 1;
        nr += l as i64 + 1;
    }
    mb += (4i64.wrapping_mul(nl + nl + nr + nr + l as i64 + 1)) as u64 as f32;
    (mb as f64 * 0.000001) as f32
}

/// `cm_TrAlignSizeNeededHB(do_sample = FALSE)`: megabytes of the CM matrices (`cmtotmb`) for
/// a truncated alignment of `l` residues with bands `b`, with posteriors or not.
pub fn tr_align_size_needed(c: &Configured, b: &Bands, l: usize, do_post: bool) -> f32 {
    let mxmb = b.tr_hb_mx_size(l, c.local());
    let mut tot = mxmb;
    if do_post {
        tot += mxmb;
        tot += tr_emit_mx_mb(c, b, l);
    }
    tot += tr_shadow_mx_mb(c, b);
    tot
}

/// `pli_align_hit()` in truncated pass `p` for a hit `start..=stop` of `dsq` (residue p is
/// `dsq[p-1]`) found in mode `mode` with bands `scan_bands` (those of the envelope the hit
/// came from, which this does not change): the optimally accurate alignment with posteriors,
/// or CYK if that is too big for `mxsize` megabytes. The score is before null3. Returns the
/// alignment and its mode (`cm_TrAlignHB()`'s `ret_mode`).
pub fn tr_align_hit(
    c: &Configured,
    trp: &TrPenalties,
    scan_bands: &Bands,
    dsq: &[u8],
    start: i64,
    stop: i64,
    mode: u8,
    p: usize,
    mxsize: f32,
    work: &mut TrAlignWork,
) -> Result<(HbAlignment, u8), AlignTooBig> {
    let mut b = scan_bands.clone();
    b.shift_tr(&c.cm.sttype, start, stop, true);
    let sub = &dsq[(start - 1) as usize..stop as usize];
    let l = sub.len();
    let pty = trp.for_pass(p, c.local());
    let mb = tr_align_size_needed(c, &b, l, true);
    if mb <= mxsize {
        return Ok(tr_align_hb(c, pty, &b, sub, mode, true, mb, work));
    }
    let mx2 = 2.0 * mxsize;
    let mb = tr_align_size_needed(c, &b, l, false);
    if mb <= mx2 {
        return Ok(tr_align_hb(c, pty, &b, sub, mode, false, mb, work));
    }
    Err(AlignTooBig { mb })
}

/// `cm_TrAlignHB()` of `dsq` (all of it: residue p is `dsq[p-1]`) in mode `preset_mode`
/// (`trmode::UNKNOWN` for any) with truncation penalties `pty` (per state, for the pass)
/// and bands `b` in its coordinates: optimal accuracy with posteriors (`optacc`) or CYK.
/// `mb` is reported back. Returns the alignment and its mode.
pub fn tr_align_hb(
    c: &Configured,
    pty: &[f32],
    b: &Bands,
    dsq: &[u8],
    preset_mode: u8,
    optacc: bool,
    mb: f32,
    work: &mut TrAlignWork,
) -> (HbAlignment, u8) {
    let l = dsq.len();
    if optacc {
        let (_, mode, sc) =
            tr_fill::<true>(c, pty, b, dsq, preset_mode, &mut work.mx, &mut work.sh);
        tr_outside_align(c, pty, b, dsq, mode, &mut work.omx, &work.mx);
        tr_posterior(c, b, l, mode, &work.mx, &mut work.omx);
        tr_emitter_posterior(c, b, l, mode, &work.omx, &mut work.emit);
        let bb = tr_optacc_align(c, pty, b, l, mode, work);
        let tr = tr_trace(c, b, l, true, mode, bb, &work.mx, &work.sh);
        let (ppstr, avgpp) = tr_postcode(c, b, l, &work.emit, &tr);
        let a = HbAlignment {
            tr,
            sc,
            avgpp,
            ppstr: Some(ppstr),
            optacc: true,
            mb,
        };
        (a, mode)
    } else {
        let (bb, mode, sc) =
            tr_fill::<false>(c, pty, b, dsq, preset_mode, &mut work.mx, &mut work.sh);
        let tr = tr_trace(c, b, l, false, mode, bb, &work.mx, &work.sh);
        let a = HbAlignment {
            tr,
            sc,
            avgpp: 0.0,
            ppstr: None,
            optacc: false,
            mb,
        };
        (a, mode)
    }
}

/// L's offsets in the root's bands.
fn root_cell(b: &Bands, l: usize) -> (i32, i32) {
    let li = l as i32;
    assert!(
        b.jmin[0] <= li && b.jmax[0] >= li,
        "truncated HB alignment: L ({li}) is outside ROOT_S's j band"
    );
    let jp0 = li - b.jmin[0];
    assert!(
        b.hdmin[0][jp0 as usize] <= li && b.hdmax[0][jp0 as usize] >= li,
        "truncated HB alignment: L ({li}) is outside ROOT_S's d band"
    );
    (jp0, li - b.hdmin[0][jp0 as usize])
}

/// The contract checks of the alignment functions on `preset_mode`.
fn check_preset_mode(b: &Bands, preset_mode: u8) {
    let ok = match preset_mode {
        trmode::J => b.jvalid[0],
        trmode::L => b.lvalid[0],
        trmode::R => b.rvalid[0],
        trmode::T => b.tvalid[0],
        _ => b.jvalid[0] || b.lvalid[0] || b.rvalid[0] || b.tvalid[0],
    };
    assert!(
        ok,
        "truncated HB alignment: mode {preset_mode} is not allowed for state 0"
    );
}

/// `ESL_MAX(x, IMPOSSIBLE)`.
#[inline(always)]
fn floor_imp(x: f32) -> f32 {
    if x > IMPOSSIBLE { x } else { IMPOSSIBLE }
}

/// `cm_TrCYKInsideAlignHB()` (`INS` false) and `cm_TrInsideAlignHB()` (`INS` true): the
/// TrCYK or TrInside matrices in `mx` (and for TrCYK the shadows in `sh`, grown here); returns
/// the truncated begin state of the best TrCYK parse (0 for Inside), the mode (`preset_mode`
/// if known, else the best one) and the score. The two differ only in summing (`FLogsum`)
/// instead of maximising, and in two clamps to IMPOSSIBLE that cannot change a TrCYK value.
fn tr_fill<const INS: bool>(
    c: &Configured,
    pty: &[f32],
    b: &Bands,
    dsq: &[u8],
    preset_mode: u8,
    mx: &mut TrHbMx,
    sh: &mut TrHbShadow,
) -> (usize, u8, f32) {
    let cm = &c.cm;
    let m = cm.m;
    let l = dsq.len();
    let li = l as i32;
    let (fill_l, fill_r, fill_t) = fill_from_mode(preset_mode);
    let (jmin, jmax, hdmin, hdmax) = (&b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    let (jvalid, lvalid, rvalid, tvalid) = (&b.jvalid, &b.lvalid, &b.rvalid, &b.tvalid);
    check_preset_mode(b, preset_mode);
    let (jp0, lp0) = root_cell(b, l);
    mx.grow(b, l, c.local());
    if !INS {
        sh.grow(c, b, mx);
    }
    let lt = flogsum_table();
    let el_sc: Vec<f32> = (0..=l).map(|d| c.el_selfsc * d as f32).collect();
    let res = |p: i32| dsq[(p - 1) as usize] as usize;
    let TrHbMx {
        dp: a, start, rel, ..
    } = mx;
    let TrHbShadow {
        ysh,
        ksh,
        kmode,
        kstart,
    } = sh;
    let ix = |k: usize, v: usize, jp: i32, dp: i32| start[k][v] + rel[v][jp as usize] + dp as usize;
    let kx =
        |k: usize, v: usize, jp: i32, dp: i32| kstart[k][v] + rel[v][jp as usize] + dp as usize;
    let el = |k: usize, j: i32, d: i32| start[k][m] + (j * (j + 1) / 2) as usize + d as usize;
    let hn = |v: usize, jp: i32| hdmin[v][jp as usize];
    let hx = |v: usize, jp: i32| hdmax[v][jp as usize];

    if c.local() {
        for (k, f) in [(DJ, true), (DL, fill_l), (DR, fill_r)] {
            let valid = [jvalid, lvalid, rvalid][k];
            if f && valid[m] {
                for j in 0..=li {
                    for d in 0..=j {
                        let x = el(k, j, d);
                        a[k][x] = el_sc[d as usize];
                    }
                }
            }
        }
    }
    let (mut jb, mut lb, mut rb, mut tb) = (0usize, 0usize, 0usize, 0usize);
    let mut yvalid: Vec<usize> = Vec::with_capacity(8);
    for v in (1..m).rev() {
        let t = cm.sttype[v];
        let esc = &c.oesc[v];
        let tsc = &c.tsc[v];
        let lmesc = &c.lmesc[v];
        let rmesc = &c.rmesc[v];
        let sd = state_delta(t) as i32;
        let sdl = state_left_delta(t) as i32;
        let sdr = state_right_delta(t) as i32;
        let cf = cm.cfirst[v] as usize;
        let cn = cm.cnum[v] as usize;
        let do_j = jvalid[v];
        let do_l = lvalid[v] && fill_l;
        let do_r = rvalid[v] && fill_r;
        let do_t = tvalid[v] && fill_t;
        if not_impossible(c.endsc[v]) {
            for (k, delta, doit) in [
                (DJ, sd, do_j && jvalid[m]),
                (DL, sdl, do_l && lvalid[m]),
                (DR, sdr, do_r && rvalid[m]),
            ] {
                if !doit {
                    continue;
                }
                for j in jmin[v]..=jmax[v] {
                    let jp = j - jmin[v];
                    let (mut d, mut dp) = if hn(v, jp) >= delta {
                        (hn(v, jp), 0)
                    } else {
                        (delta, delta - hn(v, jp))
                    };
                    while d <= hx(v, jp) {
                        let x = ix(k, v, jp, dp);
                        a[k][x] = a[k][el(k, j, d - delta)] + c.endsc[v];
                        d += 1;
                        dp += 1;
                    }
                }
            }
        }
        if t == st::E {
            for j in jmin[v]..=jmax[v] {
                let jp = j - jmin[v];
                for (k, f) in [(DJ, do_j), (DL, do_l), (DR, do_r)] {
                    if f {
                        let x = ix(k, v, jp, 0);
                        a[k][x] = 0.0;
                    }
                }
            }
        } else if t == st::IL || t == st::ML {
            if !state_is_detached(cm, v) {
                for j in jmin[v]..=jmax[v] {
                    let jpv = j - jmin[v];
                    yvalid.clear();
                    let j_sdr = j - sdr;
                    for yo in 0..cn {
                        let y = cf + yo;
                        if j_sdr >= jmin[y] && j_sdr <= jmax[y] {
                            yvalid.push(yo);
                        }
                    }
                    for d in hn(v, jpv)..=hx(v, jpv) {
                        let i = j - d + 1;
                        let dpv = d - hn(v, jpv);
                        if do_j || do_l {
                            let cj = if do_j { ix(DJ, v, jpv, dpv) } else { 0 };
                            let cl = if do_l { ix(DL, v, jpv, dpv) } else { 0 };
                            for &yo in &yvalid {
                                let y = cf + yo;
                                let do_j_y = jvalid[y];
                                let do_l_y = lvalid[y] && fill_l;
                                if do_j_y || do_l_y {
                                    let jpy = j - jmin[y] - sdr;
                                    if d - sd >= hn(y, jpy) && d - sd <= hx(y, jpy) {
                                        let dpy = d - sd - hn(y, jpy);
                                        if do_j && do_j_y {
                                            let sc = a[DJ][ix(DJ, y, jpy, dpy)] + tsc[yo];
                                            if INS {
                                                a[DJ][cj] = logsum2_t(lt, a[DJ][cj], sc);
                                            } else if sc > a[DJ][cj] {
                                                a[DJ][cj] = sc;
                                                ysh[DJ][cj] = yo as u8 + J_OFFSET;
                                            }
                                        }
                                        if do_l && do_l_y {
                                            let sc = a[DL][ix(DL, y, jpy, dpy)] + tsc[yo];
                                            if INS {
                                                a[DL][cl] = logsum2_t(lt, a[DL][cl], sc);
                                            } else if sc > a[DL][cl] {
                                                a[DL][cl] = sc;
                                                ysh[DL][cl] = yo as u8 + L_OFFSET;
                                            }
                                        }
                                    }
                                }
                            }
                            if do_j {
                                a[DJ][cj] += esc[res(i)];
                                a[DJ][cj] = floor_imp(a[DJ][cj]);
                            }
                            if do_l {
                                if d >= 2 {
                                    a[DL][cl] += esc[res(i)];
                                } else {
                                    a[DL][cl] = esc[res(i)];
                                    if !INS {
                                        ysh[DL][cl] = USED_TRUNC_END;
                                    }
                                }
                                a[DL][cl] = floor_imp(a[DL][cl]);
                            }
                        }
                        if do_r {
                            let cr = ix(DR, v, jpv, dpv);
                            for &yo in &yvalid {
                                let y = cf + yo;
                                let do_r_y = rvalid[y] && fill_r;
                                let do_j_y = jvalid[y];
                                if (do_j_y || do_r_y) && y != v {
                                    let jpy = j - jmin[y] - sdr;
                                    if d >= hn(y, jpy) && d <= hx(y, jpy) {
                                        let dpy = d - hn(y, jpy);
                                        if do_j_y {
                                            let sc = a[DJ][ix(DJ, y, jpy, dpy)] + tsc[yo];
                                            if INS {
                                                a[DR][cr] = logsum2_t(lt, a[DR][cr], sc);
                                            } else if sc > a[DR][cr] {
                                                a[DR][cr] = sc;
                                                ysh[DR][cr] = yo as u8 + J_OFFSET;
                                            }
                                        }
                                        if do_r_y {
                                            let sc = a[DR][ix(DR, y, jpy, dpy)] + tsc[yo];
                                            if INS {
                                                a[DR][cr] = logsum2_t(lt, a[DR][cr], sc);
                                            } else if sc > a[DR][cr] {
                                                a[DR][cr] = sc;
                                                ysh[DR][cr] = yo as u8 + R_OFFSET;
                                            }
                                        }
                                    }
                                }
                            }
                            a[DR][cr] = floor_imp(a[DR][cr]);
                        }
                    }
                }
            }
        } else if t == st::IR || t == st::MR {
            if !state_is_detached(cm, v) {
                if do_j || do_r {
                    for j in jmin[v]..=jmax[v] {
                        let jpv = j - jmin[v];
                        yvalid.clear();
                        let j_sdr = j - sdr;
                        for yo in 0..cn {
                            let y = cf + yo;
                            if j_sdr >= jmin[y] && j_sdr <= jmax[y] {
                                yvalid.push(yo);
                            }
                        }
                        for d in hn(v, jpv)..=hx(v, jpv) {
                            let dpv = d - hn(v, jpv);
                            let cj = if do_j { ix(DJ, v, jpv, dpv) } else { 0 };
                            let cr = if do_r { ix(DR, v, jpv, dpv) } else { 0 };
                            for &yo in &yvalid {
                                let y = cf + yo;
                                let do_j_y = jvalid[y];
                                let do_r_y = rvalid[y] && fill_r;
                                if do_j_y || do_r_y {
                                    let jpy = j - jmin[y] - sdr;
                                    if d - sd >= hn(y, jpy) && d - sd <= hx(y, jpy) {
                                        let dpy = d - sd - hn(y, jpy);
                                        if do_j && do_j_y {
                                            let sc = a[DJ][ix(DJ, y, jpy, dpy)] + tsc[yo];
                                            if INS {
                                                a[DJ][cj] = logsum2_t(lt, a[DJ][cj], sc);
                                            } else if sc > a[DJ][cj] {
                                                a[DJ][cj] = sc;
                                                ysh[DJ][cj] = yo as u8 + J_OFFSET;
                                            }
                                        }
                                        if do_r && do_r_y {
                                            let sc = a[DR][ix(DR, y, jpy, dpy)] + tsc[yo];
                                            if INS {
                                                a[DR][cr] = logsum2_t(lt, a[DR][cr], sc);
                                            } else if sc > a[DR][cr] {
                                                a[DR][cr] = sc;
                                                ysh[DR][cr] = yo as u8 + R_OFFSET;
                                            }
                                        }
                                    }
                                }
                            }
                            if do_j {
                                a[DJ][cj] += esc[res(j)];
                                a[DJ][cj] = floor_imp(a[DJ][cj]);
                            }
                            if do_r {
                                if d >= 2 {
                                    a[DR][cr] += esc[res(j)];
                                } else {
                                    a[DR][cr] = esc[res(j)];
                                    if !INS {
                                        ysh[DR][cr] = USED_TRUNC_END;
                                    }
                                }
                                a[DR][cr] = floor_imp(a[DR][cr]);
                            }
                        }
                    }
                }
                if do_l {
                    for j in jmin[v]..=jmax[v] {
                        let jpv = j - jmin[v];
                        yvalid.clear();
                        for yo in 0..cn {
                            let y = cf + yo;
                            if j >= jmin[y] && j <= jmax[y] {
                                yvalid.push(yo);
                            }
                        }
                        for d in hn(v, jpv)..=hx(v, jpv) {
                            let dpv = d - hn(v, jpv);
                            let cl = ix(DL, v, jpv, dpv);
                            for &yo in &yvalid {
                                let y = cf + yo;
                                let do_l_y = lvalid[y] && fill_l;
                                let do_j_y = jvalid[y];
                                if (do_j_y || do_l_y) && y != v {
                                    let jpy = j - jmin[y];
                                    if d >= hn(y, jpy) && d <= hx(y, jpy) {
                                        let dpy = d - hn(y, jpy);
                                        if do_j_y {
                                            let sc = a[DJ][ix(DJ, y, jpy, dpy)] + tsc[yo];
                                            if INS {
                                                a[DL][cl] = logsum2_t(lt, a[DL][cl], sc);
                                            } else if sc > a[DL][cl] {
                                                a[DL][cl] = sc;
                                                ysh[DL][cl] = yo as u8 + J_OFFSET;
                                            }
                                        }
                                        if do_l_y {
                                            let sc = a[DL][ix(DL, y, jpy, dpy)] + tsc[yo];
                                            if INS {
                                                a[DL][cl] = logsum2_t(lt, a[DL][cl], sc);
                                            } else if sc > a[DL][cl] {
                                                a[DL][cl] = sc;
                                                ysh[DL][cl] = yo as u8 + L_OFFSET;
                                            }
                                        }
                                    }
                                }
                            }
                            a[DL][cl] = floor_imp(a[DL][cl]);
                        }
                    }
                }
            }
        } else if t == st::MP {
            for y in cf..cf + cn {
                let do_j_y = jvalid[y];
                let do_l_y = lvalid[y] && fill_l;
                let do_r_y = rvalid[y] && fill_r;
                let yo = y - cf;
                let ts = tsc[yo];
                let jn = jmin[v].max(jmin[y] + sdr);
                let jx = jmax[v].min(jmax[y] + sdr);
                if (do_j && do_j_y) || (do_r && (do_j_y || do_r_y)) {
                    let mut jpy = jn - jmin[y] - sdr;
                    for jpv in (jn - jmin[v])..=(jx - jmin[v]) {
                        if do_j && do_j_y {
                            let dn = hn(v, jpv).max(hn(y, jpy) + sd);
                            let dx = hx(v, jpv).min(hx(y, jpy) + sd);
                            let mut dpy = dn - hn(y, jpy) - sd;
                            for dpv in (dn - hn(v, jpv))..=(dx - hn(v, jpv)) {
                                let sc = a[DJ][ix(DJ, y, jpy, dpy)] + ts;
                                let cj = ix(DJ, v, jpv, dpv);
                                if INS {
                                    a[DJ][cj] = logsum2_t(lt, a[DJ][cj], sc);
                                } else if sc > a[DJ][cj] {
                                    a[DJ][cj] = sc;
                                    ysh[DJ][cj] = yo as u8 + J_OFFSET;
                                }
                                dpy += 1;
                            }
                        }
                        if do_r && (do_r_y || do_j_y) {
                            let dn = hn(v, jpv).max(hn(y, jpy) + sdr);
                            let dx = hx(v, jpv).min(hx(y, jpy) + sdr);
                            let mut dpy = dn - hn(y, jpy) - sdr;
                            for dpv in (dn - hn(v, jpv))..=(dx - hn(v, jpv)) {
                                let cr = ix(DR, v, jpv, dpv);
                                if do_j_y {
                                    let sc = a[DJ][ix(DJ, y, jpy, dpy)] + ts;
                                    if INS {
                                        a[DR][cr] = logsum2_t(lt, a[DR][cr], sc);
                                    } else if sc > a[DR][cr] {
                                        a[DR][cr] = sc;
                                        ysh[DR][cr] = yo as u8 + J_OFFSET;
                                    }
                                }
                                if do_r_y {
                                    let sc = a[DR][ix(DR, y, jpy, dpy)] + ts;
                                    if INS {
                                        a[DR][cr] = logsum2_t(lt, a[DR][cr], sc);
                                    } else if sc > a[DR][cr] {
                                        a[DR][cr] = sc;
                                        ysh[DR][cr] = yo as u8 + R_OFFSET;
                                    }
                                }
                                dpy += 1;
                            }
                        }
                        jpy += 1;
                    }
                }
                if do_l && (do_l_y || do_j_y) {
                    let jn = jmin[v].max(jmin[y]);
                    let jx = jmax[v].min(jmax[y]);
                    let mut jpy = jn - jmin[y];
                    for jpv in (jn - jmin[v])..=(jx - jmin[v]) {
                        let dn = hn(v, jpv).max(hn(y, jpy) + sdl);
                        let dx = hx(v, jpv).min(hx(y, jpy) + sdl);
                        let mut dpy = dn - hn(y, jpy) - sdl;
                        for dpv in (dn - hn(v, jpv))..=(dx - hn(v, jpv)) {
                            let cl = ix(DL, v, jpv, dpv);
                            if do_j_y {
                                let sc = a[DJ][ix(DJ, y, jpy, dpy)] + ts;
                                if INS {
                                    a[DL][cl] = logsum2_t(lt, a[DL][cl], sc);
                                } else if sc > a[DL][cl] {
                                    a[DL][cl] = sc;
                                    ysh[DL][cl] = yo as u8 + J_OFFSET;
                                }
                            }
                            if do_l_y {
                                let sc = a[DL][ix(DL, y, jpy, dpy)] + ts;
                                if INS {
                                    a[DL][cl] = logsum2_t(lt, a[DL][cl], sc);
                                } else if sc > a[DL][cl] {
                                    a[DL][cl] = sc;
                                    ysh[DL][cl] = yo as u8 + L_OFFSET;
                                }
                            }
                            dpy += 1;
                        }
                        jpy += 1;
                    }
                }
            }
            for j in jmin[v]..=jmax[v] {
                let jpv = j - jmin[v];
                let mut i = j - hn(v, jpv) + 1;
                for d in hn(v, jpv)..=hx(v, jpv) {
                    let dpv = d - hn(v, jpv);
                    if d >= 2 {
                        if do_j {
                            let x = ix(DJ, v, jpv, dpv);
                            a[DJ][x] += esc[res(i) * KP + res(j)];
                        }
                        if do_l {
                            let x = ix(DL, v, jpv, dpv);
                            a[DL][x] += lmesc[res(i)];
                        }
                        if do_r {
                            let x = ix(DR, v, jpv, dpv);
                            a[DR][x] += rmesc[res(j)];
                        }
                    } else {
                        if do_j {
                            let x = ix(DJ, v, jpv, dpv);
                            a[DJ][x] = IMPOSSIBLE;
                        }
                        if do_l {
                            let x = ix(DL, v, jpv, dpv);
                            a[DL][x] = lmesc[res(i)];
                            if !INS {
                                ysh[DL][x] = USED_TRUNC_END;
                            }
                        }
                        if do_r {
                            let x = ix(DR, v, jpv, dpv);
                            a[DR][x] = rmesc[res(j)];
                            if !INS {
                                ysh[DR][x] = USED_TRUNC_END;
                            }
                        }
                    }
                    i -= 1;
                }
            }
            for j in jmin[v]..=jmax[v] {
                let jpv = j - jmin[v];
                for dpv in 0..=(hx(v, jpv) - hn(v, jpv)) {
                    for (k, f) in [(DJ, do_j), (DL, do_l), (DR, do_r)] {
                        if f {
                            let x = ix(k, v, jpv, dpv);
                            a[k][x] = floor_imp(a[k][x]);
                        }
                    }
                }
            }
        } else if t != st::B {
            // D and S states
            for y in cf..cf + cn {
                let do_j_y = jvalid[y];
                let do_l_y = lvalid[y] && fill_l;
                let do_r_y = rvalid[y] && fill_r;
                let yo = y - cf;
                let ts = tsc[yo];
                if (do_j && do_j_y) || (do_l && do_l_y) || (do_r && do_r_y) {
                    let jn = jmin[v].max(jmin[y] + sdr);
                    let jx = jmax[v].min(jmax[y] + sdr);
                    let mut jpy = jn - jmin[y] - sdr;
                    for jpv in (jn - jmin[v])..=(jx - jmin[v]) {
                        let dn = hn(v, jpv).max(hn(y, jpy) + sd);
                        let dx = hx(v, jpv).min(hx(y, jpy) + sd);
                        let dpn = dn - hn(v, jpv);
                        let mut dpy = dn - hn(y, jpy) - sd;
                        for dpv in dpn..=(dx - hn(v, jpv)) {
                            for (k, f) in [
                                (DJ, do_j && do_j_y),
                                (DL, do_l && do_l_y),
                                (DR, do_r && do_r_y),
                            ] {
                                if f {
                                    let sc = a[k][ix(k, y, jpy, dpy)] + ts;
                                    let x = ix(k, v, jpv, dpv);
                                    if INS {
                                        a[k][x] = logsum2_t(lt, a[k][x], sc);
                                    } else if sc > a[k][x] {
                                        a[k][x] = sc;
                                        ysh[k][x] = yo as u8 + [J_OFFSET, L_OFFSET, R_OFFSET][k];
                                    }
                                }
                            }
                            if dpv == dpn && dn == 0 {
                                for (k, f) in [(DL, do_l), (DR, do_r)] {
                                    if f {
                                        let x = ix(k, v, jpv, dpv);
                                        a[k][x] = IMPOSSIBLE;
                                        if t == st::S {
                                            if !INS {
                                                ysh[k][x] = USED_TRUNC_END;
                                            }
                                        }
                                    }
                                }
                            }
                            dpy += 1;
                        }
                        jpy += 1;
                    }
                }
            }
        } else {
            // B state
            let y = cf;
            let z = cn;
            let do_j_y = jvalid[y];
            let do_l_y = lvalid[y] && fill_l;
            let do_r_y = rvalid[y] && fill_r;
            let do_j_z = jvalid[z];
            let do_l_z = lvalid[z] && fill_l;
            let do_r_z = rvalid[z] && fill_r;
            let jn = jmin[v].max(jmin[z]);
            let jx = jmax[v].min(jmax[z]);
            for j in jn..=jx {
                let jpv = j - jmin[v];
                let jpy = j - jmin[y];
                let jpz = j - jmin[z];
                let kn = (j - jmax[y]).max(hn(z, jpz)).max(0);
                let kxx = jpy.min(hx(z, jpz));
                for d in hn(v, jpv)..=hx(v, jpv) {
                    let dpv = d - hn(v, jpv);
                    for k in kn..=kxx {
                        let yr = jpy - k;
                        if k >= d - hx(y, yr) && k <= d - hn(y, yr) {
                            let kpz = k - hn(z, jpz);
                            let dpy = d - hn(y, yr) - k;
                            if do_j && do_j_y && do_j_z {
                                let sc = a[DJ][ix(DJ, y, yr, dpy)] + a[DJ][ix(DJ, z, jpz, kpz)];
                                let x = ix(DJ, v, jpv, dpv);
                                if INS {
                                    a[DJ][x] = logsum2_t(lt, a[DJ][x], sc);
                                } else if sc > a[DJ][x] {
                                    a[DJ][x] = sc;
                                    ksh[DJ][kx(DJ, v, jpv, dpv)] = k;
                                }
                            }
                            if do_l && do_j_y && do_l_z {
                                let sc = a[DJ][ix(DJ, y, yr, dpy)] + a[DL][ix(DL, z, jpz, kpz)];
                                let x = ix(DL, v, jpv, dpv);
                                if INS {
                                    a[DL][x] = logsum2_t(lt, a[DL][x], sc);
                                } else if sc > a[DL][x] {
                                    a[DL][x] = sc;
                                    let q = kx(DL, v, jpv, dpv);
                                    ksh[DL][q] = k;
                                    kmode[0][q] = trmode::J;
                                }
                            }
                            if do_r && do_r_y && do_j_z {
                                let sc = a[DR][ix(DR, y, yr, dpy)] + a[DJ][ix(DJ, z, jpz, kpz)];
                                let x = ix(DR, v, jpv, dpv);
                                if INS {
                                    a[DR][x] = logsum2_t(lt, a[DR][x], sc);
                                } else if sc > a[DR][x] {
                                    a[DR][x] = sc;
                                    let q = kx(DR, v, jpv, dpv);
                                    ksh[DR][q] = k;
                                    kmode[1][q] = trmode::J;
                                }
                            }
                            if k != 0 && k != d && do_t && do_r_y && do_l_z {
                                let sc = a[DR][ix(DR, y, yr, dpy)] + a[DL][ix(DL, z, jpz, kpz)];
                                let x = ix(DT, v, jpv, dpv);
                                if INS {
                                    a[DT][x] = logsum2_t(lt, a[DT][x], sc);
                                } else if sc > a[DT][x] {
                                    a[DT][x] = sc;
                                    ksh[DT][kx(DT, v, jpv, dpv)] = k;
                                }
                            }
                        }
                    }
                }
            }
            if do_l && (do_j_y || do_l_y) {
                let jn = jmin[v].max(jmin[y]);
                let jx = jmax[v].min(jmax[y]);
                for j in jn..=jx {
                    let jpv = j - jmin[v];
                    let jpy = j - jmin[y];
                    let dn = hn(v, jpv).max(hn(y, jpy));
                    let dx = hx(v, jpv).min(hx(y, jpy));
                    for d in dn..=dx {
                        let dpv = d - hn(v, jpv);
                        let dpy = d - hn(y, jpy);
                        let x = ix(DL, v, jpv, dpv);
                        let q = if INS { 0 } else { kx(DL, v, jpv, dpv) };
                        if do_j_y {
                            let sc = a[DJ][ix(DJ, y, jpy, dpy)];
                            if INS {
                                a[DL][x] = logsum2_t(lt, a[DL][x], sc);
                            } else if sc > a[DL][x] {
                                a[DL][x] = sc;
                                ksh[DL][q] = 0;
                                kmode[0][q] = trmode::J;
                            }
                        }
                        if do_l_y {
                            let sc = a[DL][ix(DL, y, jpy, dpy)];
                            if INS {
                                a[DL][x] = logsum2_t(lt, a[DL][x], sc);
                            } else if sc > a[DL][x] {
                                a[DL][x] = sc;
                                ksh[DL][q] = 0;
                                kmode[0][q] = trmode::L;
                            }
                        }
                    }
                }
            }
            if do_r && (do_j_z || do_r_z) {
                let jn = jmin[v].max(jmin[z]);
                let jx = jmax[v].min(jmax[z]);
                for j in jn..=jx {
                    let jpv = j - jmin[v];
                    let jpz = j - jmin[z];
                    let dn = hn(v, jpv).max(hn(z, jpz));
                    let dx = hx(v, jpv).min(hx(z, jpz));
                    for d in dn..=dx {
                        let dpv = d - hn(v, jpv);
                        let dpz = d - hn(z, jpz);
                        let x = ix(DR, v, jpv, dpv);
                        let q = if INS { 0 } else { kx(DR, v, jpv, dpv) };
                        if do_j_z {
                            let sc = a[DJ][ix(DJ, z, jpz, dpz)];
                            if INS {
                                a[DR][x] = logsum2_t(lt, a[DR][x], sc);
                            } else if sc > a[DR][x] {
                                a[DR][x] = sc;
                                ksh[DR][q] = d;
                                kmode[1][q] = trmode::J;
                            }
                        }
                        if do_r_z {
                            let sc = a[DR][ix(DR, z, jpz, dpz)];
                            if INS {
                                a[DR][x] = logsum2_t(lt, a[DR][x], sc);
                            } else if sc > a[DR][x] {
                                a[DR][x] = sc;
                                ksh[DR][q] = d;
                                kmode[1][q] = trmode::R;
                            }
                        }
                    }
                }
            }
        }

        // the root's truncated begin into v, for the whole sequence
        if li >= jmin[v] && li <= jmax[v] {
            let jpv = li - jmin[v];
            let lp = li - hn(v, jpv);
            if li >= hn(v, jpv) && li <= hx(v, jpv) {
                let trpenalty = pty[v];
                if not_impossible(trpenalty) {
                    for (k, f, bk) in [
                        (DJ, do_j && jvalid[0], &mut jb),
                        (DL, do_l && lvalid[0], &mut lb),
                        (DR, do_r && rvalid[0], &mut rb),
                        (DT, do_t && tvalid[0], &mut tb),
                    ] {
                        if f {
                            let sc = a[k][ix(k, v, jpv, lp)] + trpenalty;
                            let r = ix(k, 0, jp0, lp0);
                            if INS {
                                a[k][r] = logsum2_t(lt, a[k][r], sc);
                            } else if sc > a[k][r] {
                                a[k][r] = sc;
                                *bk = v;
                            }
                        }
                    }
                }
            }
        }
    }
    if !INS {
        if jvalid[0] {
            ysh[DJ][ix(DJ, 0, jp0, lp0)] = USED_TRUNC_BEGIN;
        }
        if fill_l && lvalid[0] {
            ysh[DL][ix(DL, 0, jp0, lp0)] = USED_TRUNC_BEGIN;
        }
        if fill_r && rvalid[0] {
            ysh[DR][ix(DR, 0, jp0, lp0)] = USED_TRUNC_BEGIN;
        }
    }
    let root = |k: usize| a[k][ix(k, 0, jp0, lp0)];
    let (sc, mode, bb) = match preset_mode {
        trmode::J => (root(DJ), trmode::J, jb),
        trmode::L => (root(DL), trmode::L, lb),
        trmode::R => (root(DR), trmode::R, rb),
        trmode::T => (root(DT), trmode::T, tb),
        _ => {
            let mut best = (IMPOSSIBLE, trmode::UNKNOWN, 0usize);
            if jvalid[0] && root(DJ) > best.0 {
                best = (root(DJ), trmode::J, jb);
            }
            if fill_l && lvalid[0] && root(DL) > best.0 {
                best = (root(DL), trmode::L, lb);
            }
            if fill_r && rvalid[0] && root(DR) > best.0 {
                best = (root(DR), trmode::R, rb);
            }
            if fill_t && tvalid[0] && root(DT) > best.0 {
                best = (root(DT), trmode::T, tb);
            }
            best
        }
    };
    assert!(
        mode != trmode::UNKNOWN,
        "cm_TrCYKInsideAlignHB()/cm_TrInsideAlignHB(): no valid parsetree found"
    );
    (bb, mode, sc)
}

/// `cm_tr_alignT_hb()`: the parse tree from the shadows of [`tr_cyk_align`] or
/// [`tr_optacc_align`] (`optacc`), in mode `mode` with truncated begin `bb`.
fn tr_trace(
    c: &Configured,
    b: &Bands,
    l: usize,
    optacc: bool,
    mode0: u8,
    bb: usize,
    mx: &TrHbMx,
    sh: &TrHbShadow,
) -> Parsetree {
    let cm = &c.cm;
    let m = cm.m;
    let li = l as i32;
    let (jmin, jmax, hdmin, hdmax) = (&b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    root_cell(b, l);
    let mut tr = Parsetree::default();
    tr.insert_with_mode(-1, LEFT, 1, li, 0, mode0);
    let mut pda_i: Vec<i32> = Vec::new();
    let mut pda_c: Vec<u8> = Vec::new();
    let mut v = 0usize;
    let mut i = 1i32;
    let mut j = li;
    let mut d = li;
    let mut mode = mode0;
    let mut jp = 0i32;
    let mut dp = 0i32;
    let mut allow_s_trunc_end = false;
    let mut allow_s_local_end = false;
    loop {
        let is_el = v == m;
        let t = if is_el { st::EL } else { cm.sttype[v] };
        if !is_el
            && (cm.stid[v] == sid::BEGL_S || cm.stid[v] == sid::BEGR_S)
            && d == 0
            && ((mode == trmode::J && !b.jvalid[v])
                || (mode == trmode::L && !b.lvalid[v])
                || (mode == trmode::R && !b.rvalid[v])
                || (j < jmin[v] || j > jmax[v])
                || (d < hdmin[v][(j - jmin[v]) as usize] || d > hdmax[v][(j - jmin[v]) as usize]))
        {
            if (cm.stid[v] == sid::BEGL_S && mode == trmode::R)
                || (cm.stid[v] == sid::BEGR_S && mode == trmode::L)
            {
                allow_s_trunc_end = true;
                allow_s_local_end = false;
            } else if optacc {
                allow_s_local_end = true;
                allow_s_trunc_end = false;
            }
        } else if !is_el {
            assert!(
                j >= jmin[v] && j <= jmax[v],
                "truncated traceback left v's j band"
            );
            jp = j - jmin[v];
            assert!(
                d >= hdmin[v][jp as usize] && d <= hdmax[v][jp as usize],
                "truncated traceback left v's d band"
            );
            dp = d - hdmin[v][jp as usize];
            allow_s_trunc_end = false;
            allow_s_local_end = false;
        }
        if t == st::B {
            let kk = deck(mode);
            let q = sh.kstart[kk][v] + mx.rel[v][jp as usize] + dp as usize;
            let k = sh.ksh[kk][q];
            let prvmode = mode;
            let rmode = match mode {
                trmode::J => trmode::J,
                trmode::L => trmode::L,
                trmode::R => sh.kmode[1][q],
                _ => trmode::L,
            };
            pda_c.push(rmode);
            pda_i.push(j);
            pda_i.push(k);
            pda_i.push(tr.n() as i32 - 1);
            mode = match prvmode {
                trmode::J => trmode::J,
                trmode::L => sh.kmode[0][q],
                _ => trmode::R,
            };
            j -= k;
            d -= k;
            i = j - d + 1;
            let y = cm.cfirst[v] as usize;
            tr.insert_with_mode(tr.n() as i32 - 1, LEFT, i, j, y as i32, mode);
            v = y;
        } else if t == st::E || t == st::EL {
            let Some(bifparent) = pda_i.pop() else { break };
            d = pda_i.pop().unwrap();
            j = pda_i.pop().unwrap();
            mode = pda_c.pop().unwrap();
            let bv = tr.state[bifparent as usize] as usize;
            let y = cm.cnum[bv] as usize;
            i = j - d + 1;
            tr.insert_with_mode(bifparent, RIGHT, i, j, y as i32, mode);
            v = y;
        } else {
            let mut yoffset = if allow_s_trunc_end {
                USED_TRUNC_END
            } else if allow_s_local_end {
                USED_EL
            } else {
                match mode {
                    trmode::J | trmode::L | trmode::R => {
                        let k = deck(mode);
                        sh.ysh[k][mx.at(k, v, jp, dp)]
                    }
                    trmode::T => {
                        assert!(v == 0, "truncation mode T for non B, not ROOT_S state");
                        USED_TRUNC_BEGIN
                    }
                    _ => panic!("bogus truncation mode {mode}"),
                }
            };
            let mut nxtmode = mode;
            if yoffset == USED_TRUNC_BEGIN || yoffset == USED_TRUNC_END || yoffset == USED_EL {
            } else if yoffset >= R_OFFSET {
                nxtmode = trmode::R;
                yoffset -= R_OFFSET;
            } else if yoffset >= L_OFFSET {
                nxtmode = trmode::L;
                yoffset -= L_OFFSET;
            } else {
                nxtmode = trmode::J;
                yoffset -= J_OFFSET;
            }
            let jm = mode == trmode::J;
            let lm = mode == trmode::L && d > 0;
            let rm = mode == trmode::R && d > 0;
            match t {
                st::D | st::S => {}
                st::MP => {
                    if jm || lm {
                        i += 1;
                    }
                    if jm || rm {
                        j -= 1;
                    }
                }
                st::ML | st::IL => {
                    if jm || lm {
                        i += 1;
                    }
                }
                st::MR | st::IR => {
                    if jm || rm {
                        j -= 1;
                    }
                }
                _ => panic!("bogus state type {t}"),
            }
            d = j - i + 1;
            let parent = tr.n() as i32 - 1;
            if yoffset == USED_EL || yoffset == USED_TRUNC_END {
                if yoffset == USED_EL {
                    tr.insert_with_mode(parent, LEFT, i, j, m as i32, mode);
                }
                v = m;
            } else if yoffset == USED_TRUNC_BEGIN {
                assert!(bb != 0, "truncated traceback: no truncated begin");
                tr.insert_with_mode(parent, LEFT, i, j, bb as i32, mode);
                v = bb;
            } else {
                mode = nxtmode;
                let y = cm.cfirst[v] as usize + yoffset as usize;
                tr.insert_with_mode(parent, LEFT, i, j, y as i32, mode);
                v = y;
            }
        }
    }
    tr
}

/// `Fscore2postcode()`.
fn postcode_char(sc: f32) -> u8 {
    let p: f32 = if !not_impossible(sc) {
        0.0
    } else {
        (1.0f64 * sre_exp2(sc as f64)) as f32
    };
    let q = p as f64 + 0.05;
    if q >= 1.0 {
        b'*'
    } else {
        ((q * 10.0) as i8 as u8).wrapping_add(b'0')
    }
}

/// `cm_TrPostCodeHB()`: the posterior code of each residue and their average probability.
fn tr_postcode(
    c: &Configured,
    b: &Bands,
    l: usize,
    e: &TrHbEmitMx,
    tr: &Parsetree,
) -> (Vec<u8>, f32) {
    let lt = flogsum_table();
    let cm = &c.cm;
    let m = cm.m;
    let mut pp = vec![0u8; l];
    let mut sum_logp = IMPOSSIBLE;
    for x in 0..tr.n() {
        let v = tr.state[x] as usize;
        let i = tr.emitl[x];
        let j = tr.emitr[x];
        let mode = tr.mode[x];
        if v == m {
            for r in i..=j {
                assert!(
                    c.local(),
                    "cm_TrPostCodeHB(): EL emits residue {r} without local ends"
                );
                let s = match mode {
                    trmode::J => e.jl_pp[m][r as usize],
                    trmode::L => e.ll_pp[m][r as usize],
                    trmode::R => e.rr_pp[m][r as usize],
                    _ => panic!("cm_TrPostCodeHB(): invalid mode for EL state: {mode}"),
                };
                pp[(r - 1) as usize] = postcode_char(s);
                sum_logp = logsum2_t(lt, sum_logp, s);
            }
            continue;
        }
        let t = cm.sttype[v];
        if matches!(t, st::MP | st::ML | st::IL) {
            if mode == trmode::J || mode == trmode::L {
                assert!(i >= b.imin[v] && i <= b.imax[v]);
                let ip = (i - b.imin[v]) as usize;
                let s = if mode == trmode::J {
                    e.jl_pp[v][ip]
                } else {
                    e.ll_pp[v][ip]
                };
                pp[(i - 1) as usize] = postcode_char(s);
                sum_logp = logsum2_t(lt, sum_logp, s);
            } else {
                assert!(
                    mode == trmode::R,
                    "cm_TrPostCodeHB(): bad mode {mode} for a left emitter"
                );
            }
        }
        if matches!(t, st::MP | st::MR | st::IR) {
            if mode == trmode::J || mode == trmode::R {
                assert!(j >= b.jmin[v] && j <= b.jmax[v]);
                let jp = (j - b.jmin[v]) as usize;
                let s = if mode == trmode::J {
                    e.jr_pp[v][jp]
                } else {
                    e.rr_pp[v][jp]
                };
                pp[(j - 1) as usize] = postcode_char(s);
                sum_logp = logsum2_t(lt, sum_logp, s);
            } else {
                assert!(
                    mode == trmode::L,
                    "cm_TrPostCodeHB(): bad mode {mode} for a right emitter"
                );
            }
        }
    }
    let avgpp = (sre_exp2(sum_logp as f64) / (l as f32) as f64) as f32;
    (pp, avgpp)
}
/// `Emitmode()`: 0 none, 1 left, 2 right, 3 pair.
#[inline(always)]
fn emitmode(t: u8) -> u8 {
    match t {
        st::MP => 3,
        st::ML | st::IL => 1,
        st::MR | st::IR => 2,
        _ => 0,
    }
}

/// The index of EL deck cell (j, d) of deck k. Infernal reads and writes `d = -1` in two
/// places (a pair state's local end at its smallest d in `cm_TrOutsideAlignHB()` and
/// `cm_TrOptAccAlignHB()`): that is the cell before row j in the deck's memory (the last
/// cell of row j-1, or of the last state before the EL deck), and so it is here.
#[inline(always)]
fn el_index(start: usize, j: i32, d: i32) -> usize {
    (start as i64 + (j as i64 * (j as i64 + 1)) / 2 + d as i64) as usize
}

/// `cm_TrOutsideAlignHB()` (no check): the Outside matrix in `omx` for mode `mode` (J, L,
/// R or T), from the Inside matrix `ins`.
fn tr_outside_align(
    c: &Configured,
    pty: &[f32],
    b: &Bands,
    dsq: &[u8],
    mode: u8,
    omx: &mut TrHbMx,
    ins: &TrHbMx,
) {
    let lt = flogsum_table();
    let cm = &c.cm;
    let m = cm.m;
    let l = dsq.len();
    let li = l as i32;
    let local = c.local();
    let (fill_l, fill_r, fill_t) = fill_from_mode(mode);
    let (jmin, jmax, hdmin, hdmax) = (&b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    let (jvalid, lvalid, rvalid, tvalid) = (&b.jvalid, &b.lvalid, &b.rvalid, &b.tvalid);
    omx.grow(b, l, local);
    assert!(
        mode != trmode::UNKNOWN,
        "cm_TrOutsideAlignHB(): mode is unknown"
    );
    check_preset_mode(b, mode);
    let (jp0, lp0) = root_cell(b, l);
    let res = |p: i32| dsq[(p - 1) as usize] as usize;
    let TrHbMx {
        dp: beta,
        start,
        rel,
        ..
    } = omx;
    let alpha = &ins.dp;
    let ix = |k: usize, v: usize, jp: i32, dp: i32| start[k][v] + rel[v][jp as usize] + dp as usize;
    let el = |k: usize, j: i32, d: i32| el_index(start[k][m], j, d);
    let hn = |v: usize, jp: i32| hdmin[v][jp as usize];
    let hx = |v: usize, jp: i32| hdmax[v][jp as usize];
    let inj = |y: usize, j: i32| j >= jmin[y] && j <= jmax[y];
    let ind = |y: usize, jp: i32, d: i32| d >= hn(y, jp) && d <= hx(y, jp);
    macro_rules! acc {
        ($k:expr, $x:expr, $sc:expr) => {{
            let sc = $sc;
            let x = $x;
            beta[$k][x] = logsum2_t(lt, beta[$k][x], sc);
        }};
    }

    let k0 = deck(mode);
    beta[k0][ix(k0, 0, jp0, lp0)] = 0.0;
    for v in 0..m {
        if inj(v, li) {
            let jpv = li - jmin[v];
            if ind(v, jpv, li) {
                let lp = li - hn(v, jpv);
                let trpenalty = pty[v];
                if not_impossible(trpenalty) {
                    let do_j = jvalid[v];
                    let do_l = lvalid[v] && fill_l;
                    let do_r = rvalid[v] && fill_r;
                    let do_t = tvalid[v] && fill_t;
                    if (mode == trmode::J && do_j)
                        || (mode == trmode::L && do_l)
                        || (mode == trmode::R && do_r)
                        || (mode == trmode::T && do_t && cm.sttype[v] == st::B)
                    {
                        beta[k0][ix(k0, v, jpv, lp)] = trpenalty;
                    }
                }
            }
        }
    }
    for v in 1..m {
        if state_is_detached(cm, v) {
            continue;
        }
        let t = cm.sttype[v];
        let do_j = jvalid[v];
        let do_l = lvalid[v] && fill_l;
        let do_r = rvalid[v] && fill_r;
        let do_t = tvalid[v] && fill_t;
        if !(do_j || do_l || do_r || do_t) {
            continue;
        }
        if cm.stid[v] == sid::BEGL_S {
            let y = cm.plast[v] as usize;
            let z = cm.cnum[y] as usize;
            let do_j_y = jvalid[y];
            let do_l_y = lvalid[y] && fill_l;
            let do_r_y = rvalid[y] && fill_r;
            let do_t_y = tvalid[y] && fill_t;
            let do_j_z = jvalid[z];
            let do_l_z = lvalid[z] && fill_l;
            for j in (jmin[v]..=jmax[v]).rev() {
                let jpv = j - jmin[v];
                let jpy = j - jmin[y];
                let jpz = j - jmin[z];
                for d in (hn(v, jpv)..=hx(v, jpv)).rev() {
                    let dpv = d - hn(v, jpv);
                    let kmin = jmin[y].max(jmin[z]) - j;
                    let kmax = jmax[y].min(jmax[z]) - j;
                    for k in kmin..=kmax {
                        if k < hn(y, jpy + k) - d || k > hx(y, jpy + k) - d {
                            continue;
                        }
                        if k < hn(z, jpz + k) || k > hx(z, jpz + k) {
                            continue;
                        }
                        let kpz = k - hn(z, jpz + k);
                        let dpy = d - hn(y, jpy + k);
                        if do_j && do_j_y && do_j_z {
                            acc!(
                                DJ,
                                ix(DJ, v, jpv, dpv),
                                beta[DJ][ix(DJ, y, jpy + k, dpy + k)]
                                    + alpha[DJ][ix(DJ, z, jpz + k, kpz)]
                            );
                        }
                        if do_j && do_l_y && do_l_z {
                            acc!(
                                DJ,
                                ix(DJ, v, jpv, dpv),
                                beta[DL][ix(DL, y, jpy + k, dpy + k)]
                                    + alpha[DL][ix(DL, z, jpz + k, kpz)]
                            );
                        }
                        if do_r && do_r_y && do_j_z {
                            acc!(
                                DR,
                                ix(DR, v, jpv, dpv),
                                beta[DR][ix(DR, y, jpy + k, dpy + k)]
                                    + alpha[DJ][ix(DJ, z, jpz + k, kpz)]
                            );
                        }
                        if d == j && j + k == li && do_r && do_t_y && do_l_z {
                            acc!(
                                DR,
                                ix(DR, v, jpv, dpv),
                                beta[DT][ix(DT, y, jpy + k, dpy + k)]
                                    + alpha[DL][ix(DL, z, jpz + k, kpz)]
                            );
                        }
                    }
                }
            }
            if do_l_y && (do_j || do_l) {
                let jn = jmin[v].max(jmin[y]);
                let jx = jmax[v].min(jmax[y]);
                for j in (jn..=jx).rev() {
                    let jpv = j - jmin[v];
                    let jpy = j - jmin[y];
                    let dn = hn(v, jpv).max(hn(y, jpy));
                    let dx = hx(v, jpv).min(hx(y, jpy));
                    for d in (dn..=dx).rev() {
                        let dpv = d - hn(v, jpv);
                        let dpy = d - hn(y, jpy);
                        if do_j {
                            acc!(DJ, ix(DJ, v, jpv, dpv), beta[DL][ix(DL, y, jpy, dpy)]);
                        }
                        if do_l {
                            acc!(DL, ix(DL, v, jpv, dpv), beta[DL][ix(DL, y, jpy, dpy)]);
                        }
                    }
                }
            }
        } else if cm.stid[v] == sid::BEGR_S {
            let y = cm.plast[v] as usize;
            let z = cm.cfirst[y] as usize;
            let do_j_y = jvalid[y];
            let do_l_y = lvalid[y] && fill_l;
            let do_r_y = rvalid[y] && fill_r;
            let do_t_y = tvalid[y] && fill_t;
            let do_j_z = jvalid[z];
            let do_r_z = rvalid[z] && fill_r;
            let jn = jmin[v].max(jmin[y]);
            let jx = jmax[v].min(jmax[y]);
            for j in (jn..=jx).rev() {
                let jpv = j - jmin[v];
                let jpy = j - jmin[y];
                let jpz = j - jmin[z];
                let dn = hn(v, jpv).max(j - jmax[z]);
                let dx = hx(v, jpv).min(jpz);
                let mut i = j - dx + 1;
                for d in (dn..=dx).rev() {
                    let dpv = d - hn(v, jpv);
                    let kmin = (hn(y, jpy) - d).max(hn(z, jpz - d));
                    let kmax = (hx(y, jpy) - d).min(hx(z, jpz - d));
                    for k in kmin..=kmax {
                        let kpz = k - hn(z, jpz - d);
                        let dpy = d - hn(y, jpy);
                        if do_j && do_j_y && do_j_z {
                            acc!(
                                DJ,
                                ix(DJ, v, jpv, dpv),
                                beta[DJ][ix(DJ, y, jpy, dpy + k)]
                                    + alpha[DJ][ix(DJ, z, jpz - d, kpz)]
                            );
                        }
                        if do_j && do_r_y && do_r_z {
                            acc!(
                                DJ,
                                ix(DJ, v, jpv, dpv),
                                beta[DR][ix(DR, y, jpy, dpy + k)]
                                    + alpha[DR][ix(DR, z, jpz - d, kpz)]
                            );
                        }
                        if do_l && do_l_y && do_j_z {
                            acc!(
                                DL,
                                ix(DL, v, jpv, dpv),
                                beta[DL][ix(DL, y, jpy, dpy + k)]
                                    + alpha[DJ][ix(DJ, z, jpz - d, kpz)]
                            );
                        }
                        if k == i - 1 && j == li && do_l && do_t_y && do_r_z {
                            acc!(
                                DL,
                                ix(DL, v, jpv, dpv),
                                beta[DT][ix(DT, y, jpy, dpy + k)]
                                    + alpha[DR][ix(DR, z, jpz - d, kpz)]
                            );
                        }
                    }
                    i += 1;
                }
                if do_r_y && (do_j || do_r) {
                    let dn = hn(v, jpv).max(hn(y, jpy));
                    let dx = hx(v, jpv).min(hx(y, jpy));
                    for d in (dn..=dx).rev() {
                        let dpv = d - hn(v, jpv);
                        let dpy = d - hn(y, jpy);
                        if do_j {
                            acc!(DJ, ix(DJ, v, jpv, dpv), beta[DR][ix(DR, y, jpy, dpy)]);
                        }
                        if do_r {
                            acc!(DR, ix(DR, v, jpv, dpv), beta[DR][ix(DR, y, jpy, dpy)]);
                        }
                    }
                }
            }
        } else {
            let plast = cm.plast[v];
            let pnum = cm.pnum[v];
            for j in (jmin[v]..=jmax[v]).rev() {
                let jpv = j - jmin[v];
                for d in (hn(v, jpv)..=hx(v, jpv)).rev() {
                    let i = j - d + 1;
                    let dpv = d - hn(v, jpv);
                    let cj = if do_j { ix(DJ, v, jpv, dpv) } else { 0 };
                    let cl = if do_l { ix(DL, v, jpv, dpv) } else { 0 };
                    let cr = if do_r { ix(DR, v, jpv, dpv) } else { 0 };
                    let mut yi = plast;
                    while yi > plast - pnum {
                        let y = yi as usize;
                        yi -= 1;
                        if y == 0 {
                            continue;
                        }
                        let voffset = v - cm.cfirst[y] as usize;
                        let ty = cm.sttype[y];
                        let sd = state_delta(ty) as i32;
                        let sdl = state_left_delta(ty) as i32;
                        let sdr = state_right_delta(ty) as i32;
                        let do_j_y = jvalid[y];
                        let do_l_y = lvalid[y] && fill_l;
                        let do_r_y = rvalid[y] && fill_r;
                        if !(do_j_y || do_l_y || do_r_y) {
                            continue;
                        }
                        let tsc = c.tsc[y][voffset];
                        let jpy = j - jmin[y];
                        match ty {
                            st::MP => {
                                if j != li
                                    && d != j
                                    && do_j
                                    && do_j_y
                                    && inj(y, j + sdr)
                                    && ind(y, jpy + sdr, d + sd)
                                {
                                    let dpy = d - hn(y, jpy + sdr);
                                    let escore = c.oesc[y][res(i - 1) * KP + res(j + 1)];
                                    acc!(
                                        DJ,
                                        cj,
                                        beta[DJ][ix(DJ, y, jpy + sdr, dpy + sd)] + tsc + escore
                                    );
                                }
                                if j == li && d != j && do_l_y && inj(y, j) && ind(y, jpy, d + sdl)
                                {
                                    let dpy = d - hn(y, jpy);
                                    let escore = c.lmesc[y][res(i - 1)];
                                    let from = beta[DL][ix(DL, y, jpy, dpy + sdl)];
                                    if do_j {
                                        acc!(DJ, cj, from + tsc + escore);
                                    }
                                    if do_l {
                                        acc!(DL, cl, from + tsc + escore);
                                    }
                                }
                                if i == 1
                                    && j != li
                                    && do_r_y
                                    && inj(y, j + sdr)
                                    && ind(y, jpy + sdr, d + sdr)
                                {
                                    let dpy = d - hn(y, jpy + sdr);
                                    let escore = c.rmesc[y][res(j + 1)];
                                    let from = beta[DR][ix(DR, y, jpy + sdr, dpy + sdr)];
                                    if do_j {
                                        acc!(DJ, cj, from + tsc + escore);
                                    }
                                    if do_r {
                                        acc!(DR, cr, from + tsc + escore);
                                    }
                                }
                            }
                            st::ML | st::IL => {
                                if d != j && inj(y, j) && ind(y, jpy, d + sdl) {
                                    let dpy = d - hn(y, jpy);
                                    let escore = c.oesc[y][res(i - 1)];
                                    if do_j && do_j_y {
                                        acc!(
                                            DJ,
                                            cj,
                                            beta[DJ][ix(DJ, y, jpy, dpy + sd)] + tsc + escore
                                        );
                                    }
                                    if do_l && do_l_y {
                                        acc!(
                                            DL,
                                            cl,
                                            beta[DL][ix(DL, y, jpy, dpy + sd)] + tsc + escore
                                        );
                                    }
                                }
                                if i == 1 && v != y && do_r_y && inj(y, j) && ind(y, jpy, d) {
                                    let dpy = d - hn(y, jpy);
                                    let from = beta[DR][ix(DR, y, jpy, dpy)];
                                    if do_j {
                                        acc!(DJ, cj, from + tsc);
                                    }
                                    if do_r {
                                        acc!(DR, cr, from + tsc);
                                    }
                                }
                            }
                            st::MR | st::IR => {
                                if j != li && inj(y, j + sdr) && ind(y, jpy + sdr, d + sd) {
                                    let dpy = d - hn(y, jpy + sdr);
                                    let escore = c.oesc[y][res(j + 1)];
                                    if do_j && do_j_y {
                                        acc!(
                                            DJ,
                                            cj,
                                            beta[DJ][ix(DJ, y, jpy + sdr, dpy + sd)] + tsc + escore
                                        );
                                    }
                                    if do_r && do_r_y {
                                        acc!(
                                            DR,
                                            cr,
                                            beta[DR][ix(DR, y, jpy + sdr, dpy + sd)] + tsc + escore
                                        );
                                    }
                                }
                                if j == li && v != y && do_l_y && inj(y, j) && ind(y, jpy, d) {
                                    let dpy = d - hn(y, jpy);
                                    let from = beta[DL][ix(DL, y, jpy, dpy)];
                                    if do_j {
                                        acc!(DJ, cj, from + tsc);
                                    }
                                    if do_l {
                                        acc!(DL, cl, from + tsc);
                                    }
                                }
                            }
                            st::S | st::E | st::D => {
                                if inj(y, j) && ind(y, jpy, d) {
                                    let dpy = d - hn(y, jpy);
                                    if do_j && do_j_y {
                                        acc!(DJ, cj, beta[DJ][ix(DJ, y, jpy, dpy)] + tsc);
                                    }
                                    if do_l && do_l_y {
                                        acc!(DL, cl, beta[DL][ix(DL, y, jpy, dpy)] + tsc);
                                    }
                                    if do_r && do_r_y {
                                        acc!(DR, cr, beta[DR][ix(DR, y, jpy, dpy)] + tsc);
                                    }
                                }
                            }
                            _ => {}
                        }
                    }
                    if do_j && beta[DJ][cj] < IMPOSSIBLE {
                        beta[DJ][cj] = IMPOSSIBLE;
                    }
                    if do_l && beta[DL][cl] < IMPOSSIBLE {
                        beta[DL][cl] = IMPOSSIBLE;
                    }
                    if do_r && beta[DR][cr] < IMPOSSIBLE {
                        beta[DR][cr] = IMPOSSIBLE;
                    }
                }
            }
        }
        if local && not_impossible(c.endsc[v]) {
            let sd = state_delta(t) as i32;
            let sdl = state_left_delta(t) as i32;
            let sdr = state_right_delta(t) as i32;
            let em = emitmode(t);
            let esc = &c.oesc[v];
            let endsc = c.endsc[v];
            if do_j && jvalid[m] {
                for j in (jmin[v] - sdr)..=(jmax[v] - sdr) {
                    let jpv = j - jmin[v];
                    let dn = hn(v, jpv + sdr) - sd;
                    let dx = hx(v, jpv + sdr) - sd;
                    let mut i = j - dn + 1;
                    let mut dpv = dn - hn(v, jpv + sdr);
                    let er = if em == 2 { esc[res(j + 1)] } else { 0.0 };
                    for d in dn..=dx {
                        let from = beta[DJ][ix(DJ, v, jpv + sdr, dpv + sd)];
                        let sc = match em {
                            3 => from + endsc + esc[res(i - 1) * KP + res(j + 1)],
                            1 => from + endsc + esc[res(i - 1)],
                            2 => from + endsc + er,
                            _ => from + endsc,
                        };
                        acc!(DJ, el(DJ, j, d), sc);
                        dpv += 1;
                        i -= 1;
                    }
                }
            }
            if do_l && lvalid[m] {
                for j in jmin[v]..=jmax[v] {
                    let jpv = j - jmin[v];
                    let dn = hn(v, jpv) - sdl;
                    let dx = hx(v, jpv) - sdl;
                    let mut i = j - dn + 1;
                    let mut dpv = dn - hn(v, jpv);
                    if (em == 3 || em == 2) && j != li {
                        continue;
                    }
                    for d in dn..=dx {
                        let sc = match em {
                            3 => {
                                beta[DL][ix(DL, v, jpv, dpv + sdl)] + endsc + c.lmesc[v][res(i - 1)]
                            }
                            1 => beta[DL][ix(DL, v, jpv, dpv + sdl)] + endsc + esc[res(i - 1)],
                            _ => beta[DL][ix(DL, v, jpv, dpv)] + endsc,
                        };
                        acc!(DL, el(DL, j, d), sc);
                        dpv += 1;
                        i -= 1;
                    }
                }
            }
            if do_r && rvalid[m] {
                for j in (jmin[v] - sdr)..=(jmax[v] - sdr) {
                    let jpv = j - jmin[v];
                    let dn = hn(v, jpv + sdr) - sdr;
                    let dx = hx(v, jpv + sdr) - sdr;
                    let mut i = j - dn + 1;
                    let mut dpv = dn - hn(v, jpv + sdr);
                    let er = if em == 2 { esc[res(j + 1)] } else { 0.0 };
                    for d in dn..=dx {
                        match em {
                            3 => {
                                if i == 1 {
                                    let sc = beta[DR][ix(DR, v, jpv + sdr, dpv + sdr)]
                                        + endsc
                                        + c.rmesc[v][res(j + 1)];
                                    acc!(DR, el(DR, j, d), sc);
                                }
                            }
                            1 => {
                                if i == 1 {
                                    let sc = beta[DR][ix(DR, v, jpv, dpv)] + endsc;
                                    acc!(DR, el(DR, j, d), sc);
                                }
                            }
                            2 => {
                                let sc = beta[DR][ix(DR, v, jpv + sdr, dpv + sdr)] + endsc + er;
                                acc!(DR, el(DR, j, d), sc);
                            }
                            _ => {
                                let sc = beta[DR][ix(DR, v, jpv + sdr, dpv + sdr)] + endsc;
                                acc!(DR, el(DR, j, d), sc);
                            }
                        }
                        dpv += 1;
                        i -= 1;
                    }
                }
            }
        }
    }
    if local {
        for (k, f) in [
            (DJ, jvalid[m]),
            (DL, fill_l && lvalid[m]),
            (DR, fill_r && rvalid[m]),
        ] {
            if f {
                for j in (1..=li).rev() {
                    for d in (0..j).rev() {
                        let sc = beta[k][el(k, j, d + 1)] + c.el_selfsc;
                        acc!(k, el(k, j, d), sc);
                    }
                }
            }
        }
    }
}

/// `cm_TrPosteriorHB()` in place: `post` holds Outside and becomes Inside + Outside - score,
/// in the decks mode `mode` fills.
fn tr_posterior(c: &Configured, b: &Bands, l: usize, mode: u8, ins: &TrHbMx, post: &mut TrHbMx) {
    let m = c.cm.m;
    let (fill_l, fill_r, fill_t) = fill_from_mode(mode);
    let (jp0, lp0) = root_cell(b, l);
    let k0 = deck(mode);
    let sc = ins.dp[k0][ins.at(k0, 0, jp0, lp0)];
    let valid = [&b.jvalid, &b.lvalid, &b.rvalid, &b.tvalid];
    let fill = [true, fill_l, fill_r, fill_t];
    let el_cells = (l + 1) * (l + 2) / 2;
    for k in 0..4 {
        if !fill[k] {
            continue;
        }
        let mut blocks: Vec<(usize, usize)> = Vec::new();
        if k != DT && c.local() && valid[k][m] {
            blocks.push((post.start[k][m], el_cells));
        }
        for v in (0..m).rev() {
            if valid[k][v] {
                blocks.push((post.start[k][v], post.vsize[v]));
            }
        }
        for (s, n) in blocks {
            for x in s..s + n {
                post.dp[k][x] = ins.dp[k][x] + post.dp[k][x] - sc;
            }
        }
    }
}

/// `cm_TrEmitterPosteriorHB()` (no check): per state and residue, the posterior probability
/// that the state emits the residue in J, L or R mode, normalised over states; MP's values
/// are shared with its ML and MR.
fn tr_emitter_posterior(
    c: &Configured,
    b: &Bands,
    l: usize,
    mode: u8,
    post: &TrHbMx,
    e: &mut TrHbEmitMx,
) {
    let lt = flogsum_table();
    let cm = &c.cm;
    let m = cm.m;
    let (fill_l, fill_r, _) = fill_from_mode(mode);
    let (imin, imax, jmin, jmax, hdmin, hdmax) =
        (&b.imin, &b.imax, &b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    let (jvalid, lvalid, rvalid) = (&b.jvalid, &b.lvalid, &b.rvalid);
    let li = l as i32;
    let is_left = |t: u8| matches!(t, st::MP | st::ML | st::IL);
    let is_right = |t: u8| matches!(t, st::MP | st::MR | st::IR);
    for pp in [&mut e.jl_pp, &mut e.ll_pp, &mut e.jr_pp, &mut e.rr_pp] {
        pp.resize(m + 1, Vec::new());
        for x in pp.iter_mut() {
            x.clear();
        }
    }
    for v in 0..m {
        let t = cm.sttype[v];
        if is_left(t) && imax[v] >= imin[v] && imax[v] >= 1 {
            let n = (imax[v] - imin[v] + 1) as usize;
            e.jl_pp[v].resize(n, IMPOSSIBLE);
            e.ll_pp[v].resize(n, IMPOSSIBLE);
        }
        if is_right(t) && jmax[v] >= jmin[v] && jmax[v] >= 1 {
            let n = (jmax[v] - jmin[v] + 1) as usize;
            e.jr_pp[v].resize(n, IMPOSSIBLE);
            e.rr_pp[v].resize(n, IMPOSSIBLE);
        }
    }
    let have_el = c.local();
    if have_el {
        e.jl_pp[m].resize(l + 1, IMPOSSIBLE);
        e.ll_pp[m].resize(l + 1, IMPOSSIBLE);
        e.rr_pp[m].resize(l + 1, IMPOSSIBLE);
    }
    let at = |k: usize, v: usize, jp: i32, d: i32| post.at(k, v, jp, d - hdmin[v][jp as usize]);
    for v in 0..m {
        let t = cm.sttype[v];
        if is_left(t) {
            for (k, f, pp) in [
                (DJ, jvalid[v], &mut e.jl_pp[v]),
                (DL, lvalid[v] && fill_l, &mut e.ll_pp[v]),
            ] {
                if !f {
                    continue;
                }
                for j in jmin[v]..=jmax[v] {
                    let jp = j - jmin[v];
                    for d in hdmin[v][jp as usize]..=hdmax[v][jp as usize] {
                        let i = j - d + 1;
                        assert!(i >= imin[v] && i <= imax[v]);
                        let ip = (i - imin[v]) as usize;
                        pp[ip] = logsum2_t(lt, pp[ip], post.dp[k][at(k, v, jp, d)]);
                    }
                }
            }
        }
        if is_right(t) {
            for (k, f, pp) in [
                (DJ, jvalid[v], &mut e.jr_pp[v]),
                (DR, rvalid[v] && fill_r, &mut e.rr_pp[v]),
            ] {
                if !f {
                    continue;
                }
                for j in jmin[v]..=jmax[v] {
                    let jp = j - jmin[v];
                    for d in hdmin[v][jp as usize]..=hdmax[v][jp as usize] {
                        pp[jp as usize] =
                            logsum2_t(lt, pp[jp as usize], post.dp[k][at(k, v, jp, d)]);
                    }
                }
            }
        }
    }
    let el_ok = [
        have_el && jvalid[m],
        have_el && lvalid[m] && fill_l,
        have_el && rvalid[m] && fill_r,
    ];
    for (k, f, pp) in [
        (DJ, el_ok[0], &mut e.jl_pp[m]),
        (DL, el_ok[1], &mut e.ll_pp[m]),
        (DR, el_ok[2], &mut e.rr_pp[m]),
    ] {
        if f {
            for j in 1..=li {
                let mut i = j;
                for d in 1..=j {
                    pp[i as usize] = logsum2_t(
                        lt,
                        pp[i as usize],
                        post.dp[k][el_index(post.start[k][m], j, d)],
                    );
                    i -= 1;
                }
            }
        }
    }
    e.sum.clear();
    e.sum.resize(l + 1, IMPOSSIBLE);
    // the states whose values count, by side and deck
    let left_on = |v: usize, k: usize| {
        is_left(cm.sttype[v])
            && if k == DJ {
                jvalid[v]
            } else {
                lvalid[v] && fill_l
            }
    };
    let right_on = |v: usize, k: usize| {
        is_right(cm.sttype[v])
            && if k == DJ {
                jvalid[v]
            } else {
                rvalid[v] && fill_r
            }
    };
    for v in 0..m {
        for (on, pp) in [(left_on(v, DJ), &e.jl_pp[v]), (left_on(v, DL), &e.ll_pp[v])] {
            if on {
                for i in imin[v].max(1)..=imax[v].min(li) {
                    let ip = (i - imin[v]) as usize;
                    e.sum[i as usize] = logsum2_t(lt, e.sum[i as usize], pp[ip]);
                }
            }
        }
        for (on, pp) in [
            (right_on(v, DJ), &e.jr_pp[v]),
            (right_on(v, DR), &e.rr_pp[v]),
        ] {
            if on {
                for j in jmin[v].max(1)..=jmax[v].min(li) {
                    let jp = (j - jmin[v]) as usize;
                    e.sum[j as usize] = logsum2_t(lt, e.sum[j as usize], pp[jp]);
                }
            }
        }
    }
    for (f, pp) in [
        (el_ok[0], &e.jl_pp[m]),
        (el_ok[1], &e.ll_pp[m]),
        (el_ok[2], &e.rr_pp[m]),
    ] {
        if f {
            for i in 1..=l {
                e.sum[i] = logsum2_t(lt, e.sum[i], pp[i]);
            }
        }
    }
    for v in 0..m {
        for (on, pp) in [
            (left_on(v, DJ), &mut e.jl_pp[v]),
            (left_on(v, DL), &mut e.ll_pp[v]),
        ] {
            if on {
                for i in imin[v].max(1)..=imax[v].min(li) {
                    pp[(i - imin[v]) as usize] -= e.sum[i as usize];
                }
            }
        }
        for (on, pp) in [
            (right_on(v, DJ), &mut e.jr_pp[v]),
            (right_on(v, DR), &mut e.rr_pp[v]),
        ] {
            if on {
                for j in jmin[v].max(1)..=jmax[v].min(li) {
                    pp[(j - jmin[v]) as usize] -= e.sum[j as usize];
                }
            }
        }
    }
    for (f, pp) in [
        (el_ok[0], &mut e.jl_pp[m]),
        (el_ok[1], &mut e.ll_pp[m]),
        (el_ok[2], &mut e.rr_pp[m]),
    ] {
        if f {
            for i in 1..=l {
                pp[i] -= e.sum[i];
            }
        }
    }
    for v in 0..m {
        if cm.sttype[v] != st::MP {
            continue;
        }
        for (f, pp) in [
            (jvalid[v], &mut e.jl_pp),
            (lvalid[v] && fill_l, &mut e.ll_pp),
        ] {
            if f && imax[v] >= 1 && imax[v + 1] >= 1 {
                for i in imin[v].max(imin[v + 1])..=imax[v].min(imax[v + 1]) {
                    let ip = (i - imin[v]) as usize;
                    let ip2 = (i - imin[v + 1]) as usize;
                    let s = logsum2_t(lt, pp[v][ip], pp[v + 1][ip2]);
                    pp[v][ip] = s;
                    pp[v + 1][ip2] = s;
                }
            }
        }
        for (f, pp) in [
            (jvalid[v], &mut e.jr_pp),
            (rvalid[v] && fill_r, &mut e.rr_pp),
        ] {
            if f && jmax[v] >= 1 && jmax[v + 2] >= 1 {
                for j in jmin[v].max(jmin[v + 2])..=jmax[v].min(jmax[v + 2]) {
                    let jp = (j - jmin[v]) as usize;
                    let jp2 = (j - jmin[v + 2]) as usize;
                    let s = logsum2_t(lt, pp[v][jp], pp[v + 2][jp2]);
                    pp[v][jp] = s;
                    pp[v + 2][jp2] = s;
                }
            }
        }
    }
}

/// `NumReachableInserts()`: the insert states among a state's children (the first ones);
/// the optimal accuracy recursion tries the others first.
fn num_reachable_inserts(stid: u8) -> usize {
    match stid {
        sid::MATP_MP | sid::MATP_ML | sid::MATP_MR | sid::MATP_D | sid::MATP_IL => 2,
        sid::ROOT_S | sid::ROOT_IL => 2,
        sid::MATL_ML | sid::MATL_D | sid::MATL_IL => 1,
        sid::MATP_IR | sid::MATR_MR | sid::MATR_D | sid::MATR_IR => 1,
        sid::BEGR_S | sid::BEGR_IL | sid::ROOT_IR => 1,
        _ => 0,
    }
}

/// `cm_InitializeOptAccShadowDZeroHB()` on the J shadow of the truncated matrices: the
/// shadow of each J-valid emitter's d = StateDelta cell (its child has d = 0): the first
/// non-emitting child, or a local end if that is likelier than the cheapest path of deletes
/// to an E.
fn tr_optacc_shadow_dzero(c: &Configured, b: &Bands, mx: &TrHbMx, ysh: &mut [u8]) {
    let cm = &c.cm;
    let m = cm.m;
    let (jmin, jmax, hdmin, hdmax) = (&b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    let have_el = c.local();
    let mut esc = if have_el {
        vec![IMPOSSIBLE; m]
    } else {
        Vec::new()
    };
    let endsc = if have_el {
        let mut v = 0;
        while !not_impossible(c.endsc[v]) {
            v += 1;
        }
        c.endsc[v]
    } else {
        IMPOSSIBLE
    };
    for v in (0..m).rev() {
        if !b.jvalid[v] {
            continue;
        }
        let t = cm.sttype[v];
        let sd = state_delta(t) as i32;
        let sdr = state_right_delta(t) as i32;
        if t == st::E {
            if have_el {
                esc[v] = 0.0;
            }
        } else if t == st::B {
            if have_el {
                let y = cm.cfirst[v] as usize;
                let z = cm.cnum[v] as usize;
                esc[v] = esc[y] + esc[z];
            }
        } else {
            let mut y = cm.cfirst[v] as usize;
            while state_delta(cm.sttype[y]) != 0 {
                y += 1;
            }
            let mut yoffset = (y - cm.cfirst[v] as usize) as u8;
            if have_el {
                esc[v] = esc[y] + c.tsc[v][yoffset as usize];
                if endsc > esc[v] {
                    yoffset = USED_EL;
                }
            }
            for j in sd.max(jmin[v])..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                if hdmin[v][jp] <= hdmax[v][jp] && j - sdr >= jmin[y] && j - sdr <= jmax[y] {
                    let jpy = (j - sdr - jmin[y]) as usize;
                    if sd >= hdmin[v][jp]
                        && sd <= hdmax[v][jp]
                        && 0 >= hdmin[y][jpy]
                        && 0 <= hdmax[y][jpy]
                    {
                        ysh[mx.at(DJ, v, jp as i32, sd - hdmin[v][jp])] = yoffset;
                    }
                }
            }
        }
    }
}

/// `cm_TrOptAccAlignHB()`: the optimal accuracy matrices (summed posteriors of the emitted
/// residues) in `work.mx` (overwriting Inside) with shadows in `work.sh`, for mode `mode`;
/// returns the truncated begin state.
fn tr_optacc_align(
    c: &Configured,
    pty: &[f32],
    b: &Bands,
    l: usize,
    mode: u8,
    work: &mut TrAlignWork,
) -> usize {
    let lt = flogsum_table();
    let cm = &c.cm;
    let m = cm.m;
    let li = l as i32;
    let (fill_l, fill_r, fill_t) = fill_from_mode(mode);
    let (imin, imax, jmin, jmax, hdmin, hdmax) =
        (&b.imin, &b.imax, &b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    let (jvalid, lvalid, rvalid, tvalid) = (&b.jvalid, &b.lvalid, &b.rvalid, &b.tvalid);
    assert!(
        matches!(mode, trmode::J | trmode::L | trmode::R | trmode::T),
        "cm_TrOptAccAlignHB(): preset_mode is not J, L, R, or T"
    );
    check_preset_mode(b, mode);
    let (jp0, lp0) = root_cell(b, l);
    let TrAlignWork {
        mx, sh, emit: e, ..
    } = work;
    mx.grow(b, l, c.local());
    sh.grow(c, b, mx);
    tr_optacc_shadow_dzero(c, b, mx, &mut sh.ysh[DJ]);
    let have_el = c.local();
    let TrHbMx {
        dp: a, start, rel, ..
    } = mx;
    let TrHbShadow {
        ysh,
        ksh,
        kmode,
        kstart,
    } = sh;
    let ix = |k: usize, v: usize, jp: i32, dp: i32| start[k][v] + rel[v][jp as usize] + dp as usize;
    let kx =
        |k: usize, v: usize, jp: i32, dp: i32| kstart[k][v] + rel[v][jp as usize] + dp as usize;
    let el = |k: usize, j: i32, d: i32| el_index(start[k][m], j, d);
    let hn = |v: usize, jp: i32| hdmin[v][jp as usize];
    let hx = |v: usize, jp: i32| hdmax[v][jp as usize];
    let (jl_pp, ll_pp, jr_pp, rr_pp) = (&e.jl_pp, &e.ll_pp, &e.jr_pp, &e.rr_pp);
    // a strictly better child: the value and the shadow
    macro_rules! better {
        ($k:expr, $x:expr, $sc:expr, $sh:expr) => {{
            let sc = $sc;
            let x = $x;
            if sc > a[$k][x] {
                a[$k][x] = sc;
                ysh[$k][x] = $sh;
            }
        }};
    }

    if have_el {
        let ok = [jvalid[m], lvalid[m] && fill_l, rvalid[m] && fill_r];
        let pps = [&jl_pp[m], &ll_pp[m], &rr_pp[m]];
        for j in 0..=li {
            for k in 0..3 {
                if ok[k] {
                    let x = el(k, j, 0);
                    a[k][x] = pps[k][0];
                }
            }
            for k in 0..3 {
                if ok[k] {
                    let mut i = j;
                    for d in 1..=j {
                        let x = el(k, j, d);
                        a[k][x] = logsum2_t(lt, a[k][x - 1], pps[k][i as usize]);
                        i -= 1;
                    }
                }
            }
        }
    }
    let mut bb = 0usize;
    let mut yvalid: Vec<usize> = Vec::with_capacity(8);
    for v in (1..m).rev() {
        let t = cm.sttype[v];
        let sd = state_delta(t) as i32;
        let sdl = state_left_delta(t) as i32;
        let sdr = state_right_delta(t) as i32;
        let nins = num_reachable_inserts(cm.stid[v]);
        let cf = cm.cfirst[v] as usize;
        let cn = cm.cnum[v] as usize;
        let do_j = jvalid[v];
        let do_l = lvalid[v] && fill_l;
        let do_r = rvalid[v] && fill_r;
        let do_t = tvalid[v] && fill_t;
        if have_el && not_impossible(c.endsc[v]) {
            for (k, f, dj, dd) in [
                (DJ, do_j && jvalid[m], sdr, sd),
                (DL, do_l && lvalid[m], 0, sdl),
                (DR, do_r && rvalid[m], sdr, sdr),
            ] {
                if !f {
                    continue;
                }
                for j in jmin[v]..=jmax[v] {
                    let jp = j - jmin[v];
                    for d in hn(v, jp)..=hx(v, jp) {
                        let x = ix(k, v, jp, d - hn(v, jp));
                        a[k][x] = a[k][el(k, j - dj, d - dd)];
                    }
                }
            }
        }
        if t == st::IL || t == st::ML {
            if !state_is_detached(cm, v) && (do_j || do_l || do_r) {
                for j in jmin[v]..=jmax[v] {
                    let jpv = j - jmin[v];
                    yvalid.clear();
                    for yctr in 0..cn {
                        let yo = (yctr + nins) % cn;
                        let y = cf + yo;
                        if j >= jmin[y] && j <= jmax[y] {
                            yvalid.push(yo);
                        }
                    }
                    if do_j || do_l {
                        let mut i = j - hn(v, jpv) + 1;
                        for d in hn(v, jpv)..=hx(v, jpv) {
                            assert!(i >= imin[v] && i <= imax[v]);
                            let ip = (i - imin[v]) as usize;
                            let dpv = d - hn(v, jpv);
                            let cj = if do_j { ix(DJ, v, jpv, dpv) } else { 0 };
                            let cl = if do_l { ix(DL, v, jpv, dpv) } else { 0 };
                            for &yo in &yvalid {
                                let y = cf + yo;
                                let jpy = j - jmin[y];
                                let do_j_y = jvalid[y];
                                let do_l_y = lvalid[y] && fill_l;
                                if (do_j_y || do_l_y)
                                    && d - sd >= hn(y, jpy)
                                    && d - sd <= hx(y, jpy)
                                {
                                    let dpy = d - hn(y, jpy) - sd;
                                    if do_j && do_j_y {
                                        better!(
                                            DJ,
                                            cj,
                                            a[DJ][ix(DJ, y, jpy, dpy)],
                                            yo as u8 + J_OFFSET
                                        );
                                    }
                                    if do_l && do_l_y {
                                        better!(
                                            DL,
                                            cl,
                                            a[DL][ix(DL, y, jpy, dpy)],
                                            yo as u8 + L_OFFSET
                                        );
                                    }
                                }
                            }
                            if do_j {
                                a[DJ][cj] = logsum2_t(lt, a[DJ][cj], jl_pp[v][ip]);
                                a[DJ][cj] = floor_imp(a[DJ][cj]);
                                if !have_el && ysh[DJ][cj] == USED_EL && d > sd {
                                    a[DJ][cj] = IMPOSSIBLE;
                                }
                            }
                            if do_l {
                                if d >= 2 {
                                    a[DL][cl] = logsum2_t(lt, a[DL][cl], ll_pp[v][ip]);
                                    if !have_el && ysh[DL][cl] == USED_EL {
                                        a[DL][cl] = IMPOSSIBLE;
                                    }
                                } else {
                                    a[DL][cl] = ll_pp[v][ip];
                                    ysh[DL][cl] = USED_TRUNC_END;
                                }
                                a[DL][cl] = floor_imp(a[DL][cl]);
                            }
                            i -= 1;
                        }
                    }
                    if do_r {
                        for d in hn(v, jpv)..=hx(v, jpv) {
                            let cr = ix(DR, v, jpv, d - hn(v, jpv));
                            for &yo in &yvalid {
                                let y = cf + yo;
                                let jpy = j - jmin[y];
                                let do_j_y = jvalid[y];
                                let do_r_y = rvalid[y] && fill_r;
                                if (do_j_y || do_r_y)
                                    && y != v
                                    && d >= hn(y, jpy)
                                    && d <= hx(y, jpy)
                                {
                                    let dpy = d - hn(y, jpy);
                                    if do_j_y {
                                        better!(
                                            DR,
                                            cr,
                                            a[DJ][ix(DJ, y, jpy, dpy)],
                                            yo as u8 + J_OFFSET
                                        );
                                    }
                                    if do_r_y {
                                        better!(
                                            DR,
                                            cr,
                                            a[DR][ix(DR, y, jpy, dpy)],
                                            yo as u8 + R_OFFSET
                                        );
                                    }
                                }
                            }
                            a[DR][cr] = floor_imp(a[DR][cr]);
                        }
                    }
                }
            }
        } else if t == st::IR || t == st::MR {
            if !state_is_detached(cm, v) && (do_j || do_l || do_r) {
                for j in jmin[v]..=jmax[v] {
                    let jpv = j - jmin[v];
                    let j_sdr = j - sdr;
                    yvalid.clear();
                    for yctr in 0..cn {
                        let yo = (yctr + nins) % cn;
                        let y = cf + yo;
                        if j_sdr >= jmin[y] && j_sdr <= jmax[y] {
                            yvalid.push(yo);
                        }
                    }
                    if do_j || do_r {
                        for d in hn(v, jpv)..=hx(v, jpv) {
                            let dpv = d - hn(v, jpv);
                            let cj = if do_j { ix(DJ, v, jpv, dpv) } else { 0 };
                            let cr = if do_r { ix(DR, v, jpv, dpv) } else { 0 };
                            for &yo in &yvalid {
                                let y = cf + yo;
                                let jpy = j - jmin[y] - sdr;
                                let do_j_y = jvalid[y];
                                let do_r_y = rvalid[y] && fill_r;
                                if (do_j_y || do_r_y)
                                    && d - sd >= hn(y, jpy)
                                    && d - sd <= hx(y, jpy)
                                {
                                    let dpy = d - hn(y, jpy) - sd;
                                    if do_j && do_j_y {
                                        better!(
                                            DJ,
                                            cj,
                                            a[DJ][ix(DJ, y, jpy, dpy)],
                                            yo as u8 + J_OFFSET
                                        );
                                    }
                                    if do_r && do_r_y {
                                        better!(
                                            DR,
                                            cr,
                                            a[DR][ix(DR, y, jpy, dpy)],
                                            yo as u8 + R_OFFSET
                                        );
                                    }
                                }
                            }
                            if do_j {
                                a[DJ][cj] = logsum2_t(lt, a[DJ][cj], jr_pp[v][jpv as usize]);
                                a[DJ][cj] = floor_imp(a[DJ][cj]);
                                if !have_el && ysh[DJ][cj] == USED_EL && d > sd {
                                    a[DJ][cj] = IMPOSSIBLE;
                                }
                            }
                            if do_r {
                                if d >= 2 {
                                    a[DR][cr] = logsum2_t(lt, a[DR][cr], rr_pp[v][jpv as usize]);
                                    if !have_el && ysh[DR][cr] == USED_EL {
                                        a[DR][cr] = IMPOSSIBLE;
                                    }
                                } else {
                                    a[DR][cr] = rr_pp[v][jpv as usize];
                                    ysh[DR][cr] = USED_TRUNC_END;
                                }
                                a[DR][cr] = floor_imp(a[DR][cr]);
                            }
                        }
                    }
                    if do_l {
                        yvalid.clear();
                        for yctr in 0..cn {
                            let yo = (yctr + nins) % cn;
                            let y = cf + yo;
                            if j >= jmin[y] && j <= jmax[y] {
                                yvalid.push(yo);
                            }
                        }
                        for d in hn(v, jpv)..=hx(v, jpv) {
                            let cl = ix(DL, v, jpv, d - hn(v, jpv));
                            for &yo in &yvalid {
                                let y = cf + yo;
                                let jpy = j - jmin[y];
                                let do_j_y = jvalid[y];
                                let do_l_y = lvalid[y] && fill_l;
                                if (do_j_y || do_l_y)
                                    && y != v
                                    && d >= hn(y, jpy)
                                    && d <= hx(y, jpy)
                                {
                                    let dpy = d - hn(y, jpy);
                                    if do_j_y {
                                        better!(
                                            DL,
                                            cl,
                                            a[DJ][ix(DJ, y, jpy, dpy)],
                                            yo as u8 + J_OFFSET
                                        );
                                    }
                                    if do_l_y {
                                        better!(
                                            DL,
                                            cl,
                                            a[DL][ix(DL, y, jpy, dpy)],
                                            yo as u8 + L_OFFSET
                                        );
                                    }
                                }
                            }
                            a[DL][cl] = floor_imp(a[DL][cl]);
                        }
                    }
                }
            }
        } else if t == st::MP {
            if do_j || do_l || do_r {
                for yctr in 0..cn {
                    let yo = (yctr + nins) % cn;
                    let y = cf + yo;
                    let do_j_y = jvalid[y];
                    let do_l_y = lvalid[y] && fill_l;
                    let do_r_y = rvalid[y] && fill_r;
                    // (deck of v, deck of y, j shift, d shift, offset code)
                    let mut parts: [(usize, usize, i32, i32, u8); 5] = [(0, 0, 0, 0, 0); 5];
                    let mut np = 0;
                    if do_j && do_j_y {
                        parts[np] = (DJ, DJ, sdr, sd, J_OFFSET);
                        np += 1;
                    }
                    if do_l && (do_j_y || do_l_y) {
                        if do_j_y {
                            parts[np] = (DL, DJ, 0, sdl, J_OFFSET);
                            np += 1;
                        }
                        if do_l_y {
                            parts[np] = (DL, DL, 0, sdl, L_OFFSET);
                            np += 1;
                        }
                    }
                    if do_r && (do_j_y || do_r_y) {
                        if do_j_y {
                            parts[np] = (DR, DJ, sdr, sdr, J_OFFSET);
                            np += 1;
                        }
                        if do_r_y {
                            parts[np] = (DR, DR, sdr, sdr, R_OFFSET);
                            np += 1;
                        }
                    }
                    for &(kv, ky, js, ds, off) in &parts[..np] {
                        let jn = jmin[v].max(jmin[y] + js);
                        let jx = jmax[v].min(jmax[y] + js);
                        let mut jpy = jn - jmin[y] - js;
                        for jpv in (jn - jmin[v])..=(jx - jmin[v]) {
                            let dn = hn(v, jpv).max(hn(y, jpy) + ds);
                            let dx = hx(v, jpv).min(hx(y, jpy) + ds);
                            let mut dpy = dn - hn(y, jpy) - ds;
                            for dpv in (dn - hn(v, jpv))..=(dx - hn(v, jpv)) {
                                better!(
                                    kv,
                                    ix(kv, v, jpv, dpv),
                                    a[ky][ix(ky, y, jpy, dpy)],
                                    yo as u8 + off
                                );
                                dpy += 1;
                            }
                            jpy += 1;
                        }
                    }
                }
                if do_j {
                    for j in jmin[v]..=jmax[v] {
                        let jpv = j - jmin[v];
                        let mut ip = j - hn(v, jpv) + 1 - imin[v];
                        for d in hn(v, jpv)..=hx(v, jpv) {
                            let x = ix(DJ, v, jpv, d - hn(v, jpv));
                            if d >= 2 {
                                let e2 =
                                    logsum2_t(lt, jl_pp[v][ip as usize], jr_pp[v][jpv as usize]);
                                a[DJ][x] = logsum2_t(lt, a[DJ][x], e2);
                            } else {
                                a[DJ][x] = IMPOSSIBLE;
                            }
                            ip -= 1;
                        }
                    }
                }
                if do_l {
                    for j in jmin[v]..=jmax[v] {
                        let jpv = j - jmin[v];
                        let mut ip = j - hn(v, jpv) + 1 - imin[v];
                        for d in hn(v, jpv)..=hx(v, jpv) {
                            let x = ix(DL, v, jpv, d - hn(v, jpv));
                            if d >= 2 {
                                a[DL][x] = logsum2_t(lt, a[DL][x], ll_pp[v][ip as usize]);
                            } else {
                                a[DL][x] = ll_pp[v][ip as usize];
                                ysh[DL][x] = USED_TRUNC_END;
                            }
                            ip -= 1;
                        }
                    }
                }
                if do_r {
                    for j in jmin[v]..=jmax[v] {
                        let jpv = j - jmin[v];
                        for d in hn(v, jpv)..=hx(v, jpv) {
                            let x = ix(DR, v, jpv, d - hn(v, jpv));
                            if d >= 2 {
                                a[DR][x] = logsum2_t(lt, a[DR][x], rr_pp[v][jpv as usize]);
                            } else {
                                a[DR][x] = rr_pp[v][jpv as usize];
                                ysh[DR][x] = USED_TRUNC_END;
                            }
                        }
                    }
                }
                for (k, f, delta) in [(DJ, do_j, sd), (DL, do_l, sdl), (DR, do_r, sdr)] {
                    if !f {
                        continue;
                    }
                    for j in jmin[v]..=jmax[v] {
                        let jpv = j - jmin[v];
                        for d in hn(v, jpv)..=hx(v, jpv) {
                            let x = ix(k, v, jpv, d - hn(v, jpv));
                            a[k][x] = floor_imp(a[k][x]);
                        }
                        if !have_el {
                            for d in hn(v, jpv)..=hx(v, jpv) {
                                let x = ix(k, v, jpv, d - hn(v, jpv));
                                if ysh[k][x] == USED_EL && d > delta {
                                    a[k][x] = IMPOSSIBLE;
                                }
                            }
                        }
                    }
                }
            }
        } else if t != st::B {
            // D, S and E states (E has no children)
            if do_j || do_l || do_r {
                for yctr in 0..cn {
                    let yo = (yctr + nins) % cn;
                    let y = cf + yo;
                    let do_j_y = jvalid[y];
                    let do_l_y = lvalid[y] && fill_l;
                    let do_r_y = rvalid[y] && fill_r;
                    for (k, f, off, trunc_end) in [
                        (DJ, do_j && do_j_y, J_OFFSET, false),
                        (DL, do_l && do_l_y, L_OFFSET, do_l),
                        (DR, do_r && do_r_y, R_OFFSET, do_r),
                    ] {
                        if f {
                            let jn = jmin[v].max(jmin[y]);
                            let jx = jmax[v].min(jmax[y]);
                            let mut jpy = jn - jmin[y];
                            for jpv in (jn - jmin[v])..=(jx - jmin[v]) {
                                let dn = hn(v, jpv).max(hn(y, jpy));
                                let dx = hx(v, jpv).min(hx(y, jpy));
                                let mut dpy = dn - hn(y, jpy);
                                for dpv in (dn - hn(v, jpv))..=(dx - hn(v, jpv)) {
                                    better!(
                                        k,
                                        ix(k, v, jpv, dpv),
                                        a[k][ix(k, y, jpy, dpy)],
                                        yo as u8 + off
                                    );
                                    dpy += 1;
                                }
                                jpy += 1;
                            }
                        }
                        if trunc_end {
                            for jpv in 0..=(jmax[v] - jmin[v]) {
                                if hn(v, jpv) == 0 {
                                    let x = ix(k, v, jpv, 0);
                                    a[k][x] = IMPOSSIBLE;
                                    if t == st::S {
                                        ysh[k][x] = USED_TRUNC_END;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        } else {
            let y = cf;
            let z = cn;
            let do_j_y = jvalid[y];
            let do_l_y = lvalid[y] && fill_l;
            let do_r_y = rvalid[y] && fill_r;
            let do_j_z = jvalid[z];
            let do_l_z = lvalid[z] && fill_l;
            let do_r_z = rvalid[z] && fill_r;
            if do_j || do_l || do_r || do_t {
                let jn = jmin[v].max(jmin[z]);
                let jx = jmax[v].min(jmax[z]);
                for j in jn..=jx {
                    let jpv = j - jmin[v];
                    let jpy = j - jmin[y];
                    let jpz = j - jmin[z];
                    let kn = (j - jmax[y]).max(hn(z, jpz)).max(0);
                    let kxx = jpy.min(hx(z, jpz));
                    for d in hn(v, jpv)..=hx(v, jpv) {
                        let dpv = d - hn(v, jpv);
                        for k in kn..=kxx {
                            let yr = jpy - k;
                            if k >= d - hx(y, yr) && k <= d - hn(y, yr) {
                                let kpz = k - hn(z, jpz);
                                let dpy = d - hn(y, yr) - k;
                                // (deck of v, of y, of z)
                                for (kv, ky, kz, f) in [
                                    (DJ, DJ, DJ, do_j && do_j_y && do_j_z),
                                    (DL, DJ, DL, do_l && do_j_y && do_l_z),
                                    (DR, DR, DJ, do_r && do_r_y && do_j_z),
                                    (DT, DR, DL, k != 0 && k != d && do_t && do_r_y && do_l_z),
                                ] {
                                    if !f {
                                        continue;
                                    }
                                    let ay = a[ky][ix(ky, y, yr, dpy)];
                                    let az = a[kz][ix(kz, z, jpz, kpz)];
                                    let ok = if kv == DT {
                                        not_impossible(ay) && not_impossible(az)
                                    } else {
                                        (not_impossible(ay) || d == k)
                                            && (not_impossible(az) || k == 0)
                                    };
                                    if ok {
                                        let sc = logsum2_t(lt, ay, az);
                                        let x = ix(kv, v, jpv, dpv);
                                        if sc > a[kv][x] {
                                            a[kv][x] = sc;
                                            ksh[kv][kx(kv, v, jpv, dpv)] = k;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if do_l && (do_j_y || do_l_y) {
                let jn = jmin[v].max(jmin[y]);
                let jx = jmax[v].min(jmax[y]);
                for j in jn..=jx {
                    let jpv = j - jmin[v];
                    let jpy = j - jmin[y];
                    let dn = hn(v, jpv).max(hn(y, jpy));
                    let dx = hx(v, jpv).min(hx(y, jpy));
                    for d in dn..=dx {
                        let x = ix(DL, v, jpv, d - hn(v, jpv));
                        let q = kx(DL, v, jpv, d - hn(v, jpv));
                        for (ky, f, md) in [(DJ, do_j_y, trmode::J), (DL, do_l_y, trmode::L)] {
                            if f {
                                let sc = a[ky][ix(ky, y, jpy, d - hn(y, jpy))];
                                if sc > a[DL][x] {
                                    a[DL][x] = sc;
                                    ksh[DL][q] = 0;
                                    kmode[0][q] = md;
                                }
                            }
                        }
                    }
                }
            }
            if do_r && (do_j_z || do_r_z) {
                let jn = jmin[v].max(jmin[z]);
                let jx = jmax[v].min(jmax[z]);
                for j in jn..=jx {
                    let jpv = j - jmin[v];
                    let jpz = j - jmin[z];
                    let dn = hn(v, jpv).max(hn(z, jpz));
                    let dx = hx(v, jpv).min(hx(z, jpz));
                    for d in dn..=dx {
                        let x = ix(DR, v, jpv, d - hn(v, jpv));
                        let q = kx(DR, v, jpv, d - hn(v, jpv));
                        for (kz, f, md) in [(DJ, do_j_z, trmode::J), (DR, do_r_z, trmode::R)] {
                            if f {
                                let sc = a[kz][ix(kz, z, jpz, d - hn(z, jpz))];
                                if sc > a[DR][x] {
                                    a[DR][x] = sc;
                                    ksh[DR][q] = d;
                                    kmode[1][q] = md;
                                }
                            }
                        }
                    }
                }
            }
        }

        // the root's truncated begin into v, for the whole sequence
        if li >= jmin[v] && li <= jmax[v] {
            let jpv = li - jmin[v];
            let lp = li - hn(v, jpv);
            if li >= hn(v, jpv) && li <= hx(v, jpv) && not_impossible(pty[v]) {
                let on = match mode {
                    trmode::J => do_j,
                    trmode::L => do_l,
                    trmode::R => do_r,
                    _ => do_t && t == st::B,
                };
                if on {
                    let k = deck(mode);
                    let s = a[k][ix(k, v, jpv, lp)];
                    let r = ix(k, 0, jp0, lp0);
                    if s > a[k][r] {
                        a[k][r] = s;
                        bb = v;
                    }
                }
            }
        }
    }
    if jvalid[0] {
        ysh[DJ][ix(DJ, 0, jp0, lp0)] = USED_TRUNC_BEGIN;
    }
    if fill_l && lvalid[0] {
        ysh[DL][ix(DL, 0, jp0, lp0)] = USED_TRUNC_BEGIN;
    }
    if fill_r && rvalid[0] {
        ysh[DR][ix(DR, 0, jp0, lp0)] = USED_TRUNC_BEGIN;
    }
    bb
}
