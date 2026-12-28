//! The 4-lane Forward/Backward kernels as they were before they learned to skip the flush
//! (f8ffc28's `fwdback.rs`, copied unchanged but for names): every product flushed, and no early
//! exit from the D->D passes but HMMER's own. The oracle for the tests.

#![allow(clippy::needless_range_loop, clippy::too_many_arguments, dead_code)]

use crate::dp::f4::F4;
use crate::dp::fwdback::{D_, DpRange, FMatrix, I_, M_, Xf, odds_in, row_mut, rows2, trans, xc};
use crate::float::{ftz, log, to_f32};
use crate::oprofile::{OProfile, nqf, ots, oxs};
use crate::profile::xs;

#[inline(always)]
fn fm(a: f32, b: f32) -> f32 {
    ftz(a * b)
}

#[inline(always)]
fn fdiv(a: f32, b: f32) -> f32 {
    ftz(a / b)
}

fn check(v: f32, l: usize) -> Result<(), DpRange> {
    if v.is_nan() {
        Err(DpRange::Nan)
    } else if l > 0 && v == 0.0 {
        Err(DpRange::Underflow)
    } else if v == f32::INFINITY {
        Err(DpRange::Overflow)
    } else {
        Ok(())
    }
}

// Every value in these matrices, and every parameter, is a non-negative probability or odds
// ratio, so the products use `mul_ftz_nn`.

/// D->D passes 2-4 of a Forward row (`dcv` from the end of pass 1), with HMMER's early exit
/// when `check` (M >= 100) and a pass changed nothing.
///
/// These chains are latency-bound, and the flush on every product lengthens them. Flushing
/// each contribution instead of each chain step would give the same values (the chain only
/// multiplies by tDD <= 1), but it lets subnormal floats into the chain, which x86 handles in
/// microcode without FTZ: tried on 2026-12-08, it was 20% slower.
#[inline(always)]
pub(crate) fn fwd_dd_rest(cur: &mut [[F4; 3]], tdd: &[F4], mut dcv: F4, check: bool) {
    let nq = tdd.len();
    assert!(cur.len() == nq);
    for _ in 1..4 {
        dcv = dcv.shift_in_zero();
        let mut cv = F4::zero();
        for q in 0..nq {
            let sv = dcv.plus(cur[q][D_]);
            if check {
                cv = cv.or(sv.gt_mask(cur[q][D_]));
            }
            cur[q][D_] = sv;
            dcv = dcv.mul_ftz_nn(tdd[q]);
        }
        if check && !cv.any_mask() {
            break;
        }
    }
}

/// D->D passes 2-4 of a Backward row, as [`fwd_dd_rest`] (without the early exit).
#[inline(always)]
pub(crate) fn bck_dd_rest(cur: &mut [[F4; 3]], tdd: &[F4], mut dcv: F4) {
    let nq = tdd.len();
    assert!(cur.len() == nq);
    for _ in 1..4 {
        dcv = dcv.shift_out_zero();
        for q in (0..nq).rev() {
            dcv = dcv.mul_ftz_nn(tdd[q]);
            cur[q][D_] = cur[q][D_].plus(dcv);
        }
    }
}

/// Multiplies a row by `inv` (rescaling).
#[inline(always)]
fn scale_row(cur: &mut [[F4; 3]], inv: F4) {
    for c in cur.iter_mut() {
        for v in c.iter_mut() {
            *v = v.mul_ftz_nn(inv);
        }
    }
}

/// Forward's special states carried from one row to the next.
#[derive(Clone, Copy, Debug)]
struct FwdX {
    xn: f32,
    xj: f32,
    xb: f32,
    xc: f32,
}

/// Row 0 of Forward for a target of length `l`.
#[inline(always)]
fn fwd_begin(nq: usize, xf: &Xf, l: usize, mx: &mut FMatrix, full: bool) -> FwdX {
    mx.resize(nq, l, full);
    row_mut(&mut mx.dp, nq, 0).fill([F4::zero(); 3]);
    let x = FwdX {
        xn: 1.0,
        xj: 0.0,
        xb: xf[xs::N][oxs::MOVE],
        xc: 0.0,
    };
    mx.xmx[0] = [0.0, x.xn, x.xj, x.xb, x.xc, 1.0];
    mx.totscale = 0.0;
    x
}

/// The special states of Forward row `i` from its `xe`, and the row's sparse rescaling.
/// Returns the row's special cells.
#[inline(always)]
fn fwd_specials(
    xf: &Xf,
    xe: f32,
    x: &mut FwdX,
    cur: &mut [[F4; 3]],
    totscale: &mut f32,
) -> [f32; 6] {
    let (cells, f) = fwd_specials_f(xf, xe, x, totscale);
    if let Some(f) = f {
        scale_row(cur, F4::splat(f));
    }
    cells
}

/// [`fwd_specials`] without the scaling of the DP row: returns the row's special cells and
/// the factor to scale the row by, if it is rescaled.
#[inline(always)]
fn fwd_specials_f(
    xf: &Xf,
    mut xe: f32,
    x: &mut FwdX,
    totscale: &mut f32,
) -> ([f32; 6], Option<f32>) {
    x.xn = fm(x.xn, xf[xs::N][oxs::LOOP]);
    x.xc = fm(x.xc, xf[xs::C][oxs::LOOP]) + fm(xe, xf[xs::E][oxs::MOVE]);
    x.xj = fm(x.xj, xf[xs::J][oxs::LOOP]) + fm(xe, xf[xs::E][oxs::LOOP]);
    x.xb = fm(x.xj, xf[xs::J][oxs::MOVE]) + fm(x.xn, xf[xs::N][oxs::MOVE]);

    // sparse rescaling
    let mut scale = 1.0;
    let mut f = None;
    if xe as f64 > 1.0e4 {
        x.xn = fdiv(x.xn, xe);
        x.xc = fdiv(x.xc, xe);
        x.xj = fdiv(x.xj, xe);
        x.xb = fdiv(x.xb, xe);
        f = Some(to_f32(1.0 / xe as f64));
        scale = xe;
        *totscale = to_f32(*totscale as f64 + log(xe as f64));
        xe = 1.0;
    }
    ([xe, x.xn, x.xj, x.xb, x.xc, scale], f)
}

/// Forward row `i` (residue `i`'s odds `rv`).
#[allow(clippy::needless_range_loop)] // q indexes several arrays, as in HMMER
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn fwd_row(
    tq: &[[F4; 7]],
    tdd: &[F4],
    rv: &[F4],
    check: bool,
    xf: &Xf,
    mx: &mut FMatrix,
    i: usize,
    x: &mut FwdX,
) {
    let nq = tdd.len();
    let (pr, cr) = (mx.row(i - 1), mx.row(i));
    let (prev, cur) = rows2(&mut mx.dp, nq, pr, cr);
    assert!(tq.len() == nq && prev.len() == nq && cur.len() == nq && rv.len() == nq);
    let mut dcv = F4::zero();
    let mut xev = F4::zero();
    let xbv = F4::splat(x.xb);
    let mut mpv = prev[nq - 1][M_].shift_in_zero();
    let mut dpv = prev[nq - 1][D_].shift_in_zero();
    let mut ipv = prev[nq - 1][I_].shift_in_zero();
    for q in 0..nq {
        let t = &tq[q];
        let mut sv = xbv.mul_ftz_nn(t[ots::BM]);
        sv = sv.plus(mpv.mul_ftz_nn(t[ots::MM]));
        sv = sv.plus(ipv.mul_ftz_nn(t[ots::IM]));
        sv = sv.plus(dpv.mul_ftz_nn(t[ots::DM]));
        sv = sv.mul_ftz_nn(rv[q]);
        xev = xev.plus(sv);
        [mpv, dpv, ipv] = prev[q];
        let iv = mpv.mul_ftz_nn(t[ots::MI]).plus(ipv.mul_ftz_nn(t[ots::II]));
        cur[q] = [sv, dcv, iv];
        dcv = sv.mul_ftz_nn(t[ots::MD]);
    }

    // D->D paths: one full pass adding M->D and D->D, then up to three more
    dcv = dcv.shift_in_zero();
    cur[0][D_] = F4::zero();
    for q in 0..nq {
        let d = dcv.plus(cur[q][D_]);
        cur[q][D_] = d;
        dcv = d.mul_ftz_nn(tdd[q]);
    }
    fwd_dd_rest(cur, tdd, dcv, check);
    for c in cur.iter() {
        xev = c[D_].plus(xev);
    }
    mx.xmx[i] = fwd_specials(xf, xev.hsum(), x, cur, &mut mx.totscale);
}

/// The Forward score once rows 1..=l are done.
#[inline(always)]
fn fwd_end(xf: &Xf, mx: &FMatrix, x: &FwdX, l: usize) -> Result<f32, DpRange> {
    check(x.xc, l)?;
    let end = fm(x.xc, xf[xs::C][oxs::MOVE]);
    Ok(to_f32(mx.totscale as f64 + log(end as f64)))
}

#[inline(always)]
pub(crate) fn forward_ref(
    om: &OProfile,
    rf: &[F4],
    xf: &Xf,
    dsq: &[u8],
    mx: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    let l = dsq.len();
    let nq = nqf(om.m);
    let (tq, tdd) = trans(om, nq);
    let mut x = fwd_begin(nq, xf, l, mx, full);
    for i in 1..=l {
        let rv = odds_in(rf, dsq[i - 1], nq);
        fwd_row(tq, tdd, rv, om.m >= 100, xf, mx, i, &mut x);
    }
    fwd_end(xf, mx, &x, l)
}

/// Backward's special states carried from one row to the next.
#[derive(Clone, Copy, Debug)]
struct BckX {
    xn: f32,
    xj: f32,
    xc: f32,
}

/// Backward row L. `fwd` gives the scale factors (only its special rows are read).
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn bck_begin(
    tq: &[[F4; 7]],
    tdd: &[F4],
    xf: &Xf,
    l: usize,
    fwd: &FMatrix,
    bck: &mut FMatrix,
    full: bool,
) -> BckX {
    let nq = tdd.len();
    assert!(
        l > 0 && fwd.l == l,
        "backward needs Forward's rows for the same sequence"
    );
    bck.resize(nq, l, full);
    assert!(tq.len() == nq);
    let mut xj: f32 = 0.0;
    let mut xb: f32 = 0.0;
    let mut xn: f32 = 0.0;
    let mut xc: f32 = xf[xs::C][oxs::MOVE];
    let mut xe: f32 = fm(xc, xf[xs::E][oxs::MOVE]);
    let xev = F4::splat(xe);
    let cr = bck.row(l);
    let cur = row_mut(&mut bck.dp, nq, cr);
    assert!(cur.len() == nq);
    cur.fill([xev, xev, F4::zero()]);
    let mut dpv = cur[nq - 1][D_].shift_out_zero();
    let mut dcv = F4::zero();
    for q in (0..nq).rev() {
        dcv = dpv.mul_ftz_nn(tdd[q]);
        cur[q][D_] = cur[q][D_].plus(dcv);
        dpv = cur[q][D_];
    }
    bck_dd_rest(cur, tdd, dcv);
    dcv = cur[0][D_].shift_out_zero();
    for q in (0..nq).rev() {
        cur[q][M_] = cur[q][M_].plus(dcv.mul_ftz_nn(tq[q][ots::MD]));
        dcv = cur[q][D_];
    }
    let s = fwd.xmx[l][xc::SCALE];
    if s > 1.0 {
        xe = fdiv(xe, s);
        xn = fdiv(xn, s);
        xc = fdiv(xc, s);
        xj = fdiv(xj, s);
        xb = fdiv(xb, s);
        scale_row(cur, F4::splat(to_f32(1.0 / s as f64)));
    }
    bck.totscale = to_f32(log(s as f64));
    bck.xmx[l] = [xe, xn, xj, xb, xc, s];
    BckX { xn, xj, xc }
}

/// The special states of Backward row `i` from its `xb`; returns `xe`.
#[inline(always)]
fn bck_specials(xf: &Xf, xb: f32, x: &mut BckX) -> f32 {
    x.xc = fm(x.xc, xf[xs::C][oxs::LOOP]);
    x.xj = fm(xb, xf[xs::J][oxs::MOVE]) + fm(x.xj, xf[xs::J][oxs::LOOP]);
    x.xn = fm(xb, xf[xs::N][oxs::MOVE]) + fm(x.xn, xf[xs::N][oxs::LOOP]);
    fm(x.xc, xf[xs::E][oxs::MOVE]) + fm(x.xj, xf[xs::E][oxs::LOOP])
}

/// The end of Backward row `i`: the choice of scale factor (Forward's, or its own once it
/// outgrows them), and the rescaling. Returns the row's special cells.
#[inline(always)]
fn bck_rescale(
    fwd_scale: f32,
    xb: f32,
    xe: f32,
    x: &mut BckX,
    cur: &mut [[F4; 3]],
    has_own_scales: &mut bool,
    totscale: &mut f32,
) -> [f32; 6] {
    let (cells, f) = bck_rescale_f(fwd_scale, xb, xe, x, has_own_scales, totscale);
    if let Some(f) = f {
        scale_row(cur, F4::splat(f));
    }
    cells
}

/// [`bck_rescale`] without the scaling of the DP row: returns the row's special cells and the
/// factor to scale the row by, if it is rescaled.
#[inline(always)]
fn bck_rescale_f(
    fwd_scale: f32,
    mut xb: f32,
    mut xe: f32,
    x: &mut BckX,
    has_own_scales: &mut bool,
    totscale: &mut f32,
) -> ([f32; 6], Option<f32>) {
    // Forward's scale factors are occasionally not enough [J3/119]
    if xb > 1.0e16 {
        *has_own_scales = true;
    }
    let s = if *has_own_scales {
        if xb > 1.0e4 { xb } else { 1.0 }
    } else {
        fwd_scale
    };
    let mut f = None;
    if s > 1.0 {
        xe = fdiv(xe, s);
        x.xn = fdiv(x.xn, s);
        x.xj = fdiv(x.xj, s);
        xb = fdiv(xb, s);
        x.xc = fdiv(x.xc, s);
        f = Some(to_f32(1.0 / s as f64));
        *totscale = to_f32(*totscale as f64 + log(s as f64));
    }
    ([xe, x.xn, x.xj, xb, x.xc, s], f)
}

/// Backward row `i` < L (`rv`: the odds of residue i+1).
#[allow(clippy::needless_range_loop)]
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn bck_row(
    tq: &[[F4; 7]],
    tdd: &[F4],
    rv: &[F4],
    xf: &Xf,
    fwd: &FMatrix,
    bck: &mut FMatrix,
    i: usize,
    x: &mut BckX,
) {
    let nq = tdd.len();
    let (cr, pr) = (bck.row(i), bck.row(i + 1));
    let (nxt, cur) = rows2(&mut bck.dp, nq, pr, cr);
    assert!(tq.len() == nq && nxt.len() == nq && cur.len() == nq && rv.len() == nq);
    // segment 0's vectors shifted, for k+1 of the last segment
    let mut tmmv = tq[0][ots::MM].shift_out_zero();
    let mut timv = tq[0][ots::IM].shift_out_zero();
    let mut tdmv = tq[0][ots::DM].shift_out_zero();
    let mut mpv = nxt[0][M_].mul_ftz_nn(rv[0]).shift_out_zero();
    let mut xbv = F4::zero();
    for q in (0..nq).rev() {
        let t = &tq[q];
        let ipv = nxt[q][I_];
        let iv = ipv.mul_ftz_nn(t[ots::II]).plus(mpv.mul_ftz_nn(timv));
        let dv = mpv.mul_ftz_nn(tdmv);
        let mcv = ipv.mul_ftz_nn(t[ots::MI]).plus(mpv.mul_ftz_nn(tmmv));
        mpv = nxt[q][M_].mul_ftz_nn(rv[q]);
        cur[q] = [mcv, dv, iv];
        tdmv = t[ots::DM];
        timv = t[ots::IM];
        tmmv = t[ots::MM];
        xbv = xbv.plus(mpv.mul_ftz_nn(t[ots::BM]));
    }
    let xb = xbv.hsum();
    let xe = bck_specials(xf, xb, x);
    let xev = F4::splat(xe);

    let mut dpv = cur[0][D_].plus(xev).shift_out_zero();
    let mut dcv = F4::zero();
    for q in (0..nq).rev() {
        dcv = dpv.mul_ftz_nn(tdd[q]);
        cur[q][D_] = cur[q][D_].plus(dcv.plus(xev));
        dpv = cur[q][D_];
        cur[q][M_] = cur[q][M_].plus(xev);
    }
    bck_dd_rest(cur, tdd, dcv);
    dcv = cur[0][D_].shift_out_zero();
    for q in (0..nq).rev() {
        cur[q][M_] = cur[q][M_].plus(dcv.mul_ftz_nn(tq[q][ots::MD]));
        dcv = cur[q][D_];
    }
    bck.xmx[i] = bck_rescale(
        fwd.xmx[i][xc::SCALE],
        xb,
        xe,
        x,
        cur,
        &mut bck.has_own_scales,
        &mut bck.totscale,
    );
}

/// Backward row 0 (only N and B; `rv`: the odds of residue 1) and the score.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn bck_end(
    tq: &[[F4; 7]],
    rv: &[F4],
    xf: &Xf,
    bck: &mut FMatrix,
    x: &BckX,
    l: usize,
) -> Result<f32, DpRange> {
    let nq = tq.len();
    let r1 = bck.row(1);
    let row1 = row_mut(&mut bck.dp, nq, r1);
    assert!(row1.len() == nq && rv.len() == nq);
    let mut xbv = F4::zero();
    for q in 0..nq {
        let mpv = row1[q][M_].mul_ftz_nn(rv[q]);
        xbv = xbv.plus(mpv.mul_ftz_nn(tq[q][ots::BM]));
    }
    let xb = xbv.hsum();
    let xn = fm(xb, xf[xs::N][oxs::MOVE]) + fm(x.xn, xf[xs::N][oxs::LOOP]);
    // (DP row 0 is left as it was: HMMER zeroes it only in debugging builds, and decoding
    // overwrites it)
    bck.xmx[0] = [0.0, xn, 0.0, xb, 0.0, 1.0];
    check(xn, l)?;
    Ok(to_f32(bck.totscale as f64 + log(xn as f64)))
}

#[inline(always)]
pub(crate) fn backward_ref(
    om: &OProfile,
    rf: &[F4],
    xf: &Xf,
    dsq: &[u8],
    fwd: &FMatrix,
    bck: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    let l = dsq.len();
    let nq = nqf(om.m);
    let (tq, tdd) = trans(om, nq);
    let mut x = bck_begin(tq, tdd, xf, l, fwd, bck, full);
    for i in (1..l).rev() {
        let rv = odds_in(rf, dsq[i], nq); // residue i+1
        bck_row(tq, tdd, rv, xf, fwd, bck, i, &mut x);
    }
    bck_end(tq, odds_in(rf, dsq[0], nq), xf, bck, &x, l)
}
