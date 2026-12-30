//! Forward, Backward and posterior decoding as `hmmalign` runs them: HMMER's SSE kernels
//! (`impl_sse/fwdback.c`, `impl_sse/decoding.c`) in IEEE arithmetic, without flush to zero.
//!
//! The search programs call `impl_Init()`, which sets FTZ and DAZ, and mmhm's kernels in
//! [`crate::dp`] flush every product to match. `hmmalign` never calls it, so its products keep
//! their subnormal values, and these copies multiply plainly. Everything else (the order of
//! every sum, the sparse rescaling, the D->D passes) is as in [`crate::dp::fwdback`] and
//! [`crate::dp::decoding`]. Decoding and the optimal accuracy fill run in one pass, a copy of
//! [`crate::dp::optacc::decoding_optacc`] with plain products (the fill itself only adds,
//! compares and masks); the traceback is the search programs' own.

// kernels behind align::trace (their only caller outside this module's tests); not API
#![doc(hidden)]

use crate::dp::f4::F4;
use crate::dp::fwdback::{DpRange, FMatrix, odds_in, row_mut, rows2, trans, tvec, xc};
use crate::oprofile::{OProfile, nqf, ots, oxs};
use crate::profile::xs;

const M_: usize = 0;
const D_: usize = 1;
const I_: usize = 2;

/// `_mm_mul_ps` with the C library's default floating-point environment (no FTZ, no DAZ).
#[inline(always)]
fn mul(a: F4, b: F4) -> F4 {
    #[cfg(x86simd)]
    {
        // SAFETY: SSE is part of the x86_64 baseline; the intrinsic touches no memory.
        unsafe { F4::from_raw(std::arch::x86_64::_mm_mul_ps(a.raw(), b.raw())) }
    }
    #[cfg(not(x86simd))]
    {
        let (x, y) = (a.to_array(), b.to_array());
        F4::from_array([x[0] * y[0], x[1] * y[1], x[2] * y[2], x[3] * y[3]])
    }
}

/// `1.0 / x` in double, stored as a float (C's `float f = 1.0 / x`).
#[inline(always)]
fn recip(x: f32) -> f32 {
    (1.0 / x as f64) as f32
}

fn check(v: f32, l: usize, what: &'static str) -> Result<(), (DpRange, &'static str)> {
    if v.is_nan() {
        Err((DpRange::Nan, what))
    } else if l > 0 && v == 0.0 {
        Err((DpRange::Underflow, what))
    } else if v == f32::INFINITY {
        Err((DpRange::Overflow, what))
    } else {
        Ok(())
    }
}

/// HMMER's message for a Forward or Backward range error (`fwdback.c`), which `hmmalign`
/// doesn't catch: the default exception handler aborts the program with it.
pub fn range_message(e: DpRange, what: &str) -> String {
    match e {
        DpRange::Nan => format!("{what} score is NaN"),
        DpRange::Underflow => format!("{what} score underflow (is 0.0)"),
        DpRange::Overflow => format!("{what} score overflow (is infinity)"),
    }
}

fn scale_row(cur: &mut [[F4; 3]], inv: F4) {
    for c in cur.iter_mut() {
        for v in c.iter_mut() {
            *v = mul(*v, inv);
        }
    }
}

/// `p7_Forward`: the full Forward matrix of `dsq` (digital residues, unpadded) into `mx`.
/// `Err` where HMMER raises `eslERANGE` (the matrix is filled all the same).
#[allow(clippy::needless_range_loop)] // q indexes several arrays, as in HMMER
pub fn forward(om: &OProfile, dsq: &[u8], mx: &mut FMatrix) -> Result<(), (DpRange, &'static str)> {
    let l = dsq.len();
    let nq = nqf(om.m);
    let (tq, tdd) = trans(om, nq);
    let xf = &om.xf;
    let check_dd = om.m >= 100;
    mx.resize(nq, l, true);
    row_mut(&mut mx.dp, nq, 0).fill([F4::zero(); 3]);
    let mut xn: f32 = 1.0;
    let mut xj: f32 = 0.0;
    let mut xb: f32 = xf[xs::N][oxs::MOVE];
    let mut xcc: f32 = 0.0;
    mx.xmx[0] = [0.0, xn, xj, xb, xcc, 1.0];
    mx.totscale = 0.0;
    for i in 1..=l {
        let rv = odds_in(&om.rf4, dsq[i - 1], nq);
        let (prev, cur) = rows2(&mut mx.dp, nq, i - 1, i);
        assert!(tq.len() == nq && prev.len() == nq && cur.len() == nq && rv.len() == nq);
        let mut dcv = F4::zero();
        let mut xev = F4::zero();
        let xbv = F4::splat(xb);
        let mut mpv = prev[nq - 1][M_].shift_in_zero();
        let mut dpv = prev[nq - 1][D_].shift_in_zero();
        let mut ipv = prev[nq - 1][I_].shift_in_zero();
        for q in 0..nq {
            let t = &tq[q];
            let mut sv = mul(xbv, t[ots::BM]);
            sv = sv.plus(mul(mpv, t[ots::MM]));
            sv = sv.plus(mul(ipv, t[ots::IM]));
            sv = sv.plus(mul(dpv, t[ots::DM]));
            sv = mul(sv, rv[q]);
            xev = xev.plus(sv);
            [mpv, dpv, ipv] = prev[q];
            let iv = mul(mpv, t[ots::MI]).plus(mul(ipv, t[ots::II]));
            cur[q] = [sv, dcv, iv];
            dcv = mul(sv, t[ots::MD]);
        }
        // D->D paths: one full pass adding M->D and D->D, then up to three more, stopping
        // early (M >= 100) when a pass changes nothing
        dcv = dcv.shift_in_zero();
        cur[0][D_] = F4::zero();
        for q in 0..nq {
            let d = dcv.plus(cur[q][D_]);
            cur[q][D_] = d;
            dcv = mul(d, tdd[q]);
        }
        for _ in 1..4 {
            dcv = dcv.shift_in_zero();
            let mut cv = F4::zero();
            for q in 0..nq {
                let sv = dcv.plus(cur[q][D_]);
                if check_dd {
                    cv = cv.or(sv.gt_mask(cur[q][D_]));
                }
                cur[q][D_] = sv;
                dcv = mul(dcv, tdd[q]);
            }
            if check_dd && !cv.any_mask() {
                break;
            }
        }
        for c in cur.iter() {
            xev = c[D_].plus(xev);
        }
        let mut xe = xev.hsum();
        xn *= xf[xs::N][oxs::LOOP];
        xcc = xcc * xf[xs::C][oxs::LOOP] + xe * xf[xs::E][oxs::MOVE];
        xj = xj * xf[xs::J][oxs::LOOP] + xe * xf[xs::E][oxs::LOOP];
        xb = xj * xf[xs::J][oxs::MOVE] + xn * xf[xs::N][oxs::MOVE];
        // sparse rescaling
        let mut scale = 1.0;
        if xe as f64 > 1.0e4 {
            xn /= xe;
            xcc /= xe;
            xj /= xe;
            xb /= xe;
            scale_row(cur, F4::splat(recip(xe)));
            scale = xe;
            mx.totscale = (mx.totscale as f64 + (xe as f64).ln()) as f32;
            xe = 1.0;
        }
        mx.xmx[i] = [xe, xn, xj, xb, xcc, scale];
    }
    check(xcc, l, "forward")
}

/// `p7_Backward`: the full Backward matrix into `bck`, with `fwd`'s scale factors unless it
/// outgrows them (`has_own_scales`). `Err` where HMMER raises `eslERANGE`.
#[allow(clippy::needless_range_loop)]
pub fn backward(
    om: &OProfile,
    dsq: &[u8],
    fwd: &FMatrix,
    bck: &mut FMatrix,
) -> Result<(), (DpRange, &'static str)> {
    let l = dsq.len();
    let nq = nqf(om.m);
    assert!(
        l > 0 && fwd.l == l,
        "backward needs Forward's rows for the same sequence"
    );
    let (tq, tdd) = trans(om, nq);
    let xf = &om.xf;
    bck.resize(nq, l, true);
    assert!(tq.len() == nq && tdd.len() == nq);

    // row L
    let mut xj: f32 = 0.0;
    let mut xb: f32 = 0.0;
    let mut xn: f32 = 0.0;
    let mut xcc: f32 = xf[xs::C][oxs::MOVE];
    let mut xe: f32 = xcc * xf[xs::E][oxs::MOVE];
    {
        let xev = F4::splat(xe);
        let cur = row_mut(&mut bck.dp, nq, l);
        cur.fill([xev, xev, F4::zero()]);
        let mut dpv = cur[nq - 1][D_].shift_out_zero();
        let mut dcv = F4::zero();
        for q in (0..nq).rev() {
            dcv = mul(dpv, tdd[q]);
            cur[q][D_] = cur[q][D_].plus(dcv);
            dpv = cur[q][D_];
        }
        dd_rest(cur, tdd, dcv);
        dcv = cur[0][D_].shift_out_zero();
        for q in (0..nq).rev() {
            cur[q][M_] = cur[q][M_].plus(mul(dcv, tq[q][ots::MD]));
            dcv = cur[q][D_];
        }
        let s = fwd.xmx[l][xc::SCALE];
        if s > 1.0 {
            xe /= s;
            xn /= s;
            xcc /= s;
            xj /= s;
            xb /= s;
            scale_row(cur, F4::splat(recip(s)));
        }
        bck.totscale = (s as f64).ln() as f32;
        bck.xmx[l] = [xe, xn, xj, xb, xcc, s];
    }

    // rows L-1 .. 1
    for i in (1..l).rev() {
        let rv = odds_in(&om.rf4, dsq[i], nq); // residue i+1
        let (nxt, cur) = rows2(&mut bck.dp, nq, i + 1, i);
        assert!(nxt.len() == nq && cur.len() == nq && rv.len() == nq);
        let mut tmmv = tq[0][ots::MM].shift_out_zero();
        let mut timv = tq[0][ots::IM].shift_out_zero();
        let mut tdmv = tq[0][ots::DM].shift_out_zero();
        let mut mpv = mul(nxt[0][M_], rv[0]).shift_out_zero();
        let mut xbv = F4::zero();
        for q in (0..nq).rev() {
            let t = &tq[q];
            let ipv = nxt[q][I_];
            let iv = mul(ipv, t[ots::II]).plus(mul(mpv, timv));
            let dv = mul(mpv, tdmv);
            let mcv = mul(ipv, t[ots::MI]).plus(mul(mpv, tmmv));
            mpv = mul(nxt[q][M_], rv[q]);
            cur[q] = [mcv, dv, iv];
            tdmv = t[ots::DM];
            timv = t[ots::IM];
            tmmv = t[ots::MM];
            xbv = xbv.plus(mul(mpv, t[ots::BM]));
        }
        xb = xbv.hsum();
        xcc *= xf[xs::C][oxs::LOOP];
        xj = xb * xf[xs::J][oxs::MOVE] + xj * xf[xs::J][oxs::LOOP];
        xn = xb * xf[xs::N][oxs::MOVE] + xn * xf[xs::N][oxs::LOOP];
        xe = xcc * xf[xs::E][oxs::MOVE] + xj * xf[xs::E][oxs::LOOP];
        let xev = F4::splat(xe);

        let mut dpv = cur[0][D_].plus(xev).shift_out_zero();
        let mut dcv = F4::zero();
        for q in (0..nq).rev() {
            dcv = mul(dpv, tdd[q]);
            cur[q][D_] = cur[q][D_].plus(dcv.plus(xev));
            dpv = cur[q][D_];
            cur[q][M_] = cur[q][M_].plus(xev);
        }
        dd_rest(cur, tdd, dcv);
        dcv = cur[0][D_].shift_out_zero();
        for q in (0..nq).rev() {
            cur[q][M_] = cur[q][M_].plus(mul(dcv, tq[q][ots::MD]));
            dcv = cur[q][D_];
        }
        // Forward's scale factors are occasionally not enough [J3/119]
        if xb > 1.0e16 {
            bck.has_own_scales = true;
        }
        let s = if bck.has_own_scales {
            if xb > 1.0e4 { xb } else { 1.0 }
        } else {
            fwd.xmx[i][xc::SCALE]
        };
        if s > 1.0 {
            xe /= s;
            xn /= s;
            xj /= s;
            xb /= s;
            xcc /= s;
            scale_row(cur, F4::splat(recip(s)));
            bck.totscale = (bck.totscale as f64 + (s as f64).ln()) as f32;
        }
        bck.xmx[i] = [xe, xn, xj, xb, xcc, s];
    }

    // row 0: only N and B
    let rv = odds_in(&om.rf4, dsq[0], nq);
    let row1 = row_mut(&mut bck.dp, nq, 1);
    assert!(row1.len() == nq && rv.len() == nq);
    let mut xbv = F4::zero();
    for q in 0..nq {
        let mpv = mul(row1[q][M_], rv[q]);
        xbv = xbv.plus(mul(mpv, tq[q][ots::BM]));
    }
    let xb = xbv.hsum();
    let xn = xb * xf[xs::N][oxs::MOVE] + xn * xf[xs::N][oxs::LOOP];
    bck.xmx[0] = [0.0, xn, 0.0, xb, 0.0, 1.0];
    check(xn, l, "backward")
}

/// D->D passes 2-4 of a Backward row.
fn dd_rest(cur: &mut [[F4; 3]], tdd: &[F4], mut dcv: F4) {
    let nq = tdd.len();
    assert!(cur.len() == nq);
    for _ in 1..4 {
        dcv = dcv.shift_out_zero();
        for q in (0..nq).rev() {
            dcv = mul(dcv, tdd[q]);
            cur[q][D_] = cur[q][D_].plus(dcv);
        }
    }
}

/// `p7_Decoding(om, fwd, bck, bck)`: `bck` becomes the posterior probabilities of M and I (D
/// zero), and of N, J and C in the special rows. `Err` where HMMER returns `eslERANGE` (the
/// product of the scale factors overflowed: Backward chose its own and they ran away).
pub fn decoding(om: &OProfile, fwd: &FMatrix, bck: &mut FMatrix) -> Result<(), DpRange> {
    let l = fwd.l;
    let nq = nqf(om.m);
    assert!(fwd.full && bck.full && bck.l == l && bck.q == nq);
    let xf = &om.xf;
    let mut sp: f32 = recip(bck.xmx[0][xc::N]);
    for q in 0..nq {
        let c = bck.at(0, q);
        bck.dp[c..c + 3].fill(F4::zero());
    }
    for v in &mut bck.xmx[0][..5] {
        *v = 0.0;
    }
    for i in 1..=l {
        let totr = F4::splat(sp * fwd.xmx[i][xc::SCALE]);
        for q in 0..nq {
            let c = bck.at(i, q);
            bck.dp[c] = mul(mul(fwd.dp[c], bck.dp[c]), totr);
            bck.dp[c + 1] = F4::zero();
            bck.dp[c + 2] = mul(mul(fwd.dp[c + 2], bck.dp[c + 2]), totr);
        }
        let (f0, b) = (&fwd.xmx[i - 1], &mut bck.xmx[i]);
        let post = |s: usize, t: usize, b: &[f32; 6]| f0[s] * b[s] * xf[t][oxs::LOOP] * sp;
        let (n, j, c) = (
            post(xc::N, xs::N, b),
            post(xc::J, xs::J, b),
            post(xc::C, xs::C, b),
        );
        b[xc::E] = 0.0;
        b[xc::N] = n;
        b[xc::J] = j;
        b[xc::C] = c;
        b[xc::B] = 0.0;
        if bck.has_own_scales {
            sp *= fwd.xmx[i][xc::SCALE] / bck.xmx[i][xc::SCALE];
        }
    }
    if sp.is_infinite() {
        Err(DpRange::Overflow)
    } else {
        Ok(())
    }
}

/// [`decoding`] of `bck` (with `fwd`), then the optimal accuracy fill
/// ([`crate::dp::optacc::optimal_accuracy`]) of the posteriors into `fwd`, in one pass over the
/// rows, as [`crate::dp::optacc::decoding_optacc`] does it for the search programs but without
/// flush to zero: each row's posteriors are made as its alignment row needs them, while
/// Forward's row is still in cache. Leaves both matrices, and returns the score, bit for bit as
/// the two passes would; `Err` where decoding would fail (the alignment is then meaningless).
#[allow(clippy::needless_range_loop)]
pub fn decoding_optacc(
    om: &OProfile,
    fwd: &mut FMatrix,
    bck: &mut FMatrix,
) -> Result<f32, DpRange> {
    let l = fwd.l;
    let nq = nqf(om.m);
    assert!(fwd.full && bck.full && bck.l == l && bck.q == nq && fwd.q == nq);
    let xf = &om.xf;
    let n3 = 3 * nq;
    let mut sp: f32 = recip(bck.xmx[0][xc::N]);
    bck.dp[..n3].fill(F4::zero());
    for v in &mut bck.xmx[0][..5] {
        *v = 0.0;
    }
    // Forward's specials of the previous row (decoding needs them after the fill overwrote it)
    let mut fprev = fwd.xmx[0];
    fwd.resize(nq, l, true);
    let tfv = tvec(om);
    let inf = F4::splat(f32::NEG_INFINITY);
    fwd.dp[..n3].fill(inf);
    {
        let x0 = &mut fwd.xmx[0];
        x0[xc::E] = f32::NEG_INFINITY;
        x0[xc::N] = 0.0;
        x0[xc::J] = f32::NEG_INFINITY;
        x0[xc::B] = 0.0;
        x0[xc::C] = f32::NEG_INFINITY;
    }
    let (tq, _) = tfv[..7 * nq].as_chunks::<7>();
    let tdd = &tfv[7 * nq..8 * nq];
    for i in 1..=l {
        // decoding of row i: the special states, then the scale product for row i+1
        let totr = F4::splat(sp * fwd.xmx[i][xc::SCALE]);
        {
            let b = &mut bck.xmx[i];
            let post = |s: usize, t: usize, b: &[f32; 6]| fprev[s] * b[s] * xf[t][oxs::LOOP] * sp;
            let (n, j, c) = (
                post(xc::N, xs::N, b),
                post(xc::J, xs::J, b),
                post(xc::C, xs::C, b),
            );
            b[xc::E] = 0.0;
            b[xc::N] = n;
            b[xc::J] = j;
            b[xc::C] = c;
            b[xc::B] = 0.0;
        }
        if bck.has_own_scales {
            sp *= fwd.xmx[i][xc::SCALE] / bck.xmx[i][xc::SCALE];
        }
        fprev = fwd.xmx[i];

        // the main states' posteriors of row i, and the alignment row over Forward's
        let (before, rest) = fwd.dp.split_at_mut(i * n3);
        let (prev, _) = before[(i - 1) * n3..].as_chunks::<3>();
        let (cur, _) = rest[..n3].as_chunks_mut::<3>();
        let (pp, _) = bck.dp[i * n3..(i + 1) * n3].as_chunks_mut::<3>();
        assert!(prev.len() == nq && cur.len() == nq && pp.len() == nq && tq.len() == nq);
        let mut dcv = inf;
        let mut xev = inf;
        let xbv = F4::splat(fwd.xmx[i - 1][xc::B]);
        let mut mpv = prev[nq - 1][M_].shift_in(inf);
        let mut dpv = prev[nq - 1][D_].shift_in(inf);
        let mut ipv = prev[nq - 1][I_].shift_in(inf);
        for q in 0..nq {
            let t = &tq[q];
            let pm = mul(mul(cur[q][M_], pp[q][M_]), totr);
            let pi = mul(mul(cur[q][I_], pp[q][I_]), totr);
            pp[q] = [pm, F4::zero(), pi];
            let mut sv = t[ots::BM].gt0_and(xbv);
            sv = sv.max(t[ots::MM].gt0_and(mpv));
            sv = sv.max(t[ots::IM].gt0_and(ipv));
            sv = sv.max(t[ots::DM].gt0_and(dpv));
            sv = sv.plus(pm);
            xev = xev.max(sv);
            [mpv, dpv, ipv] = prev[q];
            let dnext = t[ots::MD].gt0_and(sv);
            let mut iv = t[ots::MI].gt0_and(mpv);
            iv = iv.max(t[ots::II].gt0_and(ipv));
            cur[q] = [sv, dcv, iv.plus(pi)];
            dcv = dnext;
        }
        dcv = dcv.shift_in(inf);
        for q in 0..nq {
            cur[q][D_] = dcv.max(cur[q][D_]);
            dcv = tdd[q].gt0_and(cur[q][D_]);
        }
        for _ in 1..4 {
            dcv = dcv.shift_in(inf);
            for q in 0..nq {
                cur[q][D_] = dcv.max(cur[q][D_]);
                dcv = tdd[q].gt0_and(dcv);
            }
        }
        for c in cur.iter() {
            xev = xev.max(c[D_]);
        }
        let prev_x = fwd.xmx[i - 1];
        oa_specials(om, xev.hmax(), &prev_x, &bck.xmx[i], &mut fwd.xmx[i]);
    }
    if sp.is_infinite() {
        Err(DpRange::Overflow)
    } else {
        Ok(fwd.xmx[l][xc::C])
    }
}

/// The alignment's special cells of row i (`oa_specials` of [`crate::dp::optacc`]): from its E
/// (`e`), its specials of row i-1 (`prev`) and the posteriors of the special states (`ppx`).
#[inline(always)]
fn oa_specials(om: &OProfile, e: f32, prev: &[f32; 6], ppx: &[f32; 6], x: &mut [f32; 6]) {
    let xf = &om.xf;
    let on = |s: usize, t: usize| xf[s][t] != 0.0;
    let fmax = |a: f32, b: f32| if a > b { a } else { b };
    let j = fmax(
        if on(xs::J, oxs::LOOP) {
            prev[xc::J] + ppx[xc::J]
        } else {
            0.0
        },
        if on(xs::E, oxs::LOOP) { e } else { 0.0 },
    );
    let c = fmax(
        if on(xs::C, oxs::LOOP) {
            prev[xc::C] + ppx[xc::C]
        } else {
            0.0
        },
        if on(xs::E, oxs::MOVE) { e } else { 0.0 },
    );
    let n = if on(xs::N, oxs::LOOP) {
        prev[xc::N] + ppx[xc::N]
    } else {
        0.0
    };
    let b = fmax(
        if on(xs::N, oxs::MOVE) { n } else { 0.0 },
        if on(xs::J, oxs::MOVE) { j } else { 0.0 },
    );
    x[xc::E] = e;
    x[xc::J] = j;
    x[xc::C] = c;
    x[xc::N] = n;
    x[xc::B] = b;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::optacc::optimal_accuracy;
    use crate::seqfile::read_fasta;
    use crate::{Bg, HmmReader, Mode, Profile};

    fn data(p: &str) -> String {
        let d = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        d.join(p).to_str().unwrap().to_string()
    }

    fn bits(m: &FMatrix) -> (Vec<[u32; 4]>, Vec<[u32; 6]>) {
        let n = (m.l + 1) * 3 * m.q;
        (
            m.dp[..n]
                .iter()
                .map(|v| v.to_array().map(f32::to_bits))
                .collect(),
            m.xmx[..=m.l].iter().map(|x| x.map(f32::to_bits)).collect(),
        )
    }

    /// The fused pass leaves both matrices and the score as decoding then the optimal accuracy
    /// fill do, bit for bit, in unihit local mode as hmmalign runs them: subnormal products
    /// (te_hat42), decoding overflows (fn3's tandem copies), and plain cases.
    #[test]
    fn fused_decoding_and_alignment_match_separate() {
        let (mut n, mut overflow, mut own) = (0, 0, 0);
        for (mpath, spath) in [
            ("models/globins4.hmm", "seqs/globins45.fa"),
            ("models/fn3.hmm", "align/fn3_tandem.fa"),
            ("models/fn3.hmm", "seqs/7LESS_DROME.fa"),
            ("models/te_hat42.hmm", "seqs/te_subnormal.fa"),
            ("models/MADE1.hmm", "align/made1_emit.fa"),
            ("models/Pkinase.hmm", "align/pkinase_emit.fa"),
        ] {
            let hmm = HmmReader::open(data(mpath))
                .unwrap()
                .read_all()
                .unwrap()
                .remove(0);
            let bg = Bg::new(hmm.alphabet);
            let gm = Profile::config(&hmm, &bg, 100, Mode::UniLocal);
            let mut om = OProfile::convert(&gm);
            for s in read_fasta(&data(spath), hmm.alphabet)
                .unwrap()
                .iter()
                .take(12)
            {
                let dsq = &s.dsq[..s.dsq.len().min(1500)];
                if dsq.is_empty() {
                    continue;
                }
                om.reconfig_length(dsq.len());
                let (mut f, mut b) = (FMatrix::new(), FMatrix::new());
                if forward(&om, dsq, &mut f).is_err() || backward(&om, dsq, &f, &mut b).is_err() {
                    continue;
                }
                own += b.has_own_scales as usize;
                let (mut f2, mut b2) = (f.clone(), b.clone());
                let want = decoding(&om, &f, &mut b).map(|_| optimal_accuracy(&om, &b, &mut f));
                let got = decoding_optacc(&om, &mut f2, &mut b2);
                let what = format!("{} {}", hmm.name, s.name);
                match (want, got) {
                    (Ok(a), Ok(c)) => {
                        assert_eq!(a.to_bits(), c.to_bits(), "{what}: score");
                        assert_eq!(bits(&b), bits(&b2), "{what}: posteriors");
                        assert_eq!(bits(&f), bits(&f2), "{what}: alignment matrix");
                    }
                    (Err(_), Err(_)) => overflow += 1,
                    (a, c) => panic!("{what}: {a:?} vs {c:?}"),
                }
                n += 1;
            }
        }
        assert!(
            n >= 30 && overflow >= 3 && own >= 3,
            "{n} cases, {overflow} overflowed, {own} own scales"
        );
    }
}
