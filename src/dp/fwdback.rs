//! Forward and Backward in probability space with sparse rescaling (`impl_sse/fwdback.c`), in
//! HMMER's 4-lane striped order so that every sum is formed as HMMER forms it.
//!
//! With `full = false` these are `p7_ForwardParser` / `p7_BackwardParser`: two DP rows, but the
//! special states of every row, which is all domain decoding needs. With `full = true` they
//! are `p7_Forward` / `p7_Backward`, keeping every row for posterior decoding and traceback.

use crate::dp::f4::F4;
use crate::float::{ftz, log, to_f32};
use crate::oprofile::{OProfile, nqf, ots, oxs};
use crate::profile::xs;

/// Special-state cells per row (`p7X_NXCELLS`): E N J B C and the row's scale factor.
pub mod xc {
    pub const E: usize = 0;
    pub const N: usize = 1;
    pub const J: usize = 2;
    pub const B: usize = 3;
    pub const C: usize = 4;
    pub const SCALE: usize = 5;
}

/// A striped float DP matrix (`P7_OMX`'s float part): per row, `Q` vectors each of M, D and I
/// (interleaved by q, as HMMER's `MMO/DMO/IMO`), and the special states of rows 0..=L.
#[derive(Clone, Debug, Default)]
pub struct FMatrix {
    /// Vectors per row segment (`p7O_NQF(M)`).
    pub q: usize,
    /// Rows held: 2 for a parser, L+1 for a full matrix.
    pub rows: usize,
    /// Whether all rows are held.
    pub full: bool,
    /// Sequence length of the last fill.
    pub l: usize,
    pub dp: Vec<F4>,
    /// Special states per row 0..=L.
    pub xmx: Vec<[f32; 6]>,
    /// Log of the product of all scale factors.
    pub totscale: f32,
    /// Backward only: it outgrew Forward's scale factors and chose its own.
    pub has_own_scales: bool,
}

impl FMatrix {
    pub fn new() -> FMatrix {
        FMatrix::default()
    }

    pub(crate) fn resize(&mut self, q: usize, l: usize, full: bool) {
        self.q = q;
        self.l = l;
        self.full = full;
        self.rows = if full { l + 1 } else { 2 };
        let n = self.rows * 3 * q;
        if self.dp.len() < n {
            self.dp.resize(n, F4::zero());
        }
        if self.xmx.len() < l + 1 {
            self.xmx.resize(l + 1, [0.0; 6]);
        }
        self.has_own_scales = false;
    }

    /// The stored row holding sequence row `i`.
    #[inline(always)]
    fn row(&self, i: usize) -> usize {
        if self.full { i } else { i & 1 }
    }

    /// Index of row `r`'s M vector at segment `q` (D and I follow).
    #[inline(always)]
    pub fn at(&self, r: usize, q: usize) -> usize {
        (r * self.q + q) * 3
    }

    /// Sequence row `i`'s M, D, I vectors at segment `q` (full matrices).
    #[inline(always)]
    pub fn mdi(&self, i: usize, q: usize) -> [F4; 3] {
        let a = self.at(self.row(i), q);
        [self.dp[a], self.dp[a + 1], self.dp[a + 2]]
    }
}

/// Forward or Backward failed in a way HMMER reports as `eslERANGE`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DpRange {
    Nan,
    Underflow,
    Overflow,
}

const M_: usize = 0;
const D_: usize = 1;
const I_: usize = 2;

/// The transition vectors: 7 per segment (`ots` order), then the Q DD vectors.
fn tvec(om: &OProfile) -> Vec<F4> {
    om.tfv
        .as_chunks::<4>()
        .0
        .iter()
        .map(|c| F4::from_array(*c))
        .collect()
}

#[inline(always)]
fn rvec(om: &OProfile, x: u8, q: usize) -> F4 {
    let nq = nqf(om.m);
    let o = (x as usize * nq + q) * 4;
    F4::from_array(om.rfv[o..o + 4].try_into().unwrap())
}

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

/// `forward_engine`: the Forward score in nats.
#[allow(clippy::needless_range_loop)] // q indexes several arrays, as in HMMER
pub fn forward(om: &OProfile, dsq: &[u8], mx: &mut FMatrix, full: bool) -> Result<f32, DpRange> {
    let l = dsq.len();
    let nq = nqf(om.m);
    mx.resize(nq, l, full);
    let tfv = tvec(om);
    let xf = &om.xf;

    for q in 0..nq {
        let a = mx.at(0, q);
        mx.dp[a + M_] = F4::zero();
        mx.dp[a + D_] = F4::zero();
        mx.dp[a + I_] = F4::zero();
    }
    let mut xe: f32;
    let mut xn: f32 = 1.0;
    let mut xj: f32 = 0.0;
    let mut xb: f32 = xf[xs::N][oxs::MOVE];
    let mut xc: f32 = 0.0;
    mx.xmx[0] = [0.0, xn, xj, xb, xc, 1.0];
    mx.totscale = 0.0;

    for i in 1..=l {
        let (pr, cr) = (mx.row(i - 1), mx.row(i));
        let x = dsq[i - 1];
        let mut dcv = F4::zero();
        let mut xev = F4::zero();
        let xbv = F4::splat(xb);
        let last = mx.at(pr, nq - 1);
        let mut mpv = mx.dp[last + M_].shift_in_zero();
        let mut dpv = mx.dp[last + D_].shift_in_zero();
        let mut ipv = mx.dp[last + I_].shift_in_zero();
        for q in 0..nq {
            let t = &tfv[q * 7..q * 7 + 7];
            let mut sv = xbv.mul_ftz(t[ots::BM]);
            sv = sv.plus(mpv.mul_ftz(t[ots::MM]));
            sv = sv.plus(ipv.mul_ftz(t[ots::IM]));
            sv = sv.plus(dpv.mul_ftz(t[ots::DM]));
            sv = sv.mul_ftz(rvec(om, x, q));
            xev = xev.plus(sv);
            let p = mx.at(pr, q);
            mpv = mx.dp[p + M_];
            dpv = mx.dp[p + D_];
            ipv = mx.dp[p + I_];
            let c = mx.at(cr, q);
            mx.dp[c + M_] = sv;
            mx.dp[c + D_] = dcv;
            dcv = sv.mul_ftz(t[ots::MD]);
            mx.dp[c + I_] = mpv.mul_ftz(t[ots::MI]).plus(ipv.mul_ftz(t[ots::II]));
        }

        // D->D paths: one full pass adding M->D and D->D, then up to three more
        let tdd = &tfv[7 * nq..8 * nq];
        dcv = dcv.shift_in_zero();
        let c0 = mx.at(cr, 0);
        mx.dp[c0 + D_] = F4::zero();
        for q in 0..nq {
            let c = mx.at(cr, q) + D_;
            mx.dp[c] = dcv.plus(mx.dp[c]);
            dcv = mx.dp[c].mul_ftz(tdd[q]);
        }
        if om.m < 100 {
            for _ in 1..4 {
                dcv = dcv.shift_in_zero();
                for q in 0..nq {
                    let c = mx.at(cr, q) + D_;
                    mx.dp[c] = dcv.plus(mx.dp[c]);
                    dcv = dcv.mul_ftz(tdd[q]);
                }
            }
        } else {
            for _ in 1..4 {
                dcv = dcv.shift_in_zero();
                let mut changed = false;
                for q in 0..nq {
                    let c = mx.at(cr, q) + D_;
                    let sv = dcv.plus(mx.dp[c]);
                    changed |= sv.any_gt(mx.dp[c]);
                    mx.dp[c] = sv;
                    dcv = dcv.mul_ftz(tdd[q]);
                }
                if !changed {
                    break;
                }
            }
        }
        for q in 0..nq {
            xev = mx.dp[mx.at(cr, q) + D_].plus(xev);
        }

        xe = xev.hsum();
        xn = fm(xn, xf[xs::N][oxs::LOOP]);
        xc = fm(xc, xf[xs::C][oxs::LOOP]) + fm(xe, xf[xs::E][oxs::MOVE]);
        xj = fm(xj, xf[xs::J][oxs::LOOP]) + fm(xe, xf[xs::E][oxs::LOOP]);
        xb = fm(xj, xf[xs::J][oxs::MOVE]) + fm(xn, xf[xs::N][oxs::MOVE]);

        // sparse rescaling
        let mut scale = 1.0;
        if xe as f64 > 1.0e4 {
            xn = fdiv(xn, xe);
            xc = fdiv(xc, xe);
            xj = fdiv(xj, xe);
            xb = fdiv(xb, xe);
            let inv = F4::splat(to_f32(1.0 / xe as f64));
            for q in 0..nq {
                let c = mx.at(cr, q);
                mx.dp[c + M_] = mx.dp[c + M_].mul_ftz(inv);
                mx.dp[c + D_] = mx.dp[c + D_].mul_ftz(inv);
                mx.dp[c + I_] = mx.dp[c + I_].mul_ftz(inv);
            }
            scale = xe;
            mx.totscale = to_f32(mx.totscale as f64 + log(xe as f64));
            xe = 1.0;
        }
        mx.xmx[i] = [xe, xn, xj, xb, xc, scale];
    }

    check(xc, l)?;
    let end = fm(xc, xf[xs::C][oxs::MOVE]);
    Ok(to_f32(mx.totscale as f64 + log(end as f64)))
}

/// `backward_engine`: the Backward score in nats. Uses `fwd`'s scale factors (only its special
/// rows are read), unless Backward outgrows them and switches to its own (`has_own_scales`).
#[allow(clippy::needless_range_loop)]
pub fn backward(
    om: &OProfile,
    dsq: &[u8],
    fwd: &FMatrix,
    bck: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    let l = dsq.len();
    let nq = nqf(om.m);
    assert!(
        l > 0 && fwd.l == l,
        "backward needs Forward's rows for the same sequence"
    );
    bck.resize(nq, l, full);
    let tfv = tvec(om);
    let xf = &om.xf;
    let t = |q: usize, s: usize| tfv[q * 7 + s];
    let tdd = &tfv[7 * nq..8 * nq];

    // row L
    let mut xj: f32 = 0.0;
    let mut xb: f32 = 0.0;
    let mut xn: f32 = 0.0;
    let mut xc: f32 = xf[xs::C][oxs::MOVE];
    let mut xe: f32 = fm(xc, xf[xs::E][oxs::MOVE]);
    let mut xev = F4::splat(xe);
    let cr = bck.row(l);
    for q in 0..nq {
        let c = bck.at(cr, q);
        bck.dp[c + M_] = xev;
        bck.dp[c + D_] = xev;
        bck.dp[c + I_] = F4::zero();
    }
    let mut dpv = bck.dp[bck.at(cr, nq - 1) + D_].shift_out_zero();
    let mut dcv = F4::zero();
    for q in (0..nq).rev() {
        let c = bck.at(cr, q) + D_;
        dcv = dpv.mul_ftz(tdd[q]);
        bck.dp[c] = bck.dp[c].plus(dcv);
        dpv = bck.dp[c];
    }
    for _ in 1..4 {
        dcv = dcv.shift_out_zero();
        for q in (0..nq).rev() {
            let c = bck.at(cr, q) + D_;
            dcv = dcv.mul_ftz(tdd[q]);
            bck.dp[c] = bck.dp[c].plus(dcv);
        }
    }
    dcv = bck.dp[bck.at(cr, 0) + D_].shift_out_zero();
    for q in (0..nq).rev() {
        let c = bck.at(cr, q);
        bck.dp[c + M_] = bck.dp[c + M_].plus(dcv.mul_ftz(t(q, ots::MD)));
        dcv = bck.dp[c + D_];
    }
    let s = fwd.xmx[l][xc::SCALE];
    if s > 1.0 {
        xe = fdiv(xe, s);
        xn = fdiv(xn, s);
        xc = fdiv(xc, s);
        xj = fdiv(xj, s);
        xb = fdiv(xb, s);
        let inv = F4::splat(to_f32(1.0 / s as f64));
        for q in 0..nq {
            let c = bck.at(cr, q);
            for v in &mut bck.dp[c..c + 3] {
                *v = v.mul_ftz(inv);
            }
        }
    }
    bck.totscale = to_f32(log(s as f64));
    bck.xmx[l] = [xe, xn, xj, xb, xc, s];

    // rows L-1..1
    let shifted = |s: usize| tfv[s].shift_out_zero(); // segment 0's vector, for k+1 of the last segment
    for i in (1..l).rev() {
        let (cr, pr) = (bck.row(i), bck.row(i + 1));
        let x = dsq[i]; // residue i+1
        let mut tmmv = shifted(ots::MM);
        let mut timv = shifted(ots::IM);
        let mut tdmv = shifted(ots::DM);
        let mut mpv = bck.dp[bck.at(pr, 0) + M_]
            .mul_ftz(rvec(om, x, 0))
            .shift_out_zero();
        let mut xbv = F4::zero();
        for q in (0..nq).rev() {
            let (c, p) = (bck.at(cr, q), bck.at(pr, q));
            let ipv = bck.dp[p + I_];
            bck.dp[c + I_] = ipv.mul_ftz(t(q, ots::II)).plus(mpv.mul_ftz(timv));
            bck.dp[c + D_] = mpv.mul_ftz(tdmv);
            let mcv = ipv.mul_ftz(t(q, ots::MI)).plus(mpv.mul_ftz(tmmv));
            mpv = bck.dp[p + M_].mul_ftz(rvec(om, x, q));
            bck.dp[c + M_] = mcv;
            tdmv = t(q, ots::DM);
            timv = t(q, ots::IM);
            tmmv = t(q, ots::MM);
            xbv = xbv.plus(mpv.mul_ftz(t(q, ots::BM)));
        }
        xb = xbv.hsum();
        xc = fm(xc, xf[xs::C][oxs::LOOP]);
        xj = fm(xb, xf[xs::J][oxs::MOVE]) + fm(xj, xf[xs::J][oxs::LOOP]);
        xn = fm(xb, xf[xs::N][oxs::MOVE]) + fm(xn, xf[xs::N][oxs::LOOP]);
        xe = fm(xc, xf[xs::E][oxs::MOVE]) + fm(xj, xf[xs::E][oxs::LOOP]);
        xev = F4::splat(xe);

        let mut dpv = bck.dp[bck.at(cr, 0) + D_].plus(xev).shift_out_zero();
        for q in (0..nq).rev() {
            let c = bck.at(cr, q);
            dcv = dpv.mul_ftz(tdd[q]);
            bck.dp[c + D_] = bck.dp[c + D_].plus(dcv.plus(xev));
            dpv = bck.dp[c + D_];
            bck.dp[c + M_] = bck.dp[c + M_].plus(xev);
        }
        for _ in 1..4 {
            dcv = dcv.shift_out_zero();
            for q in (0..nq).rev() {
                let c = bck.at(cr, q) + D_;
                dcv = dcv.mul_ftz(tdd[q]);
                bck.dp[c] = bck.dp[c].plus(dcv);
            }
        }
        dcv = bck.dp[bck.at(cr, 0) + D_].shift_out_zero();
        for q in (0..nq).rev() {
            let c = bck.at(cr, q);
            bck.dp[c + M_] = bck.dp[c + M_].plus(dcv.mul_ftz(t(q, ots::MD)));
            dcv = bck.dp[c + D_];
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
            xe = fdiv(xe, s);
            xn = fdiv(xn, s);
            xj = fdiv(xj, s);
            xb = fdiv(xb, s);
            xc = fdiv(xc, s);
            let inv = F4::splat(to_f32(1.0 / s as f64));
            for q in 0..nq {
                let c = bck.at(cr, q);
                for v in &mut bck.dp[c..c + 3] {
                    *v = v.mul_ftz(inv);
                }
            }
            bck.totscale = to_f32(bck.totscale as f64 + log(s as f64));
        }
        bck.xmx[i] = [xe, xn, xj, xb, xc, s];
    }

    // row 0: only N and B
    let r1 = bck.row(1);
    let x = dsq[0];
    let mut xbv = F4::zero();
    for q in 0..nq {
        let mpv = bck.dp[bck.at(r1, q) + M_].mul_ftz(rvec(om, x, q));
        xbv = xbv.plus(mpv.mul_ftz(t(q, ots::BM)));
    }
    xb = xbv.hsum();
    xn = fm(xb, xf[xs::N][oxs::MOVE]) + fm(xn, xf[xs::N][oxs::LOOP]);
    // (DP row 0 is left as it was: HMMER zeroes it only in debugging builds, and decoding
    // overwrites it)
    bck.xmx[0] = [0.0, xn, 0.0, xb, 0.0, 1.0];
    check(xn, l)?;
    Ok(to_f32(bck.totscale as f64 + log(xn as f64)))
}
