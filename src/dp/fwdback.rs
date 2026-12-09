//! Forward and Backward in probability space with sparse rescaling (`impl_sse/fwdback.c`), in
//! HMMER's 4-lane striped order so that every sum is formed as HMMER forms it.
//!
//! With `full = false` these are `p7_ForwardParser` / `p7_BackwardParser`: two DP rows, but the
//! special states of every row, which is all domain decoding needs. With `full = true` they
//! are `p7_Forward` / `p7_Backward`, keeping every row for posterior decoding and traceback.
//!
//! Each kernel is written as row steps (begin, one row, end), so that [`forward_batch`] and
//! [`backward_batch`] can run two problems at once in the halves of 256-bit registers
//! ([`crate::dp::fwdpair`]) and finish an unpaired one on the 4-lane rows here. The paired rows
//! do each half's arithmetic exactly as these do, so a problem's result doesn't depend on
//! whether, or with what, it was paired.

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

/// The special-state transitions `[E, N, J, C][MOVE, LOOP]` ([`OProfile::xf`]); N, J and C
/// depend on the target length.
pub type Xf = [[f32; 2]; 4];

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
    pub(crate) fn row(&self, i: usize) -> usize {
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

pub(crate) const M_: usize = 0;
pub(crate) const D_: usize = 1;
pub(crate) const I_: usize = 2;

/// The transition vectors: 7 per segment (`ots` order), then the Q DD vectors.
#[inline(always)]
pub(crate) fn tvec(om: &OProfile) -> &[F4] {
    &om.tf4
}

/// The match odds of residue `x` at segment `q`.
#[inline(always)]
pub(crate) fn rvec(om: &OProfile, x: u8, q: usize) -> F4 {
    om.rf4[x as usize * nqf(om.m) + q]
}

/// The per-segment transitions (7 each) and the DD vectors, with their lengths checked once.
#[inline(always)]
pub(crate) fn trans(om: &OProfile, nq: usize) -> (&[[F4; 7]], &[F4]) {
    let (tq, _) = om.tf4[..7 * nq].as_chunks::<7>();
    let tdd = &om.tf4[7 * nq..8 * nq];
    (tq, tdd)
}

/// Residue `x`'s Q match-odds vectors in the emission table `rf` (laid out as `om.rf4`).
#[inline(always)]
pub(crate) fn odds_in(rf: &[F4], x: u8, nq: usize) -> &[F4] {
    &rf[x as usize * nq..][..nq]
}

/// Stored rows `a` (read) and `b` (written) of `dp`, as `[M, D, I]` per segment.
#[inline(always)]
pub(crate) fn rows2(dp: &mut [F4], nq: usize, a: usize, b: usize) -> (&[[F4; 3]], &mut [[F4; 3]]) {
    let n3 = 3 * nq;
    let (ra, rb): (&[F4], &mut [F4]) = if a < b {
        let (x, y) = dp.split_at_mut(b * n3);
        (&x[a * n3..][..n3], &mut y[..n3])
    } else {
        let (x, y) = dp.split_at_mut(a * n3);
        (&y[..n3], &mut x[b * n3..][..n3])
    };
    (ra.as_chunks::<3>().0, rb.as_chunks_mut::<3>().0)
}

/// Stored row `r` of `dp`, as `[M, D, I]` per segment.
#[inline(always)]
pub(crate) fn row_mut(dp: &mut [F4], nq: usize, r: usize) -> &mut [[F4; 3]] {
    dp[r * 3 * nq..][..3 * nq].as_chunks_mut::<3>().0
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
pub(crate) fn scale_row(cur: &mut [[F4; 3]], inv: F4) {
    for c in cur.iter_mut() {
        for v in c.iter_mut() {
            *v = v.mul_ftz_nn(inv);
        }
    }
}

/// Is AVX there, so the kernels can take VEX encoding (same instructions, same results)?
#[inline(always)]
fn has_avx() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::arch::is_x86_feature_detected!("avx")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
    }
}

// ---------------------------------------------------------------------------------------------
// Forward as row steps

/// Forward's special states carried from one row to the next.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FwdX {
    pub xn: f32,
    pub xj: f32,
    pub xb: f32,
    pub xc: f32,
}

/// Row 0 of Forward for a target of length `l`.
#[inline(always)]
pub(crate) fn fwd_begin(nq: usize, xf: &Xf, l: usize, mx: &mut FMatrix, full: bool) -> FwdX {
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
pub(crate) fn fwd_specials(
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
pub(crate) fn fwd_specials_f(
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
pub(crate) fn fwd_row(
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
pub(crate) fn fwd_end(xf: &Xf, mx: &FMatrix, x: &FwdX, l: usize) -> Result<f32, DpRange> {
    check(x.xc, l)?;
    let end = fm(x.xc, xf[xs::C][oxs::MOVE]);
    Ok(to_f32(mx.totscale as f64 + log(end as f64)))
}

/// `forward_engine`: the Forward score in nats.
pub fn forward(om: &OProfile, dsq: &[u8], mx: &mut FMatrix, full: bool) -> Result<f32, DpRange> {
    forward_xf(om, &om.xf, dsq, mx, full)
}

/// [`forward`] with the special transitions `xf` in place of `om`'s.
pub fn forward_xf(
    om: &OProfile,
    xf: &Xf,
    dsq: &[u8],
    mx: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    forward_with(om, &om.rf4, xf, dsq, mx, full)
}

/// [`forward`] with the match odds `rf` (laid out as `om.rf4`) and the special transitions
/// `xf` in place of `om`'s.
pub fn forward_with(
    om: &OProfile,
    rf: &[F4],
    xf: &Xf,
    dsq: &[u8],
    mx: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    assert_eq!(rf.len(), om.rf4.len());
    #[cfg(target_arch = "x86_64")]
    if has_avx() {
        // SAFETY: AVX is present
        return unsafe { forward_avx(om, rf, xf, dsq, mx, full) };
    }
    forward_impl(om, rf, xf, dsq, mx, full)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx")]
fn forward_avx(
    om: &OProfile,
    rf: &[F4],
    xf: &Xf,
    dsq: &[u8],
    mx: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    forward_impl(om, rf, xf, dsq, mx, full)
}

#[inline(always)]
pub(crate) fn forward_impl(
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

// ---------------------------------------------------------------------------------------------
// Backward as row steps

/// Backward's special states carried from one row to the next.
#[derive(Clone, Copy, Debug)]
pub(crate) struct BckX {
    pub xn: f32,
    pub xj: f32,
    pub xc: f32,
}

/// Backward row L. `fwd` gives the scale factors (only its special rows are read).
#[allow(clippy::needless_range_loop)]
#[inline(always)]
pub(crate) fn bck_begin(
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
pub(crate) fn bck_specials(xf: &Xf, xb: f32, x: &mut BckX) -> f32 {
    x.xc = fm(x.xc, xf[xs::C][oxs::LOOP]);
    x.xj = fm(xb, xf[xs::J][oxs::MOVE]) + fm(x.xj, xf[xs::J][oxs::LOOP]);
    x.xn = fm(xb, xf[xs::N][oxs::MOVE]) + fm(x.xn, xf[xs::N][oxs::LOOP]);
    fm(x.xc, xf[xs::E][oxs::MOVE]) + fm(x.xj, xf[xs::E][oxs::LOOP])
}

/// The end of Backward row `i`: the choice of scale factor (Forward's, or its own once it
/// outgrows them), and the rescaling. Returns the row's special cells.
#[inline(always)]
pub(crate) fn bck_rescale(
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
pub(crate) fn bck_rescale_f(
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
pub(crate) fn bck_row(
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
pub(crate) fn bck_end(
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

/// `backward_engine`: the Backward score in nats. Uses `fwd`'s scale factors (only its special
/// rows are read), unless Backward outgrows them and switches to its own (`has_own_scales`).
pub fn backward(
    om: &OProfile,
    dsq: &[u8],
    fwd: &FMatrix,
    bck: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    backward_xf(om, &om.xf, dsq, fwd, bck, full)
}

/// [`backward`] with the special transitions `xf` in place of `om`'s.
pub fn backward_xf(
    om: &OProfile,
    xf: &Xf,
    dsq: &[u8],
    fwd: &FMatrix,
    bck: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    backward_with(om, &om.rf4, xf, dsq, fwd, bck, full)
}

/// [`backward`] with the match odds `rf` (laid out as `om.rf4`) and the special transitions
/// `xf` in place of `om`'s.
pub fn backward_with(
    om: &OProfile,
    rf: &[F4],
    xf: &Xf,
    dsq: &[u8],
    fwd: &FMatrix,
    bck: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    assert_eq!(rf.len(), om.rf4.len());
    #[cfg(target_arch = "x86_64")]
    if has_avx() {
        // SAFETY: AVX is present
        return unsafe { backward_avx(om, rf, xf, dsq, fwd, bck, full) };
    }
    backward_impl(om, rf, xf, dsq, fwd, bck, full)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx")]
fn backward_avx(
    om: &OProfile,
    rf: &[F4],
    xf: &Xf,
    dsq: &[u8],
    fwd: &FMatrix,
    bck: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    backward_impl(om, rf, xf, dsq, fwd, bck, full)
}

#[inline(always)]
pub(crate) fn backward_impl(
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

// ---------------------------------------------------------------------------------------------
// Batches

/// One Forward problem of a batch: a sequence, its own special transitions (target length)
/// and, if it has them, its own match odds (laid out as `om.rf4`; `None`: the model's), its
/// matrix, and where its score goes.
pub struct FwdJob<'a> {
    pub dsq: &'a [u8],
    pub xf: Xf,
    pub rf: Option<&'a [F4]>,
    pub mx: &'a mut FMatrix,
    pub sc: Result<f32, DpRange>,
}

/// One Backward problem of a batch, with the Forward matrix whose scale factors it uses.
pub struct BckJob<'a> {
    pub dsq: &'a [u8],
    pub xf: Xf,
    pub rf: Option<&'a [F4]>,
    pub fwd: &'a FMatrix,
    pub bck: &'a mut FMatrix,
    pub sc: Result<f32, DpRange>,
}

/// Is AVX2 there for the paired kernels? `MMHM_NOPAIR` turns them off (for comparisons).
#[cfg(target_arch = "x86_64")]
fn pair_ok() -> bool {
    use std::sync::OnceLock;
    static OK: OnceLock<bool> = OnceLock::new();
    *OK.get_or_init(|| {
        std::arch::is_x86_feature_detected!("avx2") && std::env::var_os("MMHM_NOPAIR").is_none()
    })
}

/// [`forward_xf`] on every job (same model `om`, each with its own `xf`), two at a time in the
/// halves of 256-bit registers where AVX2 is available. Every score and matrix is the one
/// [`forward_xf`] gives.
pub fn forward_batch(om: &OProfile, jobs: &mut [FwdJob], full: bool) {
    #[cfg(target_arch = "x86_64")]
    if jobs.len() > 1 && pair_ok() {
        // SAFETY: AVX2 is present
        unsafe { crate::dp::fwdpair::forward_batch_avx2(om, jobs, full) };
        return;
    }
    for j in jobs.iter_mut() {
        j.sc = forward_with(om, j.rf.unwrap_or(&om.rf4), &j.xf, j.dsq, j.mx, full);
    }
}

/// [`backward_xf`] on every job, as [`forward_batch`].
pub fn backward_batch(om: &OProfile, jobs: &mut [BckJob], full: bool) {
    #[cfg(target_arch = "x86_64")]
    if jobs.len() > 1 && pair_ok() {
        // SAFETY: AVX2 is present
        unsafe { crate::dp::fwdpair::backward_batch_avx2(om, jobs, full) };
        return;
    }
    for j in jobs.iter_mut() {
        j.sc = backward_with(
            om,
            j.rf.unwrap_or(&om.rf4),
            &j.xf,
            j.dsq,
            j.fwd,
            j.bck,
            full,
        );
    }
}
