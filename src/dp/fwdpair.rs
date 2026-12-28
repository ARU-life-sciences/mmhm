//! Forward and Backward on several problems at once (AVX2): the same model against several
//! sequences (or envelopes). A pair of problems shares each 256-bit register, problem A in the
//! low 128-bit half and B in the high half; each half does HMMER's 4-lane arithmetic in HMMER's
//! order ([`F8`]), the transitions are shared, and the special states stay scalar per problem,
//! so every matrix and score is bit for bit what the single kernels in
//! [`crate::dp::fwdback`] give.
//!
//! Much of a row's time goes to serial chains (the D->D passes): their latency, not the
//! instruction count, sets their speed. A pair carries two problems on one chain, and up to
//! [`PAIRS`] pairs run their chains side by side, which the CPU overlaps. Problems stream
//! through the slots: a batch is a queue, and a slot whose problem is done takes the next one,
//! so the slots stay busy whatever the lengths; at the end of a batch fewer pairs run, and the
//! very last problem alone on the 4-lane rows.
//!
//! Full matrices keep each problem's rows in its own matrix ([`Split`]: halves joined as they
//! are read and split as they are written). Parsers need only their special states and last
//! two rows, so their DP rows live in a [`Pool`] for the batch, a pair's problems interleaved
//! ([`Inter`]), and go back to their matrices when they leave it.

use crate::dp::f4::F4;
use crate::dp::f8::F8;
use crate::dp::fwdback::{
    BckB, BckJob, BckX, D_, FMatrix, FwdJob, FwdX, I_, M_, RBound, TBounds, Xf, bck_begin, bck_end,
    bck_plan, bck_rescale_f, bck_row, bck_specials, bck_tail_plan, bounds, fwd_begin, fwd_end,
    fwd_plan, fwd_row, fwd_specials_f, odds_in, rbounds_of, row_mut, rows2, trans, xc,
};
use crate::oprofile::{OProfile, nqf, ots};
use std::borrow::Cow;

/// The most pairs run side by side.
pub(crate) const PAIRS: usize = 3;
const SLOTS: usize = 2 * PAIRS;

/// Steps of a D->D pass between checks for chains that have died out (or dropped below what
/// can change a D cell): the 4-lane kernels' count, which their plans for plain steps assume.
const BLK: usize = crate::dp::fwdback::BLK;

/// A product, flushed unless `FAST` (where every half's bounds show it normal or 0, so the
/// same; see [`crate::dp::fwdback::fwd_plan`]).
#[inline(always)]
fn mul8<const FAST: bool>(a: F8, b: F8) -> F8 {
    if FAST {
        a.mul_plain(b)
    } else {
        a.mul_ftz_nn(b)
    }
}

/// The transitions with each vector in both halves, so that products can take them straight
/// from memory.
fn trans8(tq: &[[F4; 7]], tdd: &[F4]) -> (Vec<[F8; 7]>, Vec<F8>) {
    let t8 = tq.iter().map(|t| t.map(|v| F8::both(&v))).collect();
    (t8, tdd.iter().map(F8::both).collect())
}

/// Two problems' vectors joined: `a` in the low half, `b` in the high.
#[inline(always)]
fn j(a: F4, b: F4) -> F8 {
    F8::join(a, b)
}

/// Half `h` (0 low, 1 high) of `v`.
#[inline(always)]
fn half(v: F8, h: usize) -> F4 {
    if h == 0 { v.lo() } else { v.hi() }
}

/// `v` with half `h` replaced by `x`.
#[inline(always)]
fn with_half(v: F8, h: usize, x: F4) -> F8 {
    if h == 0 {
        F8::join(x, v.hi())
    } else {
        F8::join(v.lo(), x)
    }
}

/// Stored row `r` of `dp`, as `[M, D, I]` per segment.
#[inline(always)]
fn row_ref(dp: &[F4], nq: usize, r: usize) -> &[[F4; 3]] {
    dp[r * 3 * nq..][..3 * nq].as_chunks::<3>().0
}

// ---------------------------------------------------------------------------------------------
// Row layouts

/// The DP rows of `P` pairs of problems: the old row (read: row i-1 for Forward, i+1 for
/// Backward) and the current one (written), as vectors holding a pair's two problems in their
/// halves. `q` is the segment, `p` the pair and `s` the state (`M_`, `D_`, `I_`).
pub(crate) trait Rows<const P: usize> {
    fn nq(&self) -> usize;
    fn old(&self, q: usize, p: usize, s: usize) -> F8;
    fn cur(&self, q: usize, p: usize, s: usize) -> F8;
    fn set(&mut self, q: usize, p: usize, s: usize, v: F8);
    /// Sets M, D and I of segment `q` of pair `p`.
    fn set3(&mut self, q: usize, p: usize, v: [F8; 3]);
}

/// Each problem's rows in its own matrix (`[M, D, I]` per segment).
pub(crate) struct Split<'a, const P: usize> {
    old: [[&'a [[F4; 3]]; 2]; P],
    cur: [[&'a mut [[F4; 3]]; 2]; P],
}

impl<'a, const P: usize> Split<'a, P> {
    #[inline(always)]
    pub(crate) fn new(old: [[&'a [[F4; 3]]; 2]; P], cur: [[&'a mut [[F4; 3]]; 2]; P]) -> Self {
        let nq = cur[0][0].len();
        for p in 0..P {
            assert!(old[p][0].len() == nq && old[p][1].len() == nq);
            assert!(cur[p][0].len() == nq && cur[p][1].len() == nq);
        }
        Split { old, cur }
    }
}

impl<const P: usize> Rows<P> for Split<'_, P> {
    #[inline(always)]
    fn nq(&self) -> usize {
        self.cur[0][0].len()
    }
    #[inline(always)]
    fn old(&self, q: usize, p: usize, s: usize) -> F8 {
        j(self.old[p][0][q][s], self.old[p][1][q][s])
    }
    #[inline(always)]
    fn cur(&self, q: usize, p: usize, s: usize) -> F8 {
        j(self.cur[p][0][q][s], self.cur[p][1][q][s])
    }
    #[inline(always)]
    fn set(&mut self, q: usize, p: usize, s: usize, v: F8) {
        self.cur[p][0][q][s] = v.lo();
        self.cur[p][1][q][s] = v.hi();
    }
    #[inline(always)]
    fn set3(&mut self, q: usize, p: usize, v: [F8; 3]) {
        self.cur[p][0][q] = v.map(F8::lo);
        self.cur[p][1][q] = v.map(F8::hi);
    }
}

/// The pairs' rows together, each pair's problems interleaved: segment `q` of pair `p` is
/// `[q][p]`.
pub(crate) struct Inter<'a> {
    old: &'a [[[F8; 3]; PAIRS]],
    cur: &'a mut [[[F8; 3]; PAIRS]],
}

impl<'a> Inter<'a> {
    #[inline(always)]
    pub(crate) fn new(old: &'a [[[F8; 3]; PAIRS]], cur: &'a mut [[[F8; 3]; PAIRS]]) -> Self {
        assert!(old.len() == cur.len());
        Inter { old, cur }
    }
}

impl<const P: usize> Rows<P> for Inter<'_> {
    #[inline(always)]
    fn nq(&self) -> usize {
        self.cur.len()
    }
    #[inline(always)]
    fn old(&self, q: usize, p: usize, s: usize) -> F8 {
        self.old[q][p][s]
    }
    #[inline(always)]
    fn cur(&self, q: usize, p: usize, s: usize) -> F8 {
        self.cur[q][p][s]
    }
    #[inline(always)]
    fn set(&mut self, q: usize, p: usize, s: usize, v: F8) {
        self.cur[q][p][s] = v;
    }
    #[inline(always)]
    fn set3(&mut self, q: usize, p: usize, v: [F8; 3]) {
        self.cur[q][p] = v;
    }
}

/// Multiplies pair `p`'s current row by `f` (sparse rescaling; a half that is not rescaled
/// has 1 there, which leaves it as it is), plain if `fast` (its products known normal or 0).
#[inline(always)]
fn scale<const P: usize, R: Rows<P>>(r: &mut R, p: usize, f: F8, fast: bool) {
    #[inline(always)]
    fn go<const P: usize, const FAST: bool, R: Rows<P>>(r: &mut R, p: usize, f: F8) {
        for q in 0..r.nq() {
            for s in 0..3 {
                let v = mul8::<FAST>(r.cur(q, p, s), f);
                r.set(q, p, s, v);
            }
        }
    }
    if fast {
        go::<P, true, R>(r, p, f)
    } else {
        go::<P, false, R>(r, p, f)
    }
}

/// The factor for [`scale`] when either problem of a pair is rescaled.
#[inline(always)]
fn factor2(fa: Option<f32>, fb: Option<f32>) -> Option<F8> {
    if fa.is_none() && fb.is_none() {
        None
    } else {
        Some(F8::splat2(fa.unwrap_or(1.0), fb.unwrap_or(1.0)))
    }
}

/// Is every lane of every chain +0? Then the rest of the D->D passes would add +0 to each D,
/// leaving it as it is (a D is never -0), and they can stop.
#[inline(always)]
fn dead<const P: usize>(v: &[F8; P]) -> bool {
    v.iter().fold(F8::zero(), |a, &b| a.or(b)).is_zero()
}

// ---------------------------------------------------------------------------------------------
// Forward

/// One problem's part in a Forward row: its residue's odds, its special transitions and
/// states, and where the row's special cells go.
pub(crate) struct FSp<'a> {
    rv: &'a [F4],
    rb: RBound,
    xf: &'a Xf,
    xmx: &'a mut [f32; 6],
    totscale: &'a mut f32,
    x: &'a mut FwdX,
}

/// `job`'s part in its Forward row `i`, whose specials are `x` (`rb`: its odds bounds).
#[inline(always)]
fn fsp<'a>(
    om: &'a OProfile,
    nq: usize,
    job: &'a mut FwdJob,
    rb: &[RBound],
    i: usize,
    x: &'a mut FwdX,
) -> FSp<'a> {
    let FMatrix { xmx, totscale, .. } = &mut *job.mx;
    FSp {
        rv: odds_in(job.rf.unwrap_or(&om.rf4), job.dsq[i - 1], nq),
        rb: rb[job.dsq[i - 1] as usize],
        xf: &job.xf,
        xmx: &mut xmx[i],
        totscale,
        x,
    }
}

/// `job`'s Forward rows i-1 and i in its own matrix, and its part in row i.
#[inline(always)]
#[allow(clippy::type_complexity)]
fn fsplit<'a>(
    om: &'a OProfile,
    nq: usize,
    job: &'a mut FwdJob,
    rb: &[RBound],
    i: usize,
    x: &'a mut FwdX,
) -> (&'a [[F4; 3]], &'a mut [[F4; 3]], FSp<'a>) {
    let (pr, cr) = (job.mx.row(i - 1), job.mx.row(i));
    let FMatrix {
        dp, xmx, totscale, ..
    } = &mut *job.mx;
    let (prev, cur) = rows2(dp, nq, pr, cr);
    let sp = FSp {
        rv: odds_in(job.rf.unwrap_or(&om.rf4), job.dsq[i - 1], nq),
        rb: rb[job.dsq[i - 1] as usize],
        xf: &job.xf,
        xmx: &mut xmx[i],
        totscale,
        x,
    };
    (prev, cur, sp)
}

/// The match and insert states of pair `p`'s Forward row (the D cells get the M->D moves of
/// the segment before). Returns the M->D vector out of the last segment, and the sum of M.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn fwd_main<const P: usize, const FAST: bool, R: Rows<P>>(
    tq: &[[F8; 7]],
    r: &mut R,
    p: usize,
    a: &FSp,
    b: &FSp,
) -> (F8, F8) {
    let nq = tq.len();
    assert!(r.nq() == nq && a.rv.len() == nq && b.rv.len() == nq);
    let mul = mul8::<FAST>;
    let mut dcv = F8::zero();
    let mut xev = F8::zero();
    let xbv = F8::splat2(a.x.xb, b.x.xb);
    let last = nq - 1;
    let mut mpv = r.old(last, p, M_).shift_in_zero();
    let mut dpv = r.old(last, p, D_).shift_in_zero();
    let mut ipv = r.old(last, p, I_).shift_in_zero();
    for q in 0..nq {
        let t = &tq[q];
        let mut sv = mul(xbv, t[ots::BM]);
        sv = sv.plus(mul(mpv, t[ots::MM]));
        sv = sv.plus(mul(ipv, t[ots::IM]));
        sv = sv.plus(mul(dpv, t[ots::DM]));
        sv = mul(sv, j(a.rv[q], b.rv[q]));
        xev = xev.plus(sv);
        mpv = r.old(q, p, M_);
        dpv = r.old(q, p, D_);
        ipv = r.old(q, p, I_);
        let iv = mul(mpv, t[ots::MI]).plus(mul(ipv, t[ots::II]));
        r.set3(q, p, [sv, dcv, iv]);
        dcv = mul(sv, t[ots::MD]);
    }
    (dcv, xev)
}

/// Forward rows of `P` pairs: their DP rows `r`, and each problem's part `sp`. Each problem's
/// plan ([`fwd_plan`], from the bounds `tb`) says what its row can do without the flush; the
/// pairs skip it where every problem's plan does.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn fwd_rows<const P: usize, R: Rows<P>>(
    tq: &[[F8; 7]],
    tdd: &[F8],
    check: bool,
    r: &mut R,
    mut sp: [[FSp; 2]; P],
    tb: &TBounds,
) {
    let nq = tdd.len();
    assert!(r.nq() == nq);
    let plans = sp
        .each_ref()
        .map(|h| h.each_ref().map(|s| fwd_plan(tb, s.rb, s.x.xb, s.x.b)));
    let fast = plans.iter().flatten().all(|pl| pl.fast);
    let fast_dd = plans.iter().flatten().all(|pl| pl.fast_dd);
    #[cfg(test)]
    {
        use super::fwdback::ways;
        ways::took(ways::PFWD, fast);
        ways::took(ways::PFWD_DD, fast_dd);
    }
    let tau = plans.map(|[a, b]| F8::splat2(a.tau, b.tau));
    let (v, xm) = if fast {
        fwd_first::<P, true, R>(tq, tdd, r, &sp)
    } else {
        fwd_first::<P, false, R>(tq, tdd, r, &sp)
    };
    let xev = if fast_dd {
        fwd_dd_rest::<P, true, R>(r, tdd, v, xm, check, tau)
    } else {
        fwd_dd_rest::<P, false, R>(r, tdd, v, xm, check, tau)
    };
    for p in 0..P {
        let (xea, xeb) = xev[p].hsum2();
        let [a, b] = &mut sp[p];
        let [pa, pb] = plans[p];
        let (ca, fa) = fwd_specials_f(a.xf, xea, a.x, a.totscale);
        let (cb, fb) = fwd_specials_f(b.xf, xeb, b.x, b.totscale);
        *a.xmx = ca;
        *b.xmx = cb;
        (a.x.b, b.x.b) = (pa.b, pb.b);
        let mut fast = true;
        for (x, pl, f) in [(&mut *a.x, pa, fa), (&mut *b.x, pb, fb)] {
            if let Some(f) = f {
                let ok;
                (x.b, ok) = pl.b.scaled(f);
                fast &= ok;
            }
        }
        if let Some(f) = factor2(fa, fb) {
            scale(r, p, f, fast);
        }
    }
}

/// The main loops of `P` pairs' Forward rows and their first D->D pass (adding M->D and
/// D->D): returns each pair's chain out of the pass and its sum of M. Plain products if `FAST`.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn fwd_first<const P: usize, const FAST: bool, R: Rows<P>>(
    tq: &[[F8; 7]],
    tdd: &[F8],
    r: &mut R,
    sp: &[[FSp; 2]; P],
) -> ([F8; P], [F8; P]) {
    let nq = tdd.len();
    let mut v = [F8::zero(); P];
    let mut xm = [F8::zero(); P];
    for p in 0..P {
        let [a, b] = &sp[p];
        let (dcv, xev) = fwd_main::<P, FAST, R>(tq, r, p, a, b);
        v[p] = dcv.shift_in_zero();
        xm[p] = xev;
        r.set(0, p, D_, F8::zero());
    }
    // D->D paths: one full pass adding M->D and D->D, then up to three more
    for q in 0..nq {
        let t = tdd[q];
        for p in 0..P {
            let d = v[p].plus(r.cur(q, p, D_));
            r.set(q, p, D_, d);
            v[p] = mul8::<FAST>(d, t);
        }
    }
    (v, xm)
}

/// D->D passes 2-4 of the Forward rows of `P` pairs (`r`; `v`: their chains from pass 1), as
/// `fwd_dd_rest` in [`crate::dp::fwdback`] does them for one problem; returns each pair's sum
/// of E, `xm` (the sum of M) plus every D cell, added in HMMER's order.
///
/// With the early exit (`check`, M >= 100) a half whose pass changed nothing is done: its
/// chain is zeroed, so the passes the other halves still need add +0 to its D values, which
/// leaves them as they are (they are never -0). The sums of D are taken in every pass; the last
/// pass run, after which no D value changes, gives the final ones. Each half drops the lanes
/// of its chain below its `tau` at every check, as the 4-lane passes do, and the passes stop
/// once every chain is +0 ([`dead`]), after summing the rest of that pass's D values. With
/// `FAST` the steps between checks multiply plain.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
pub(crate) fn fwd_dd_rest<const P: usize, const FAST: bool, R: Rows<P>>(
    r: &mut R,
    tdd: &[F8],
    mut v: [F8; P],
    xm: [F8; P],
    check: bool,
    tau: [F8; P],
) -> [F8; P] {
    let nq = tdd.len();
    assert!(r.nq() == nq);
    let mut live = [F8::halves_mask(true, true); P];
    let mut xev = xm;
    for _ in 1..4 {
        let mut cv = [F8::zero(); P];
        let mut xs = xm;
        for p in 0..P {
            v[p] = v[p].shift_in_zero();
            if check {
                v[p] = v[p].and(live[p]);
            }
        }
        let mut lo = 0;
        while lo < nq {
            for p in 0..P {
                v[p] = v[p].zero_below(tau[p]);
            }
            if dead(&v) {
                for q in lo..nq {
                    for p in 0..P {
                        xs[p] = r.cur(q, p, D_).plus(xs[p]);
                    }
                }
                return xs;
            }
            let hi = (lo + BLK).min(nq);
            for q in lo..hi {
                let t = tdd[q];
                for p in 0..P {
                    let dq = r.cur(q, p, D_);
                    let sv = v[p].plus(dq);
                    if check {
                        cv[p] = cv[p].or(sv.gt_mask(dq));
                    }
                    r.set(q, p, D_, sv);
                    xs[p] = sv.plus(xs[p]);
                    v[p] = mul8::<FAST>(v[p], t);
                }
            }
            lo = hi;
        }
        xev = xs;
        if check {
            let m = cv.map(|c| c.movemask());
            if m.iter().all(|&m| m == 0) {
                break;
            }
            live = m.map(|m| F8::halves_mask(m & 0x0f != 0, m & 0xf0 != 0));
        }
    }
    xev
}

// ---------------------------------------------------------------------------------------------
// Backward

/// One problem's part in a Backward row `i` < L: the odds of residue i+1, its special
/// transitions and states, Forward's scale factor for the row, and where the row's special
/// cells go.
pub(crate) struct BSp<'a> {
    rv: &'a [F4],
    rb: RBound,
    xf: &'a Xf,
    fwd_scale: f32,
    xmx: &'a mut [f32; 6],
    own: &'a mut bool,
    totscale: &'a mut f32,
    x: &'a mut BckX,
}

/// `job`'s part in its Backward row `i`, whose specials are `x` (`rb`: its odds bounds).
#[inline(always)]
fn bsp<'a>(
    om: &'a OProfile,
    nq: usize,
    job: &'a mut BckJob,
    rb: &[RBound],
    i: usize,
    x: &'a mut BckX,
) -> BSp<'a> {
    let FMatrix {
        xmx,
        totscale,
        has_own_scales,
        ..
    } = &mut *job.bck;
    BSp {
        rv: odds_in(job.rf.unwrap_or(&om.rf4), job.dsq[i], nq),
        rb: rb[job.dsq[i] as usize],
        xf: &job.xf,
        fwd_scale: job.fwd.xmx[i][xc::SCALE],
        xmx: &mut xmx[i],
        own: has_own_scales,
        totscale,
        x,
    }
}

/// `job`'s Backward rows i+1 and i in its own matrix, and its part in row i.
#[inline(always)]
#[allow(clippy::type_complexity)]
fn bsplit<'a>(
    om: &'a OProfile,
    nq: usize,
    job: &'a mut BckJob,
    rb: &[RBound],
    i: usize,
    x: &'a mut BckX,
) -> (&'a [[F4; 3]], &'a mut [[F4; 3]], BSp<'a>) {
    let (cr, pr) = (job.bck.row(i), job.bck.row(i + 1));
    let FMatrix {
        dp,
        xmx,
        totscale,
        has_own_scales,
        ..
    } = &mut *job.bck;
    let (nxt, cur) = rows2(dp, nq, pr, cr);
    let sp = BSp {
        rv: odds_in(job.rf.unwrap_or(&om.rf4), job.dsq[i], nq),
        rb: rb[job.dsq[i] as usize],
        xf: &job.xf,
        fwd_scale: job.fwd.xmx[i][xc::SCALE],
        xmx: &mut xmx[i],
        own: has_own_scales,
        totscale,
        x,
    };
    (nxt, cur, sp)
}

/// The match, delete and insert states of pair `p`'s Backward row before the D->D paths and
/// E's contributions. Returns the sum of the B->M moves.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn bck_main<const P: usize, const FAST: bool, R: Rows<P>>(
    tq: &[[F8; 7]],
    r: &mut R,
    p: usize,
    a: &BSp,
    b: &BSp,
) -> F8 {
    let nq = tq.len();
    assert!(r.nq() == nq && a.rv.len() == nq && b.rv.len() == nq);
    let mul = mul8::<FAST>;
    // segment 0's vectors shifted, for k+1 of the last segment
    let mut tmmv = tq[0][ots::MM].shift_out_zero();
    let mut timv = tq[0][ots::IM].shift_out_zero();
    let mut tdmv = tq[0][ots::DM].shift_out_zero();
    let mut mpv = mul(r.old(0, p, M_), j(a.rv[0], b.rv[0])).shift_out_zero();
    let mut xbv = F8::zero();
    for q in (0..nq).rev() {
        let t = &tq[q];
        let ipv = r.old(q, p, I_);
        let iv = mul(ipv, t[ots::II]).plus(mul(mpv, timv));
        let dv = mul(mpv, tdmv);
        let mcv = mul(ipv, t[ots::MI]).plus(mul(mpv, tmmv));
        mpv = mul(r.old(q, p, M_), j(a.rv[q], b.rv[q]));
        r.set3(q, p, [mcv, dv, iv]);
        tdmv = t[ots::DM];
        timv = t[ots::IM];
        tmmv = t[ots::MM];
        xbv = xbv.plus(mul(mpv, t[ots::BM]));
    }
    xbv
}

/// Backward rows of `P` pairs: their DP rows `r`, and each problem's part `sp`. Each problem's
/// plans ([`bck_plan`], [`bck_tail_plan`], from the bounds `tb`) say what its row can do
/// without the flush; the pairs skip it where every problem's plans do.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn bck_rows<const P: usize, R: Rows<P>>(
    tq: &[[F8; 7]],
    tdd: &[F8],
    r: &mut R,
    mut sp: [[BSp; 2]; P],
    tb: &TBounds,
) {
    let nq = tdd.len();
    assert!(r.nq() == nq);
    let plans = sp
        .each_ref()
        .map(|h| h.each_ref().map(|s| bck_plan(tb, s.rb, s.x.b)));
    let fast = plans.iter().flatten().all(|pl| pl.0);
    let mut xb = [[0f32; 2]; P];
    let mut xe = [[0f32; 2]; P];
    let mut xev = [F8::zero(); P];
    for p in 0..P {
        let [a, b] = &mut sp[p];
        let xbv = if fast {
            bck_main::<P, true, R>(tq, r, p, a, b)
        } else {
            bck_main::<P, false, R>(tq, r, p, a, b)
        };
        let (xba, xbb) = xbv.hsum2();
        xb[p] = [xba, xbb];
        xe[p] = [bck_specials(a.xf, xba, a.x), bck_specials(b.xf, xbb, b.x)];
        xev[p] = F8::splat2(xe[p][0], xe[p][1]);
    }
    let tails = xe.map(|h| h.map(|x| bck_tail_plan(tb, x)));
    let fast_tail = tails.iter().flatten().all(|t| t.0 && t.2);
    #[cfg(test)]
    {
        use super::fwdback::ways;
        ways::took(ways::PBCK, fast);
        ways::took(ways::PBCK_TAIL, fast_tail);
    }
    let fast = fast_tail;
    let tau = tails.map(|[a, b]| F8::splat2(a.1, b.1));
    if fast {
        bck_rest::<P, true, R>(tq, tdd, r, xev, tau);
    } else {
        bck_rest::<P, false, R>(tq, tdd, r, xev, tau);
    }
    for p in 0..P {
        let [a, b] = &mut sp[p];
        let (ca, fa) = bck_rescale_f(a.fwd_scale, xb[p][0], xe[p][0], a.x, a.own, a.totscale);
        let (cb, fb) = bck_rescale_f(b.fwd_scale, xb[p][1], xe[p][1], b.x, b.own, b.totscale);
        *a.xmx = ca;
        *b.xmx = cb;
        let mut fast = true;
        for (h, (x, f)) in [(&mut *a.x, fa), (&mut *b.x, fb)].into_iter().enumerate() {
            x.b = BckB {
                m: tails[p][h].3,
                i: plans[p][h].1,
            };
            if let Some(f) = f {
                let ok;
                (x.b, ok) = x.b.scaled(f);
                fast &= ok;
            }
        }
        if let Some(f) = factor2(fa, fb) {
            scale(r, p, f, fast);
        }
    }
}

/// The rest of `P` pairs' Backward rows (`xev`: each pair's xE): the first D->D pass with E's
/// moves into M and D, then [`bck_dd_rest`] (with the thresholds `tau`). Plain products if
/// `FAST`.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn bck_rest<const P: usize, const FAST: bool, R: Rows<P>>(
    tq: &[[F8; 7]],
    tdd: &[F8],
    r: &mut R,
    xev: [F8; P],
    tau: [F8; P],
) {
    let nq = tdd.len();
    // pass 1: D->D, with E's contributions to M and D
    let mut dpv = [F8::zero(); P];
    for p in 0..P {
        dpv[p] = r.cur(0, p, D_).plus(xev[p]).shift_out_zero();
    }
    let mut v = [F8::zero(); P];
    for q in (0..nq).rev() {
        let t = tdd[q];
        for p in 0..P {
            v[p] = mul8::<FAST>(dpv[p], t);
            let d = r.cur(q, p, D_).plus(v[p].plus(xev[p]));
            r.set(q, p, D_, d);
            dpv[p] = d;
            let m = r.cur(q, p, M_).plus(xev[p]);
            r.set(q, p, M_, m);
        }
    }
    bck_dd_rest::<P, FAST, R>(r, tq, tdd, v, tau);
}

/// D->D passes 2-4 of the Backward rows of `P` pairs (`v`: their chains from pass 1), and
/// then M's move into the D of the next node (`M += D(k+1) * tMD(k)`), as `bck_dd_rest` and
/// the pass after it in [`crate::dp::fwdback`] do them for one problem.
///
/// The moves into D are taken within the last pass, as each D becomes final. Each half drops
/// the lanes of its chain below its `tau` at every check, as the 4-lane passes do, and the
/// passes stop once every chain is +0 ([`dead`]): what is left of them would add +0 to every
/// D. Plain products if `FAST`.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
pub(crate) fn bck_dd_rest<const P: usize, const FAST: bool, R: Rows<P>>(
    r: &mut R,
    tq: &[[F8; 7]],
    tdd: &[F8],
    mut v: [F8; P],
    tau: [F8; P],
) {
    let nq = tdd.len();
    assert!(tq.len() == nq && r.nq() == nq);
    // the segments q < md whose M still lacks its move into D(k+1)
    let mut md = nq - 1;
    let mut alive = true;
    for _ in 1..3 {
        if alive {
            alive = bck_pass::<P, false, FAST, R>(r, tq, tdd, &mut v, &mut md, tau);
        }
    }
    if alive {
        bck_pass::<P, true, FAST, R>(r, tq, tdd, &mut v, &mut md, tau);
    }
    for q in 0..md {
        let t = tq[q][ots::MD];
        for p in 0..P {
            let m = r.cur(q, p, M_).plus(mul8::<FAST>(r.cur(q + 1, p, D_), t));
            r.set(q, p, M_, m);
        }
    }
    // the last segment's D(k+1) is segment 0's, shifted
    let t = tq[nq - 1][ots::MD];
    for p in 0..P {
        let dn = r.cur(0, p, D_).shift_out_zero();
        let m = r.cur(nq - 1, p, M_).plus(mul8::<FAST>(dn, t));
        r.set(nq - 1, p, M_, m);
    }
}

/// One of [`bck_dd_rest`]'s passes (the last one, with the moves into D, if `LAST`); false if
/// it stopped because the chains died.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn bck_pass<const P: usize, const LAST: bool, const FAST: bool, R: Rows<P>>(
    r: &mut R,
    tq: &[[F8; 7]],
    tdd: &[F8],
    v: &mut [F8; P],
    md: &mut usize,
    tau: [F8; P],
) -> bool {
    let nq = tdd.len();
    assert!(tq.len() == nq && r.nq() == nq);
    for p in 0..P {
        v[p] = v[p].shift_out_zero();
    }
    let mut dn = [F8::zero(); P];
    let mut hi = nq;
    while hi > 0 {
        for p in 0..P {
            v[p] = v[p].zero_below(tau[p]);
        }
        if dead(v) {
            return false;
        }
        let lo = hi.saturating_sub(BLK);
        for q in (lo..hi).rev() {
            let t = tdd[q];
            let tmd = tq[q][ots::MD];
            for p in 0..P {
                v[p] = mul8::<FAST>(v[p], t);
                let d = r.cur(q, p, D_).plus(v[p]);
                r.set(q, p, D_, d);
                if LAST && q + 1 < nq {
                    let m = r.cur(q, p, M_).plus(mul8::<FAST>(dn[p], tmd));
                    r.set(q, p, M_, m);
                }
                dn[p] = d;
            }
        }
        if LAST {
            *md = (*md).min(lo);
        }
        hi = lo;
    }
    true
}

// ---------------------------------------------------------------------------------------------
// Scheduling

/// A problem in a slot: its job, the row it does next, and its special states (Forward: rows
/// count up from 1; Backward: down from L-1). Slot k is half k % 2 of pair k / 2.
#[derive(Clone, Copy)]
struct Slot<X> {
    job: usize,
    i: usize,
    x: X,
}

/// Parsers' DP rows for the pairs ([`Inter`]): two buffers that take turns as the old row
/// and the current one. `which` below is 0 for the old row's buffer, 1 for the other.
struct Pool {
    buf: [Vec<[[F8; 3]; PAIRS]>; 2],
    old: usize,
}

impl Pool {
    #[inline(always)]
    fn new(nq: usize) -> Pool {
        let b = vec![[[F8::zero(); 3]; PAIRS]; nq];
        Pool {
            buf: [b.clone(), b],
            old: 0,
        }
    }

    #[inline(always)]
    fn rows(&mut self) -> Inter<'_> {
        let [a, b] = &mut self.buf;
        if self.old == 0 {
            Inter::new(a, b)
        } else {
            Inter::new(b, a)
        }
    }

    /// The current row becomes the old one.
    #[inline(always)]
    fn flip(&mut self) {
        self.old ^= 1;
    }

    /// Puts `row` in slot `k`'s half of buffer `which`.
    #[inline(always)]
    fn load(&mut self, which: usize, k: usize, row: &[[F4; 3]]) {
        let (p, h) = (k / 2, k % 2);
        for (v, c) in self.buf[self.old ^ which].iter_mut().zip(row) {
            for s in 0..3 {
                v[p][s] = with_half(v[p][s], h, c[s]);
            }
        }
    }

    /// Copies slot `k`'s half of buffer `which` to `row`.
    #[inline(always)]
    fn unload(&self, which: usize, k: usize, row: &mut [[F4; 3]]) {
        let (p, h) = (k / 2, k % 2);
        for (v, c) in self.buf[self.old ^ which].iter().zip(row) {
            for s in 0..3 {
                c[s] = half(v[p][s], h);
            }
        }
    }

    /// Readies the problems in slots `idle`, which wait while the pairs before them do `n`
    /// rows, for those `n` turns of the buffers: their rows swap buffers if `n` is odd, so
    /// that afterwards their last row is the old one again.
    #[inline(always)]
    fn keep(&mut self, idle: &[usize], n: usize) {
        if n.is_multiple_of(2) {
            return;
        }
        for &k in idle {
            let (p, h) = (k / 2, k % 2);
            let [a, b] = &mut self.buf;
            for (u, v) in a.iter_mut().zip(b.iter_mut()) {
                for s in 0..3 {
                    let (x, y) = (half(u[p][s], h), half(v[p][s], h));
                    u[p][s] = with_half(u[p][s], h, y);
                    v[p][s] = with_half(v[p][s], h, x);
                }
            }
        }
    }

    /// Moves slot `from`'s rows to slot `to`.
    #[inline(always)]
    fn mv(&mut self, from: usize, to: usize) {
        let (pf, hf, pt, ht) = (from / 2, from % 2, to / 2, to % 2);
        for b in &mut self.buf {
            for v in b.iter_mut() {
                for s in 0..3 {
                    v[pt][s] = with_half(v[pt][s], ht, half(v[pf][s], hf));
                }
            }
        }
    }
}

/// Moves problems down into empty slots, so the busy slots come first (and with them, their
/// rows in `pool`).
#[inline(always)]
fn compact<X>(slots: &mut [Option<Slot<X>>; SLOTS], mut pool: Option<&mut Pool>) {
    let mut top = SLOTS;
    for k in 0..SLOTS {
        if slots[k].is_none() {
            while top > k + 1 && slots[top - 1].is_none() {
                top -= 1;
            }
            if top <= k + 1 {
                break;
            }
            top -= 1;
            slots[k] = slots[top].take();
            if let Some(pool) = pool.as_deref_mut() {
                pool.mv(top, k);
            }
        }
    }
}

/// The busy slots after the first 2P (those that wait while P pairs run).
fn waiting<X>(slots: &[Option<Slot<X>>; SLOTS], p: usize) -> Vec<usize> {
    (2 * p..SLOTS).filter(|&k| slots[k].is_some()).collect()
}

/// The jobs of the first `n` slots (all busy), in slot order, and the slots.
fn gather<'a, J, X>(
    jobs: &'a mut [J],
    slots: &'a mut [Option<Slot<X>>; SLOTS],
    n: usize,
) -> (Vec<&'a mut J>, Vec<&'a mut Slot<X>>) {
    let ss: Vec<&mut Slot<X>> = slots[..n].iter_mut().map(|s| s.as_mut().unwrap()).collect();
    let ks: Vec<usize> = ss.iter().map(|s| s.job).collect();
    let mut js: Vec<(usize, &mut J)> = jobs
        .iter_mut()
        .enumerate()
        .filter_map(|(k, jb)| Some((ks.iter().position(|&x| x == k)?, jb)))
        .collect();
    js.sort_by_key(|e| e.0);
    (js.into_iter().map(|e| e.1).collect(), ss)
}

/// Takes Forward jobs from `next` on until one has rows to do (finishing empty ones at once).
fn fwd_take(nq: usize, jobs: &mut [FwdJob], next: &mut usize, full: bool) -> Option<Slot<FwdX>> {
    while *next < jobs.len() {
        let k = *next;
        *next += 1;
        let jb = &mut jobs[k];
        let l = jb.dsq.len();
        let x = fwd_begin(nq, &jb.xf, l, jb.mx, full);
        if l == 0 {
            jb.sc = fwd_end(&jb.xf, jb.mx, &x, 0);
        } else {
            return Some(Slot { job: k, i: 1, x });
        }
    }
    None
}

/// Forward rows of the problems in the first 2P slots, as pairs, until one of them is done:
/// their rows in `pool` if there is one, else in their own matrices.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn fwd_run<const P: usize>(
    om: &OProfile,
    tq: &[[F8; 7]],
    tdd: &[F8],
    check: bool,
    jobs: &mut [FwdJob],
    slots: &mut [Option<Slot<FwdX>>; SLOTS],
    pool: Option<&mut Pool>,
    (tb, rbs): (&TBounds, &[Cow<[RBound]>]),
) {
    let nq = tdd.len();
    let idle = waiting(slots, P);
    let (mut js, mut ss) = gather(jobs, slots, 2 * P);
    let n = js
        .iter()
        .zip(&ss)
        .map(|(jb, s)| jb.dsq.len() + 1 - s.i)
        .min()
        .unwrap();
    if let Some(pool) = pool {
        pool.keep(&idle, n);
        for _ in 0..n {
            let mut ji = js.iter_mut();
            let mut si = ss.iter_mut();
            let mut next = || {
                let (jb, s) = (ji.next().unwrap(), si.next().unwrap());
                let i = s.i;
                s.i += 1;
                fsp(om, nq, jb, &rbs[s.job], i, &mut s.x)
            };
            let sp: [[FSp; 2]; P] = std::array::from_fn(|_| [next(), next()]);
            fwd_rows(tq, tdd, check, &mut pool.rows(), sp, tb);
            pool.flip();
        }
    } else {
        for _ in 0..n {
            let mut ji = js.iter_mut();
            let mut si = ss.iter_mut();
            let mut next = || {
                let (jb, s) = (ji.next().unwrap(), si.next().unwrap());
                let i = s.i;
                s.i += 1;
                fsplit(om, nq, jb, &rbs[s.job], i, &mut s.x)
            };
            let parts: [[_; 2]; P] = std::array::from_fn(|_| [next(), next()]);
            let mut old: [[&[[F4; 3]]; 2]; P] = [[&[]; 2]; P];
            let mut cur: [[&mut [[F4; 3]]; 2]; P] =
                std::array::from_fn(|_| [Default::default(), Default::default()]);
            let mut k = 0;
            let sp = parts.map(|[(oa, ca, sa), (ob, cb, sb)]| {
                old[k] = [oa, ob];
                cur[k] = [ca, cb];
                k += 1;
                [sa, sb]
            });
            fwd_rows(tq, tdd, check, &mut Split::new(old, cur), sp, tb);
        }
    }
}

/// [`crate::dp::fwdback::forward_batch`] on AVX2.
///
/// # Safety
/// AVX2 must be available.
#[target_feature(enable = "avx2")]
#[allow(clippy::needless_range_loop)]
pub(crate) unsafe fn forward_batch_avx2(om: &OProfile, jobs: &mut [FwdJob], full: bool) {
    let nq = nqf(om.m);
    let (tq, tdd) = trans(om, nq);
    let (t8, d8) = trans8(tq, tdd);
    let check = om.m >= 100;
    let fb = bounds(om);
    let rbs: Vec<_> = jobs
        .iter()
        .map(|j| rbounds_of(om, fb, j.rf.unwrap_or(&om.rf4)))
        .collect();
    let bd = (&fb.t, &rbs[..]);
    let mut pool = (!full).then(|| Pool::new(nq));
    let mut next = 0;
    let mut slots: [Option<Slot<FwdX>>; SLOTS] = [None; SLOTS];
    loop {
        for k in 0..SLOTS {
            if slots[k].is_none() {
                slots[k] = fwd_take(nq, jobs, &mut next, full);
                if let (Some(s), Some(pool)) = (&slots[k], pool.as_mut()) {
                    let mx = &*jobs[s.job].mx;
                    pool.load(0, k, row_ref(&mx.dp, nq, mx.row(0)));
                }
            }
        }
        compact(&mut slots, pool.as_mut());
        let busy = slots.iter().filter(|s| s.is_some()).count();
        match busy / 2 {
            3 => fwd_run::<3>(om, &t8, &d8, check, jobs, &mut slots, pool.as_mut(), bd),
            2 => fwd_run::<2>(om, &t8, &d8, check, jobs, &mut slots, pool.as_mut(), bd),
            1 => fwd_run::<1>(om, &t8, &d8, check, jobs, &mut slots, pool.as_mut(), bd),
            _ => {
                let Some(s) = slots[0].as_mut() else { break };
                // the last one: alone, on the 4-lane rows, in its own matrix
                let jb = &mut jobs[s.job];
                let l = jb.dsq.len();
                if let Some(pool) = &pool {
                    let r = jb.mx.row(s.i - 1);
                    pool.unload(0, 0, row_mut(&mut jb.mx.dp, nq, r));
                }
                let (rf, rb) = (jb.rf.unwrap_or(&om.rf4), &rbs[s.job]);
                for i in s.i..=l {
                    let c = jb.dsq[i - 1];
                    let rv = odds_in(rf, c, nq);
                    fwd_row(
                        tq,
                        tdd,
                        rv,
                        check,
                        &jb.xf,
                        jb.mx,
                        i,
                        &mut s.x,
                        &fb.t,
                        rb[c as usize],
                    );
                }
                jb.sc = fwd_end(&jb.xf, jb.mx, &s.x, l);
                slots[0] = None;
                continue;
            }
        }
        for (k, slot) in slots.iter_mut().enumerate() {
            if let Some(s) = slot {
                let jb = &mut jobs[s.job];
                let l = jb.dsq.len();
                if s.i > l {
                    if let Some(pool) = &pool {
                        // its last two rows, as the 4-lane kernel leaves them
                        let (r1, r0) = (jb.mx.row(l), jb.mx.row(l - 1));
                        pool.unload(0, k, row_mut(&mut jb.mx.dp, nq, r1));
                        pool.unload(1, k, row_mut(&mut jb.mx.dp, nq, r0));
                    }
                    jb.sc = fwd_end(&jb.xf, jb.mx, &s.x, l);
                    *slot = None;
                }
            }
        }
    }
}

/// Takes Backward jobs from `next` on until one has rows L-1..1 to do; jobs without them
/// (L = 1) are finished at once.
fn bck_take(
    om: &OProfile,
    tq: &[[F4; 7]],
    tdd: &[F4],
    jobs: &mut [BckJob],
    next: &mut usize,
    full: bool,
) -> Option<Slot<BckX>> {
    let nq = tdd.len();
    while *next < jobs.len() {
        let k = *next;
        *next += 1;
        let jb = &mut jobs[k];
        let l = jb.dsq.len();
        let x = bck_begin(tq, tdd, &jb.xf, l, jb.fwd, jb.bck, full);
        if l == 1 {
            jb.sc = bck_end(
                tq,
                odds_in(jb.rf.unwrap_or(&om.rf4), jb.dsq[0], nq),
                &jb.xf,
                jb.bck,
                &x,
                l,
            );
        } else {
            return Some(Slot {
                job: k,
                i: l - 1,
                x,
            });
        }
    }
    None
}

/// Backward rows of the problems in the first 2P slots, as pairs, until one of them is done:
/// their rows in `pool` if there is one, else in their own matrices.
#[inline(always)]
fn bck_run<const P: usize>(
    om: &OProfile,
    tq: &[[F8; 7]],
    tdd: &[F8],
    jobs: &mut [BckJob],
    slots: &mut [Option<Slot<BckX>>; SLOTS],
    pool: Option<&mut Pool>,
    (tb, rbs): (&TBounds, &[Cow<[RBound]>]),
) {
    let nq = tdd.len();
    let idle = waiting(slots, P);
    let (mut js, mut ss) = gather(jobs, slots, 2 * P);
    let n = ss.iter().map(|s| s.i).min().unwrap();
    if let Some(pool) = pool {
        pool.keep(&idle, n);
        for _ in 0..n {
            let mut ji = js.iter_mut();
            let mut si = ss.iter_mut();
            let mut next = || {
                let (jb, s) = (ji.next().unwrap(), si.next().unwrap());
                let i = s.i;
                s.i -= 1;
                bsp(om, nq, jb, &rbs[s.job], i, &mut s.x)
            };
            let sp: [[BSp; 2]; P] = std::array::from_fn(|_| [next(), next()]);
            bck_rows(tq, tdd, &mut pool.rows(), sp, tb);
            pool.flip();
        }
    } else {
        for _ in 0..n {
            let mut ji = js.iter_mut();
            let mut si = ss.iter_mut();
            let mut next = || {
                let (jb, s) = (ji.next().unwrap(), si.next().unwrap());
                let i = s.i;
                s.i -= 1;
                bsplit(om, nq, jb, &rbs[s.job], i, &mut s.x)
            };
            let parts: [[_; 2]; P] = std::array::from_fn(|_| [next(), next()]);
            let mut old: [[&[[F4; 3]]; 2]; P] = [[&[]; 2]; P];
            let mut cur: [[&mut [[F4; 3]]; 2]; P] =
                std::array::from_fn(|_| [Default::default(), Default::default()]);
            let mut k = 0;
            let sp = parts.map(|[(oa, ca, sa), (ob, cb, sb)]| {
                old[k] = [oa, ob];
                cur[k] = [ca, cb];
                k += 1;
                [sa, sb]
            });
            bck_rows(tq, tdd, &mut Split::new(old, cur), sp, tb);
        }
    }
}

/// [`crate::dp::fwdback::backward_batch`] on AVX2.
///
/// # Safety
/// AVX2 must be available.
#[target_feature(enable = "avx2")]
#[allow(clippy::needless_range_loop)]
pub(crate) unsafe fn backward_batch_avx2(om: &OProfile, jobs: &mut [BckJob], full: bool) {
    let nq = nqf(om.m);
    let (tq, tdd) = trans(om, nq);
    let (t8, d8) = trans8(tq, tdd);
    let fb = bounds(om);
    let rbs: Vec<_> = jobs
        .iter()
        .map(|j| rbounds_of(om, fb, j.rf.unwrap_or(&om.rf4)))
        .collect();
    let bd = (&fb.t, &rbs[..]);
    let mut pool = (!full).then(|| Pool::new(nq));
    let mut next = 0;
    let mut slots: [Option<Slot<BckX>>; SLOTS] = [None; SLOTS];
    loop {
        for k in 0..SLOTS {
            if slots[k].is_none() {
                slots[k] = bck_take(om, tq, tdd, jobs, &mut next, full);
                if let (Some(s), Some(pool)) = (&slots[k], pool.as_mut()) {
                    let jb = &jobs[s.job];
                    let r = jb.bck.row(jb.dsq.len());
                    pool.load(0, k, row_ref(&jb.bck.dp, nq, r));
                }
            }
        }
        compact(&mut slots, pool.as_mut());
        let busy = slots.iter().filter(|s| s.is_some()).count();
        match busy / 2 {
            3 => bck_run::<3>(om, &t8, &d8, jobs, &mut slots, pool.as_mut(), bd),
            2 => bck_run::<2>(om, &t8, &d8, jobs, &mut slots, pool.as_mut(), bd),
            1 => bck_run::<1>(om, &t8, &d8, jobs, &mut slots, pool.as_mut(), bd),
            _ => {
                let Some(s) = slots[0].as_mut() else { break };
                // the last one: alone, on the 4-lane rows, in its own matrix
                let jb = &mut jobs[s.job];
                let l = jb.dsq.len();
                if let Some(pool) = &pool {
                    let r = jb.bck.row(s.i + 1);
                    pool.unload(0, 0, row_mut(&mut jb.bck.dp, nq, r));
                }
                let (rf, rb) = (jb.rf.unwrap_or(&om.rf4), &rbs[s.job]);
                for i in (1..=s.i).rev() {
                    let c = jb.dsq[i];
                    let rv = odds_in(rf, c, nq);
                    bck_row(
                        tq,
                        tdd,
                        rv,
                        &jb.xf,
                        jb.fwd,
                        jb.bck,
                        i,
                        &mut s.x,
                        &fb.t,
                        rb[c as usize],
                    );
                }
                jb.sc = bck_end(
                    tq,
                    odds_in(jb.rf.unwrap_or(&om.rf4), jb.dsq[0], nq),
                    &jb.xf,
                    jb.bck,
                    &s.x,
                    l,
                );
                slots[0] = None;
                continue;
            }
        }
        for (k, slot) in slots.iter_mut().enumerate() {
            if let Some(s) = slot
                && s.i == 0
            {
                let jb = &mut jobs[s.job];
                let l = jb.dsq.len();
                if let Some(pool) = &pool {
                    // its last two rows, as the 4-lane kernel leaves them
                    let (r1, r2) = (jb.bck.row(1), jb.bck.row(2));
                    pool.unload(0, k, row_mut(&mut jb.bck.dp, nq, r1));
                    pool.unload(1, k, row_mut(&mut jb.bck.dp, nq, r2));
                }
                jb.sc = bck_end(
                    tq,
                    odds_in(jb.rf.unwrap_or(&om.rf4), jb.dsq[0], nq),
                    &jb.xf,
                    jb.bck,
                    &s.x,
                    l,
                );
                *slot = None;
            }
        }
    }
}

#[cfg(test)]
#[path = "fwdpair_tests.rs"]
pub(crate) mod tests;
