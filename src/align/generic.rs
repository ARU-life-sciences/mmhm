//! `hmmalign`'s fallback when posterior decoding overflows (`p7_tracealign_computeTraces`):
//! HMMER's generic log-space Forward and Backward on the unilocal profile, then
//! `p7_GDecoding`, `p7_GOptimalAccuracy` and `p7_GOATrace` (`generic_decoding.c`,
//! `generic_optacc.c`).
//!
//! The striped decoding overflows when Backward outgrows Forward's scale factors, takes its own,
//! and the product of their ratios runs to infinity; in unihit mode that happens when the target
//! holds strong copies of the model (two tandem copies of fn3's consensus are enough). HMMER
//! then redoes the sequence with these slower routines.
//!
//! As in [`super::ieee`], nothing is flushed to zero (`hmmalign` leaves the floating-point
//! environment alone). Forward and Backward are [`crate::cm::gdp`]'s (log-space sums of normal
//! floats never become subnormal; `p7_GForward` initialises the logsum table itself). The
//! accuracy fill mixes float and double as the C does: `TSCDELTA()` is a double (`FLT_MIN` or
//! `1.0`), so the main states are maxima of double products stored as floats, while the special
//! states use float factors.

// the fallback behind align::trace (its only caller); not API
#![doc(hidden)]

use crate::cm::gdp::{GMatrix, g_backward, g_forward, gx};
use crate::profile::{Profile, ts, xs};
use crate::trace::{St, Trace};

const MS: usize = 0;
const IS: usize = 1;
const DS: usize = 2;

/// A generic matrix laid out as `P7_GMX` ([`GMatrix`]): rows 0..=L, nodes 0..=M of M, I, D,
/// and the five special states per row.
struct Mx {
    m: usize,
    l: usize,
    dp: Vec<f32>,
    xmx: Vec<f32>,
}

impl Mx {
    fn new(m: usize, l: usize) -> Mx {
        Mx {
            m,
            l,
            dp: vec![0.0; (l + 1) * (m + 1) * 3],
            xmx: vec![0.0; (l + 1) * 5],
        }
    }
    #[inline(always)]
    fn at(&self, i: usize, k: usize, s: usize) -> usize {
        (i * (self.m + 1) + k) * 3 + s
    }
    #[inline(always)]
    fn c(&self, i: usize, k: usize, s: usize) -> f32 {
        self.dp[self.at(i, k, s)]
    }
    #[inline(always)]
    fn set(&mut self, i: usize, k: usize, s: usize, v: f32) {
        let a = self.at(i, k, s);
        self.dp[a] = v;
    }
    #[inline(always)]
    fn x(&self, i: usize, s: usize) -> f32 {
        self.xmx[i * 5 + s]
    }
    #[inline(always)]
    fn setx(&mut self, i: usize, s: usize, v: f32) {
        self.xmx[i * 5 + s] = v;
    }
}

/// The C library's `expf`, unflushed and never constant-folded.
#[inline(always)]
fn expf(x: f32) -> f32 {
    std::hint::black_box(x).exp()
}

/// `TSCDELTA(s, k)`: `FLT_MIN` where the transition is impossible, else 1 (a double).
#[inline(always)]
fn delta(gm: &Profile, s: usize, k: usize) -> f64 {
    if gm.tsc[k][s] == f32::NEG_INFINITY {
        f32::MIN_POSITIVE as f64
    } else {
        1.0
    }
}

/// The float factor HMMER uses for a special transition: `FLT_MIN` where impossible, else 1.
#[inline(always)]
fn xdelta(v: f32) -> f32 {
    if v == f32::NEG_INFINITY {
        f32::MIN_POSITIVE
    } else {
        1.0
    }
}

/// `ESL_MAX(a, b)`: `a > b ? a : b`.
#[inline(always)]
fn max64(a: f64, b: f64) -> f64 {
    if a > b { a } else { b }
}

#[inline(always)]
fn max32(a: f32, b: f32) -> f32 {
    if a > b { a } else { b }
}

/// `p7_GDecoding(gm, fwd, bck, pp)`.
fn decoding(gm: &Profile, fwd: &GMatrix, bck: &GMatrix) -> Mx {
    let (m, l) = (gm.m, fwd.l);
    let mut pp = Mx::new(m, l);
    let xsc = &gm.xsc;
    let overall = fwd.x(l, gx::C) + xsc[xs::C][xs::MOVE];
    // row 0 and node 0 stay zero
    for i in 1..=l {
        let mut denom: f32 = 0.0;
        for k in 1..m {
            let v = expf(fwd.cell(i, k, MS) + bck.cell(i, k, MS) - overall);
            pp.set(i, k, MS, v);
            denom += v;
            let v = expf(fwd.cell(i, k, IS) + bck.cell(i, k, IS) - overall);
            pp.set(i, k, IS, v);
            denom += v;
        }
        let v = expf(fwd.cell(i, m, MS) + bck.cell(i, m, MS) - overall);
        pp.set(i, m, MS, v);
        denom += v;
        let sx =
            |s: usize, t: usize| expf(fwd.x(i - 1, s) + bck.x(i, s) + xsc[t][xs::LOOP] - overall);
        let (n, j, c) = (sx(gx::N, xs::N), sx(gx::J, xs::J), sx(gx::C, xs::C));
        denom += n + j + c;
        let denom = (1.0 / denom as f64) as f32;
        for k in 1..m {
            let a = pp.at(i, k, MS);
            pp.dp[a] *= denom;
            pp.dp[a + 1] *= denom;
        }
        let a = pp.at(i, m, MS);
        pp.dp[a] *= denom;
        pp.setx(i, gx::N, n * denom);
        pp.setx(i, gx::J, j * denom);
        pp.setx(i, gx::C, c * denom);
    }
    pp
}

/// `p7_GOptimalAccuracy(gm, pp, gx)`: the accuracy matrix.
fn optimal_accuracy(gm: &Profile, pp: &Mx) -> Mx {
    let (m, l) = (gm.m, pp.l);
    let mut g = Mx::new(m, l);
    let ni = f32::NEG_INFINITY;
    let esc: f32 = if gm.mode.is_local() { 1.0 } else { 0.0 };
    let xsc = &gm.xsc;
    g.setx(0, gx::N, 0.0);
    g.setx(0, gx::B, 0.0);
    g.setx(0, gx::E, ni);
    g.setx(0, gx::C, ni);
    g.setx(0, gx::J, ni);
    for k in 0..=m {
        for s in [MS, IS, DS] {
            g.set(0, k, s, ni);
        }
    }
    // M_k from row i-1 and the posterior of M_k at row i
    let mcell = |g: &Mx, i: usize, k: usize| -> f32 {
        let p = pp.c(i, k, MS);
        max64(
            max64(
                delta(gm, ts::MM, k - 1) * (g.c(i - 1, k - 1, MS) + p) as f64,
                delta(gm, ts::IM, k - 1) * (g.c(i - 1, k - 1, IS) + p) as f64,
            ),
            max64(
                delta(gm, ts::DM, k - 1) * (g.c(i - 1, k - 1, DS) + p) as f64,
                delta(gm, ts::BM, k - 1) * (g.x(i - 1, gx::B) + p) as f64,
            ),
        ) as f32
    };
    let dcell = |g: &Mx, i: usize, k: usize| -> f32 {
        max64(
            delta(gm, ts::MD, k - 1) * g.c(i, k - 1, MS) as f64,
            delta(gm, ts::DD, k - 1) * g.c(i, k - 1, DS) as f64,
        ) as f32
    };
    for i in 1..=l {
        for s in [MS, IS, DS] {
            g.set(i, 0, s, ni);
        }
        g.setx(i, gx::E, ni);
        for k in 1..m {
            let mk = mcell(&g, i, k);
            g.set(i, k, MS, mk);
            let e = max32(g.x(i, gx::E), esc * mk);
            g.setx(i, gx::E, e);
            let p = pp.c(i, k, IS);
            let ik = max64(
                delta(gm, ts::MI, k) * (g.c(i - 1, k, MS) + p) as f64,
                delta(gm, ts::II, k) * (g.c(i - 1, k, IS) + p) as f64,
            ) as f32;
            g.set(i, k, IS, ik);
            let dk = dcell(&g, i, k);
            g.set(i, k, DS, dk);
        }
        let mm = mcell(&g, i, m);
        g.set(i, m, MS, mm);
        let dm = dcell(&g, i, m);
        g.set(i, m, DS, dm);
        let e = max32(g.x(i, gx::E), max32(mm, dm));
        g.setx(i, gx::E, e);

        let t1 = xdelta(xsc[xs::J][xs::LOOP]);
        let t2 = xdelta(xsc[xs::E][xs::LOOP]);
        let j = max32(
            t1 * (g.x(i - 1, gx::J) + pp.x(i, gx::J)),
            t2 * g.x(i, gx::E),
        );
        g.setx(i, gx::J, j);
        let t1 = xdelta(xsc[xs::C][xs::LOOP]);
        let t2 = xdelta(xsc[xs::E][xs::MOVE]);
        let c = max32(
            t1 * (g.x(i - 1, gx::C) + pp.x(i, gx::C)),
            t2 * g.x(i, gx::E),
        );
        g.setx(i, gx::C, c);
        let t1 = xdelta(xsc[xs::N][xs::LOOP]);
        let n = t1 * (g.x(i - 1, gx::N) + pp.x(i, gx::N));
        g.setx(i, gx::N, n);
        let t1 = xdelta(xsc[xs::N][xs::MOVE]);
        let t2 = xdelta(xsc[xs::J][xs::MOVE]);
        let b = max32(t1 * g.x(i, gx::N), t2 * g.x(i, gx::J));
        g.setx(i, gx::B, b);
    }
    g
}

/// `get_postprob`.
fn postprob(pp: &Mx, cur: St, prv: St, k: usize, i: usize) -> f32 {
    match cur {
        St::M => pp.c(i, k, MS),
        St::I => pp.c(i, k, IS),
        St::N if prv == cur => pp.x(i, gx::N),
        St::N | St::C if prv == cur => pp.x(i, gx::C),
        St::N | St::C | St::J if prv == cur => pp.x(i, gx::J),
        _ => 0.0,
    }
}

/// `p7_GOATrace`: the traceback of the accuracy matrix `g`, into the empty trace `tr`.
fn oa_trace(gm: &Profile, pp: &Mx, g: &Mx, tr: &mut Trace) {
    let xsc = &gm.xsc;
    let (mut i, mut k) = (g.l, 0usize);
    tr.append(St::T, 0, i as i32, 0.0);
    tr.append(St::C, 0, i as i32, 0.0);
    let mut sprv = St::C;
    while sprv != St::S {
        let scur = match sprv {
            St::M => {
                // path[] is a float array of double products; esl_vec_FArgMax keeps the first
                let path = [
                    (delta(gm, ts::MM, k - 1) * g.c(i - 1, k - 1, MS) as f64) as f32,
                    (delta(gm, ts::IM, k - 1) * g.c(i - 1, k - 1, IS) as f64) as f32,
                    (delta(gm, ts::DM, k - 1) * g.c(i - 1, k - 1, DS) as f64) as f32,
                    (delta(gm, ts::BM, k - 1) * g.x(i - 1, gx::B) as f64) as f32,
                ];
                let mut best = 0;
                for z in 1..4 {
                    if path[z] > path[best] {
                        best = z;
                    }
                }
                k -= 1;
                i -= 1;
                [St::M, St::I, St::D, St::B][best]
            }
            St::D => {
                let p0 = (delta(gm, ts::MD, k - 1) * g.c(i, k - 1, MS) as f64) as f32;
                let p1 = (delta(gm, ts::DD, k - 1) * g.c(i, k - 1, DS) as f64) as f32;
                k -= 1;
                if p0 >= p1 { St::M } else { St::D }
            }
            St::I => {
                let p0 = (delta(gm, ts::MI, k) * g.c(i - 1, k, MS) as f64) as f32;
                let p1 = (delta(gm, ts::II, k) * g.c(i - 1, k, IS) as f64) as f32;
                i -= 1;
                if p0 >= p1 { St::M } else { St::I }
            }
            St::N => {
                if i == 0 {
                    St::S
                } else {
                    St::N
                }
            }
            St::C => {
                let t1 = xdelta(xsc[xs::C][xs::LOOP]);
                let t2 = xdelta(xsc[xs::E][xs::MOVE]);
                let p0 = t1 * (g.x(i - 1, gx::C) + pp.x(i, gx::C));
                let p1 = t2 * g.x(i, gx::E);
                if p0 > p1 { St::C } else { St::E }
            }
            St::J => {
                let t1 = xdelta(xsc[xs::J][xs::LOOP]);
                let t2 = xdelta(xsc[xs::E][xs::LOOP]);
                let p0 = t1 * (g.x(i - 1, gx::J) + pp.x(i, gx::J));
                let p1 = t2 * g.x(i, gx::E);
                if p0 > p1 { St::J } else { St::E }
            }
            St::E => {
                if gm.mode.is_local() {
                    let (mut max, mut smax, mut kmax) = (f32::NEG_INFINITY, None, 0);
                    for kk in 1..=gm.m {
                        if g.c(i, kk, MS) >= max {
                            (max, smax, kmax) = (g.c(i, kk, MS), Some(St::M), kk);
                        }
                        if g.c(i, kk, DS) > max {
                            (max, smax, kmax) = (g.c(i, kk, DS), Some(St::D), kk);
                        }
                    }
                    k = kmax;
                    smax.expect("OA traceback choice failed")
                } else {
                    k = gm.m;
                    if g.c(i, gm.m, MS) >= g.c(i, gm.m, DS) {
                        St::M
                    } else {
                        St::D
                    }
                }
            }
            St::B => {
                let t1 = xdelta(xsc[xs::N][xs::MOVE]);
                let t2 = xdelta(xsc[xs::J][xs::MOVE]);
                if t1 * g.x(i, gx::N) > t2 * g.x(i, gx::J) {
                    St::N
                } else {
                    St::J
                }
            }
            St::S | St::T => unreachable!("bogus state in traceback"),
        };
        let p = postprob(pp, scur, sprv, k, i);
        tr.append(scur, k as i32, i as i32, p);
        if matches!(scur, St::N | St::J | St::C) && scur == sprv {
            i -= 1;
        }
        sprv = scur;
    }
    tr.m = gm.m;
    tr.l = g.l;
    tr.reverse();
}

/// The optimal accuracy trace of `dsq` (length >= 1) by the generic route, with `gm`
/// configured for its length (`p7_ReconfigLength`), into the empty trace `tr`.
pub fn trace(gm: &Profile, dsq: &[u8], tr: &mut Trace) {
    let (mut fwd, mut bck) = (GMatrix::new(), GMatrix::new());
    g_forward(dsq, gm, &mut fwd);
    g_backward(dsq, gm, &mut bck);
    let pp = decoding(gm, &fwd, &bck);
    drop((fwd, bck));
    let g = optimal_accuracy(gm, &pp);
    oa_trace(gm, &pp, &g, tr);
}
