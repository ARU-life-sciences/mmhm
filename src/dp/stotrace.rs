//! Stochastic traceback of a full Forward matrix (`impl_sse/stotrace.c`).

use crate::dp::f4::F4;
use crate::dp::fwdback::{FMatrix, tvec, xc};
use crate::float::ftz;
use crate::oprofile::{OProfile, nqf, ots, oxs};
use crate::profile::xs;
use crate::rng::Rng;
use crate::trace::{St, Trace};

const M_: usize = 0;
const D_: usize = 1;
const I_: usize = 2;

#[inline(always)]
fn fm(a: f32, b: f32) -> f32 {
    ftz(a * b)
}

/// 2^-102. A float this large (or zero) is a multiple of 2^-125, and so is every sum or
/// difference of such floats, rounded or not; none of them can be subnormal unless it is zero.
const KAHAN_SAFE: f32 = f32::from_bits(25 << 23);

/// `esl_vec_FNorm`: Kahan sum (float), then divide; uniform if the sum is zero.
///
/// The sum is a chain of dependent additions, each of which HMMER flushes to zero for free.
/// When every input is zero or at least [`KAHAN_SAFE`] (the paths' probabilities almost always
/// are), no step of the chain can be subnormal, so it runs without the flushes and gives the
/// same bits.
pub(crate) fn fnorm(v: &mut [f32]) {
    let (mut sum, mut c) = (0.0f32, 0.0f32);
    if v.iter().all(|&x| x == 0.0 || x.abs() >= KAHAN_SAFE) {
        for &x in v.iter() {
            let y = x - c;
            let t = sum + y;
            c = (t - sum) - y;
            sum = t;
        }
    } else {
        for &x in v.iter() {
            let y = ftz(x - c);
            let t = ftz(sum + y);
            c = ftz(ftz(t - sum) - y);
            sum = t;
        }
    }
    if sum != 0.0 {
        for x in v.iter_mut() {
            *x = ftz(*x / sum);
        }
    } else {
        let u = (1.0 / v.len() as f32 as f64) as f32;
        v.fill(u);
    }
}

struct Ctx<'a> {
    om: &'a OProfile,
    ox: &'a FMatrix,
    tfv: &'a [F4],
    nq: usize,
}

/// How many steps ahead along the diagonal the traceback prefetches the cells an M state
/// will read: the matrix is far larger than the caches and each step reads a new row.
const AHEAD: usize = 8;

impl Ctx<'_> {
    fn cell(&self, i: usize, q: usize, s: usize) -> F4 {
        self.ox.dp[self.ox.at(i, q) + s]
    }

    /// Prefetch the M, D, I vectors that `select_m(i, k)` reads (row i-1, node k-1's
    /// segment), if there are any. No effect on the results.
    #[inline(always)]
    #[cfg_attr(not(x86simd), allow(unused_variables))]
    fn prefetch_m(&self, i: usize, k: usize) {
        #[cfg(x86simd)]
        if i >= 1 && k >= 2 {
            use std::arch::x86_64::{_MM_HINT_T0, _mm_prefetch};
            let at = self.ox.at(i - 1, (k - 2) % self.nq);
            if at + 2 < self.ox.dp.len() {
                let p = self.ox.dp[at..].as_ptr() as *const i8;
                // SAFETY: a prefetch never faults; both addresses are in the matrix
                #[allow(unused_unsafe)]
                unsafe {
                    _mm_prefetch::<_MM_HINT_T0>(p);
                    _mm_prefetch::<_MM_HINT_T0>(p.add(47));
                }
            }
        }
    }
    fn x(&self, i: usize, s: usize) -> f32 {
        self.ox.xmx[i][s]
    }

    fn select_m(&self, rng: &mut Rng, i: usize, k: usize) -> St {
        let (q, r) = ((k - 1) % self.nq, (k - 1) / self.nq);
        let t = &self.tfv[7 * q..7 * q + 7];
        let xb = self.x(i - 1, xc::B);
        let prev = |s: usize| {
            if q > 0 {
                self.cell(i - 1, q - 1, s)
            } else {
                self.cell(i - 1, self.nq - 1, s).shift_in_zero()
            }
        };
        let (mpv, dpv, ipv) = (prev(M_), prev(D_), prev(I_));
        let mut path = [
            fm(xb, t[ots::BM].lane(r)),
            fm(mpv.lane(r), t[ots::MM].lane(r)),
            fm(ipv.lane(r), t[ots::IM].lane(r)),
            fm(dpv.lane(r), t[ots::DM].lane(r)),
        ];
        fnorm(&mut path);
        [St::B, St::M, St::I, St::D][rng.fchoose(&path)]
    }

    fn select_d(&self, rng: &mut Rng, i: usize, k: usize) -> St {
        let nq = self.nq;
        let (q, r) = ((k - 1) % nq, (k - 1) / nq);
        let (mpv, dpv, tmd, tdd) = if q > 0 {
            (
                self.cell(i, q - 1, M_),
                self.cell(i, q - 1, D_),
                self.tfv[7 * (q - 1) + ots::MD],
                self.tfv[7 * nq + q - 1],
            )
        } else {
            (
                self.cell(i, nq - 1, M_).shift_in_zero(),
                self.cell(i, nq - 1, D_).shift_in_zero(),
                self.tfv[7 * (nq - 1) + ots::MD].shift_in_zero(),
                self.tfv[8 * nq - 1].shift_in_zero(),
            )
        };
        let mut path = [fm(mpv.lane(r), tmd.lane(r)), fm(dpv.lane(r), tdd.lane(r))];
        fnorm(&mut path);
        [St::M, St::D][rng.fchoose(&path)]
    }

    fn select_i(&self, rng: &mut Rng, i: usize, k: usize) -> St {
        let (q, r) = ((k - 1) % self.nq, (k - 1) / self.nq);
        let t = &self.tfv[7 * q..7 * q + 7];
        let mut path = [
            fm(self.cell(i - 1, q, M_).lane(r), t[ots::MI].lane(r)),
            fm(self.cell(i - 1, q, I_).lane(r), t[ots::II].lane(r)),
        ];
        fnorm(&mut path);
        [St::M, St::I][rng.fchoose(&path)]
    }

    /// C(i) from C(i-1) or E(i); J(i) from J(i-1) or E(i).
    fn select_cj(&self, rng: &mut Rng, i: usize, s: St) -> St {
        let (cell, st, end) = match s {
            St::C => (xc::C, xs::C, oxs::MOVE),
            _ => (xc::J, xs::J, oxs::LOOP),
        };
        let xf = &self.om.xf;
        let mut path = [
            fm(self.x(i - 1, cell), xf[st][oxs::LOOP]),
            fm(fm(self.x(i, xc::E), xf[xs::E][end]), self.x(i, xc::SCALE)),
        ];
        fnorm(&mut path);
        [s, St::E][rng.fchoose(&path)]
    }

    /// E(i) from any M(i,k) or D(i,k), drawn on the fly with E(i) as the normaliser.
    fn select_e(&self, rng: &mut Rng, i: usize) -> (St, usize) {
        let nq = self.nq;
        let mut sum = 0.0f64;
        let roll = rng.random();
        let norm = F4::splat((1.0 / self.x(i, xc::E) as f64) as f32);
        for pass in 0.. {
            assert!(pass < 1000, "stochastic traceback: E(i) cannot be resolved");
            for q in 0..nq {
                for (s, st) in [(M_, St::M), (D_, St::D)] {
                    let u = self.cell(i, q, s).mul_ftz(norm).to_array();
                    for (r, &v) in u.iter().enumerate() {
                        sum += v as f64;
                        if roll < sum {
                            return (st, r * nq + q + 1);
                        }
                    }
                }
            }
        }
        unreachable!()
    }

    fn select_b(&self, rng: &mut Rng, i: usize) -> St {
        let xf = &self.om.xf;
        let mut path = [
            fm(self.x(i, xc::N), xf[xs::N][oxs::MOVE]),
            fm(self.x(i, xc::J), xf[xs::J][oxs::MOVE]),
        ];
        fnorm(&mut path);
        [St::N, St::J][rng.fchoose(&path)]
    }
}

/// `p7_StochasticTrace`: a state path sampled from the full Forward matrix `ox` of a sequence of
/// length `ox.l`, into the empty trace `tr`.
pub fn stochastic_trace(rng: &mut Rng, om: &OProfile, ox: &FMatrix, tr: &mut Trace) {
    assert!(ox.full && tr.is_empty());
    let c = Ctx {
        om,
        ox,
        tfv: tvec(om),
        nq: nqf(om.m),
    };
    let (mut i, mut k) = (ox.l, 0usize);
    tr.append(St::T, 0, i as i32, 0.0);
    tr.append(St::C, 0, i as i32, 0.0);
    let mut s0 = St::C;
    while s0 != St::S {
        let s1 = match s0 {
            St::M => {
                let s = c.select_m(rng, i, k);
                k -= 1;
                i -= 1;
                s
            }
            St::D => {
                let s = c.select_d(rng, i, k);
                k -= 1;
                s
            }
            St::I => {
                let s = c.select_i(rng, i, k);
                i -= 1;
                s
            }
            St::N => {
                if i == 0 {
                    St::S
                } else {
                    St::N
                }
            }
            St::C | St::J => c.select_cj(rng, i, s0),
            St::E => {
                let (s, kk) = c.select_e(rng, i);
                k = kk;
                s
            }
            St::B => c.select_b(rng, i),
            St::S | St::T => unreachable!(),
        };
        tr.append(s1, k as i32, i as i32, 0.0);
        if s1 == St::M {
            // the next M states, if the path stays on this diagonal
            if s0 == St::M {
                if i > AHEAD && k > AHEAD {
                    c.prefetch_m(i - AHEAD, k - AHEAD);
                }
            } else {
                for d in 0..=AHEAD.min(i).min(k) {
                    c.prefetch_m(i - d, k - d);
                }
            }
        }
        if matches!(s1, St::N | St::J | St::C) && s1 == s0 {
            i -= 1;
        }
        s0 = s1;
    }
    tr.m = om.m;
    tr.l = ox.l;
    tr.reverse();
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `fnorm` with every step flushed, as HMMER computes it.
    fn fnorm_ftz(v: &mut [f32]) {
        let (mut sum, mut c) = (0.0f32, 0.0f32);
        for &x in v.iter() {
            let y = ftz(x - c);
            let t = ftz(sum + y);
            c = ftz(ftz(t - sum) - y);
            sum = t;
        }
        if sum != 0.0 {
            for x in v.iter_mut() {
                *x = ftz(*x / sum);
            }
        } else {
            let u = (1.0 / v.len() as f32 as f64) as f32;
            v.fill(u);
        }
    }

    /// The unflushed Kahan chain gives HMMER's bits: random vectors of 2 and 4 values over a
    /// wide range of magnitudes (zeros, values near 2^-102 and near the smallest normal, which
    /// take the flushed path, and ratios that make the divisions subnormal).
    #[test]
    fn fnorm_fast_path_is_exact() {
        let mut s = 0x9e3779b97f4a7c15u64;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        let mut fast = 0;
        for t in 0..2_000_000 {
            let n = if t % 2 == 0 { 2 } else { 4 };
            let mut v = [0.0f32; 4];
            for x in v.iter_mut().take(n) {
                let r = next();
                *x = match r % 8 {
                    0 => 0.0,
                    1 => f32::MIN_POSITIVE * (1.0 + (r >> 40) as f32 / (1u64 << 24) as f32),
                    2 => KAHAN_SAFE * (1.0 + (r >> 40) as f32 / (1u64 << 24) as f32),
                    _ => {
                        let e = ((r >> 8) % 140) as i32 - 120;
                        (1.0 + (r >> 40) as f32 / (1u64 << 24) as f32) * 2f32.powi(e)
                    }
                };
                *x = ftz(*x);
            }
            let v = &mut v[..n];
            if v.iter().all(|&x| x == 0.0 || x >= KAHAN_SAFE) {
                fast += 1;
            }
            let mut a = v.to_vec();
            let mut b = v.to_vec();
            fnorm(&mut a);
            fnorm_ftz(&mut b);
            let (a, b): (Vec<u32>, Vec<u32>) = (
                a.iter().map(|x| x.to_bits()).collect(),
                b.iter().map(|x| x.to_bits()).collect(),
            );
            assert_eq!(a, b, "input {v:?}");
        }
        assert!(fast > 500_000, "fast path taken {fast} times");
    }
}
