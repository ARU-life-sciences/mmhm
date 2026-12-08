//! Optimal accuracy alignment (`impl_sse/optacc.c`): the path maximising the summed posterior
//! probability of its residues, from a posterior matrix, and its traceback.

use crate::dp::f4::F4;
use crate::dp::fwdback::{FMatrix, tvec, xc};
use crate::oprofile::{OProfile, nqf, ots, oxs};
use crate::profile::xs;
use crate::trace::{St, Trace};

const M_: usize = 0;
const D_: usize = 1;
const I_: usize = 2;

#[inline(always)]
fn fmax(a: f32, b: f32) -> f32 {
    if a > b { a } else { b }
}

/// `p7_OptimalAccuracy`: fills `ox` (full, same size as `pp`) and returns the expected number of
/// correctly aligned residues of the best path.
#[allow(clippy::needless_range_loop)]
pub fn optimal_accuracy(om: &OProfile, pp: &FMatrix, ox: &mut FMatrix) -> f32 {
    let l = pp.l;
    let nq = nqf(om.m);
    assert!(pp.full && pp.q == nq);
    ox.resize(nq, l, true); // (keeps the scale column, which HMMER leaves as it was)
    let tfv = tvec(om);
    let xf = &om.xf;
    let inf = F4::splat(f32::NEG_INFINITY);
    for q in 0..nq {
        let c = ox.at(0, q);
        ox.dp[c..c + 3].fill(inf);
    }
    {
        let x0 = &mut ox.xmx[0];
        x0[xc::E] = f32::NEG_INFINITY;
        x0[xc::N] = 0.0;
        x0[xc::J] = f32::NEG_INFINITY;
        x0[xc::B] = 0.0;
        x0[xc::C] = f32::NEG_INFINITY;
    }
    let tdd = &tfv[7 * nq..8 * nq];
    for i in 1..=l {
        let mut dcv = inf;
        let mut xev = inf;
        let xbv = F4::splat(ox.xmx[i - 1][xc::B]);
        let last = ox.at(i - 1, nq - 1);
        let mut mpv = ox.dp[last + M_].shift_in(inf);
        let mut dpv = ox.dp[last + D_].shift_in(inf);
        let mut ipv = ox.dp[last + I_].shift_in(inf);
        for q in 0..nq {
            let t = &tfv[7 * q..7 * q + 7];
            let p = pp.at(i, q);
            let mut sv = t[ots::BM].gt0_and(xbv);
            sv = sv.max(t[ots::MM].gt0_and(mpv));
            sv = sv.max(t[ots::IM].gt0_and(ipv));
            sv = sv.max(t[ots::DM].gt0_and(dpv));
            sv = sv.plus(pp.dp[p + M_]);
            xev = xev.max(sv);
            let pr = ox.at(i - 1, q);
            mpv = ox.dp[pr + M_];
            dpv = ox.dp[pr + D_];
            ipv = ox.dp[pr + I_];
            let c = ox.at(i, q);
            ox.dp[c + M_] = sv;
            ox.dp[c + D_] = dcv;
            dcv = t[ots::MD].gt0_and(sv);
            let mut sv = t[ots::MI].gt0_and(mpv);
            sv = sv.max(t[ots::II].gt0_and(ipv));
            ox.dp[c + I_] = sv.plus(pp.dp[p + I_]);
        }
        dcv = dcv.shift_in(inf);
        for q in 0..nq {
            let c = ox.at(i, q) + D_;
            ox.dp[c] = dcv.max(ox.dp[c]);
            dcv = tdd[q].gt0_and(ox.dp[c]);
        }
        for _ in 1..4 {
            dcv = dcv.shift_in(inf);
            for q in 0..nq {
                let c = ox.at(i, q) + D_;
                ox.dp[c] = dcv.max(ox.dp[c]);
                dcv = tdd[q].gt0_and(dcv);
            }
        }
        for q in 0..nq {
            xev = xev.max(ox.dp[ox.at(i, q) + D_]);
        }
        let e = xev.hmax();
        let (prev, ppx) = (ox.xmx[i - 1], pp.xmx[i]);
        let on = |s: usize, t: usize| xf[s][t] != 0.0;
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
        let x = &mut ox.xmx[i];
        x[xc::E] = e;
        x[xc::J] = j;
        x[xc::C] = c;
        x[xc::N] = n;
        x[xc::B] = b;
    }
    ox.xmx[l][xc::C]
}

struct Ctx<'a> {
    om: &'a OProfile,
    pp: &'a FMatrix,
    ox: &'a FMatrix,
    tfv: &'a [F4],
    nq: usize,
}

impl Ctx<'_> {
    fn cell(&self, i: usize, q: usize, s: usize) -> F4 {
        self.ox.dp[self.ox.at(i, q) + s]
    }
    fn on(&self, s: usize, t: usize) -> bool {
        self.om.xf[s][t] != 0.0
    }

    fn select_m(&self, i: usize, k: usize) -> St {
        let (q, r) = ((k - 1) % self.nq, (k - 1) / self.nq);
        let t = &self.tfv[7 * q..7 * q + 7];
        let xb = self.ox.xmx[i - 1][xc::B];
        let prev = |s: usize| {
            if q > 0 {
                self.cell(i - 1, q - 1, s)
            } else {
                self.cell(i - 1, self.nq - 1, s).shift_in_zero()
            }
        };
        let pick = |t: F4, v: f32| {
            if t.lane(r) == 0.0 {
                f32::NEG_INFINITY
            } else {
                v
            }
        };
        // ordered so that the preferred choice on a tie comes first
        let path = [
            pick(t[ots::MM], prev(M_).lane(r)),
            pick(t[ots::IM], prev(I_).lane(r)),
            pick(t[ots::DM], prev(D_).lane(r)),
            pick(t[ots::BM], xb),
        ];
        let mut best = 0;
        for z in 1..4 {
            if path[z] > path[best] {
                best = z;
            }
        }
        [St::M, St::I, St::D, St::B][best]
    }

    fn select_d(&self, i: usize, k: usize) -> St {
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
        let p0 = if tmd.lane(r) == 0.0 {
            f32::NEG_INFINITY
        } else {
            mpv.lane(r)
        };
        let p1 = if tdd.lane(r) == 0.0 {
            f32::NEG_INFINITY
        } else {
            dpv.lane(r)
        };
        if p0 >= p1 { St::M } else { St::D }
    }

    fn select_i(&self, i: usize, k: usize) -> St {
        let (q, r) = ((k - 1) % self.nq, (k - 1) / self.nq);
        let t = &self.tfv[7 * q..7 * q + 7];
        let p0 = if t[ots::MI].lane(r) == 0.0 {
            f32::NEG_INFINITY
        } else {
            self.cell(i - 1, q, M_).lane(r)
        };
        let p1 = if t[ots::II].lane(r) == 0.0 {
            f32::NEG_INFINITY
        } else {
            self.cell(i - 1, q, I_).lane(r)
        };
        if p0 >= p1 { St::M } else { St::I }
    }

    fn select_cj(&self, i: usize, s: St) -> St {
        let (cell, st, end) = match s {
            St::C => (xc::C, xs::C, oxs::MOVE),
            _ => (xc::J, xs::J, oxs::LOOP),
        };
        let p0 = if self.on(st, oxs::LOOP) {
            self.ox.xmx[i - 1][cell] + self.pp.xmx[i][cell]
        } else {
            f32::NEG_INFINITY
        };
        let p1 = if self.on(xs::E, end) {
            self.ox.xmx[i][xc::E]
        } else {
            f32::NEG_INFINITY
        };
        if p0 > p1 { s } else { St::E }
    }

    fn select_e(&self, i: usize) -> (St, usize) {
        let nq = self.nq;
        let mut max = f32::NEG_INFINITY;
        let (mut smax, mut kmax) = (St::M, 0);
        for q in 0..nq {
            for (r, v) in self.cell(i, q, M_).to_array().into_iter().enumerate() {
                if v >= max {
                    (max, smax, kmax) = (v, St::M, r * nq + q + 1);
                }
            }
            for (r, v) in self.cell(i, q, D_).to_array().into_iter().enumerate() {
                if v > max {
                    (max, smax, kmax) = (v, St::D, r * nq + q + 1);
                }
            }
        }
        (smax, kmax)
    }

    fn select_b(&self, i: usize) -> St {
        let p0 = if self.on(xs::N, oxs::MOVE) {
            self.ox.xmx[i][xc::N]
        } else {
            f32::NEG_INFINITY
        };
        let p1 = if self.on(xs::J, oxs::MOVE) {
            self.ox.xmx[i][xc::J]
        } else {
            f32::NEG_INFINITY
        };
        if p0 > p1 { St::N } else { St::J }
    }

    /// `get_postprob`: the posterior of the residue state `cur` emits at row i.
    fn postprob(&self, cur: St, prv: St, k: usize, i: usize) -> f32 {
        let lane = |s: usize| {
            let (q, r) = ((k - 1) % self.nq, (k - 1) / self.nq);
            self.pp.dp[self.pp.at(i, q) + s].lane(r)
        };
        match cur {
            St::M => lane(M_),
            St::I => lane(I_),
            St::N if prv == cur => self.pp.xmx[i][xc::N],
            St::N | St::C if prv == cur => self.pp.xmx[i][xc::C],
            St::N | St::C | St::J if prv == cur => self.pp.xmx[i][xc::J],
            _ => 0.0,
        }
    }
}

/// `p7_OATrace`: the optimal accuracy path from the OA matrix `ox` and posteriors `pp`, into the
/// empty trace `tr` (built with posteriors).
pub fn oa_trace(om: &OProfile, pp: &FMatrix, ox: &FMatrix, tr: &mut Trace) {
    assert!(tr.is_empty() && tr.with_pp);
    let c = Ctx {
        om,
        pp,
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
                let s = c.select_m(i, k);
                k -= 1;
                i -= 1;
                s
            }
            St::D => {
                let s = c.select_d(i, k);
                k -= 1;
                s
            }
            St::I => {
                let s = c.select_i(i, k);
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
            St::C | St::J => c.select_cj(i, s0),
            St::E => {
                let (s, kk) = c.select_e(i);
                k = kk;
                s
            }
            St::B => c.select_b(i),
            St::S | St::T => unreachable!(),
        };
        let p = c.postprob(s1, s0, k, i);
        tr.append(s1, k as i32, i as i32, p);
        if matches!(s1, St::N | St::J | St::C) && s1 == s0 {
            i -= 1;
        }
        s0 = s1;
    }
    tr.m = om.m;
    tr.l = ox.l;
    tr.reverse();
}
