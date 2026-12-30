//! HMMER 3.4's generic (scalar, log-space) dynamic programming on a [`Profile`], which Infernal
//! runs on the filter HMM in glocal mode to define envelopes: `p7_GForward`, `p7_GBackward`
//! (`generic_fwdback.c`), `p7_GDomainDecoding` (`generic_decoding.c`) and
//! `p7_GStochasticTrace` (`generic_stotrace.c`).
//!
//! The recursions are written term by term in HMMER's order, with HMMER's `p7_FLogsum`, so the
//! matrices are the same floats. They add log-space scores without the flush to zero that
//! HMMER's FTZ mode would apply: two floats whose magnitudes are at least 2^-102 add to a
//! multiple of 2^-125, which is zero or normal, and no score of the profile or the matrices is
//! that close to zero without being zero (the smallest nonzero step of the logsum table is
//! about 1e-7).

// public for crate::align::generic and cm::p7envdef, not API
#![doc(hidden)]

use crate::float::{expf, ftz, logf, to_f32};
use crate::logsum::flogsum;
use crate::profile::{Profile, ts, xs};
use crate::rng::Rng;
use crate::trace::{St, Trace};

/// Main states of a row cell (`p7G_M`, `p7G_I`, `p7G_D`).
const MS: usize = 0;
const IS: usize = 1;
const DS: usize = 2;
/// Special states of a row (`p7G_E` ... `p7G_C`).
pub mod gx {
    pub const E: usize = 0;
    pub const N: usize = 1;
    pub const J: usize = 2;
    pub const B: usize = 3;
    pub const C: usize = 4;
}

/// `P7_GMX`: a full matrix, rows 0..=L, cells 0..=M of three states, and five special states
/// per row.
#[derive(Clone, Debug, Default)]
pub struct GMatrix {
    pub m: usize,
    pub l: usize,
    pub dp: Vec<f32>,
    pub xmx: Vec<f32>,
}

impl GMatrix {
    pub fn new() -> GMatrix {
        GMatrix::default()
    }

    fn shape(&mut self, m: usize, l: usize) {
        self.m = m;
        self.l = l;
        let n = (l + 1) * (m + 1) * 3;
        if self.dp.len() < n {
            self.dp.resize(n, 0.0);
        }
        if self.xmx.len() < (l + 1) * 5 {
            self.xmx.resize((l + 1) * 5, 0.0);
        }
    }

    #[inline(always)]
    fn at(&self, i: usize, k: usize, s: usize) -> usize {
        (i * (self.m + 1) + k) * 3 + s
    }

    /// Cell `s` (0 M, 1 I, 2 D) of node `k` in row `i`.
    #[inline(always)]
    pub fn cell(&self, i: usize, k: usize, s: usize) -> f32 {
        self.dp[self.at(i, k, s)]
    }

    /// Special state `s` ([`gx`]) of row `i`.
    #[inline(always)]
    pub fn x(&self, i: usize, s: usize) -> f32 {
        self.xmx[i * 5 + s]
    }
}

#[inline(always)]
fn tsc(gm: &Profile, k: usize, s: usize) -> f32 {
    gm.tsc[k][s]
}

/// The match and insert scores of residue `x` at every node: `[k*2]` match, `[k*2+1]` insert.
#[inline(always)]
fn rsc_row(gm: &Profile, x: u8) -> &[f32] {
    let w = (gm.m + 1) * 2;
    let o = x as usize * w;
    &gm.rsc[o..o + w]
}

/// `p7_GForward`: fills `mx` for `dsq` (digital residues, unpadded) and returns the Forward
/// score in nats.
pub fn g_forward(dsq: &[u8], gm: &Profile, mx: &mut GMatrix) -> f32 {
    let (m, l) = (gm.m, dsq.len());
    mx.shape(m, l);
    let ni = f32::NEG_INFINITY;
    let esc = if gm.mode.is_local() { 0.0 } else { ni };
    let xsc = &gm.xsc;
    let row = (m + 1) * 3;
    let (dp, xmx) = (&mut mx.dp, &mut mx.xmx);
    xmx[gx::N] = 0.0;
    xmx[gx::B] = xsc[xs::N][xs::MOVE];
    xmx[gx::E] = ni;
    xmx[gx::C] = ni;
    xmx[gx::J] = ni;
    dp[..row].fill(ni);
    for i in 1..=l {
        let r = rsc_row(gm, dsq[i - 1]);
        let (prev, cur) = dp[(i - 1) * row..(i + 1) * row].split_at_mut(row);
        let xp = (i - 1) * 5;
        let bprev = xmx[xp + gx::B];
        cur[MS] = ni;
        cur[IS] = ni;
        cur[DS] = ni;
        let mut e = ni;
        for k in 1..m {
            let t1 = &gm.tsc[k - 1];
            let sc = flogsum(
                flogsum(
                    prev[(k - 1) * 3 + MS] + t1[ts::MM],
                    prev[(k - 1) * 3 + IS] + t1[ts::IM],
                ),
                flogsum(bprev + t1[ts::BM], prev[(k - 1) * 3 + DS] + t1[ts::DM]),
            );
            let mk = sc + r[k * 2];
            cur[k * 3 + MS] = mk;
            let t = &gm.tsc[k];
            let sc = flogsum(prev[k * 3 + MS] + t[ts::MI], prev[k * 3 + IS] + t[ts::II]);
            cur[k * 3 + IS] = sc + r[k * 2 + 1];
            let dk = flogsum(
                cur[(k - 1) * 3 + MS] + t1[ts::MD],
                cur[(k - 1) * 3 + DS] + t1[ts::DD],
            );
            cur[k * 3 + DS] = dk;
            e = flogsum(flogsum(mk + esc, dk + esc), e);
        }
        let t1 = &gm.tsc[m - 1];
        let sc = flogsum(
            flogsum(
                prev[(m - 1) * 3 + MS] + t1[ts::MM],
                prev[(m - 1) * 3 + IS] + t1[ts::IM],
            ),
            flogsum(bprev + t1[ts::BM], prev[(m - 1) * 3 + DS] + t1[ts::DM]),
        );
        let mm = sc + r[m * 2];
        cur[m * 3 + MS] = mm;
        cur[m * 3 + IS] = ni;
        let dm = flogsum(
            cur[(m - 1) * 3 + MS] + t1[ts::MD],
            cur[(m - 1) * 3 + DS] + t1[ts::DD],
        );
        cur[m * 3 + DS] = dm;
        e = flogsum(flogsum(mm, dm), e);
        let xi = i * 5;
        xmx[xi + gx::E] = e;
        xmx[xi + gx::J] = flogsum(
            xmx[xp + gx::J] + xsc[xs::J][xs::LOOP],
            e + xsc[xs::E][xs::LOOP],
        );
        xmx[xi + gx::C] = flogsum(
            xmx[xp + gx::C] + xsc[xs::C][xs::LOOP],
            e + xsc[xs::E][xs::MOVE],
        );
        xmx[xi + gx::N] = xmx[xp + gx::N] + xsc[xs::N][xs::LOOP];
        xmx[xi + gx::B] = flogsum(
            xmx[xi + gx::N] + xsc[xs::N][xs::MOVE],
            xmx[xi + gx::J] + xsc[xs::J][xs::MOVE],
        );
    }
    xmx[l * 5 + gx::C] + xsc[xs::C][xs::MOVE]
}

/// `p7_GBackward`: fills `mx` and returns the Backward score in nats.
pub fn g_backward(dsq: &[u8], gm: &Profile, mx: &mut GMatrix) -> f32 {
    let (m, l) = (gm.m, dsq.len());
    mx.shape(m, l);
    let ni = f32::NEG_INFINITY;
    let esc = if gm.mode.is_local() { 0.0 } else { ni };
    let xsc = &gm.xsc;
    let row = (m + 1) * 3;
    let (dp, xmx) = (&mut mx.dp, &mut mx.xmx);

    // row L
    let xl = l * 5;
    xmx[xl + gx::J] = ni;
    xmx[xl + gx::B] = ni;
    xmx[xl + gx::N] = ni;
    xmx[xl + gx::C] = xsc[xs::C][xs::MOVE];
    xmx[xl + gx::E] = xmx[xl + gx::C] + xsc[xs::E][xs::MOVE];
    {
        let cur = &mut dp[l * row..(l + 1) * row];
        let e = xmx[xl + gx::E];
        cur[m * 3 + MS] = e;
        cur[m * 3 + DS] = e;
        cur[m * 3 + IS] = ni;
        for k in (1..m).rev() {
            let t = &gm.tsc[k];
            cur[k * 3 + MS] = flogsum(e + esc, cur[(k + 1) * 3 + DS] + t[ts::MD]);
            cur[k * 3 + DS] = flogsum(e + esc, cur[(k + 1) * 3 + DS] + t[ts::DD]);
            cur[k * 3 + IS] = ni;
        }
    }

    for i in (1..l).rev() {
        let r = rsc_row(gm, dsq[i]); // residue i+1
        let (cur, next) = dp[i * row..(i + 2) * row].split_at_mut(row);
        let (xi, xn) = (i * 5, (i + 1) * 5);
        let mut b = next[3 + MS] + tsc(gm, 0, ts::BM) + r[2];
        for k in 2..=m {
            b = flogsum(b, next[k * 3 + MS] + tsc(gm, k - 1, ts::BM) + r[k * 2]);
        }
        xmx[xi + gx::B] = b;
        xmx[xi + gx::J] = flogsum(
            xmx[xn + gx::J] + xsc[xs::J][xs::LOOP],
            b + xsc[xs::J][xs::MOVE],
        );
        xmx[xi + gx::C] = xmx[xn + gx::C] + xsc[xs::C][xs::LOOP];
        xmx[xi + gx::E] = flogsum(
            xmx[xi + gx::J] + xsc[xs::E][xs::LOOP],
            xmx[xi + gx::C] + xsc[xs::E][xs::MOVE],
        );
        xmx[xi + gx::N] = flogsum(
            xmx[xn + gx::N] + xsc[xs::N][xs::LOOP],
            b + xsc[xs::N][xs::MOVE],
        );
        let e = xmx[xi + gx::E];
        cur[m * 3 + MS] = e;
        cur[m * 3 + DS] = e;
        cur[m * 3 + IS] = ni;
        for k in (1..m).rev() {
            let t = &gm.tsc[k];
            let (mn, isck) = (r[(k + 1) * 2], r[k * 2 + 1]);
            cur[k * 3 + MS] = flogsum(
                flogsum(
                    next[(k + 1) * 3 + MS] + t[ts::MM] + mn,
                    next[k * 3 + IS] + t[ts::MI] + isck,
                ),
                flogsum(e + esc, cur[(k + 1) * 3 + DS] + t[ts::MD]),
            );
            cur[k * 3 + IS] = flogsum(
                next[(k + 1) * 3 + MS] + t[ts::IM] + mn,
                next[k * 3 + IS] + t[ts::II] + isck,
            );
            cur[k * 3 + DS] = flogsum(
                next[(k + 1) * 3 + MS] + t[ts::DM] + mn,
                flogsum(cur[(k + 1) * 3 + DS] + t[ts::DD], e + esc),
            );
        }
    }

    // row 0: only N and B
    let r = rsc_row(gm, dsq[0]);
    let mut b = dp[row + 3 + MS] + tsc(gm, 0, ts::BM) + r[2];
    for k in 2..=m {
        b = flogsum(b, dp[row + k * 3 + MS] + tsc(gm, k - 1, ts::BM) + r[k * 2]);
    }
    xmx[gx::B] = b;
    xmx[gx::J] = ni;
    xmx[gx::C] = ni;
    xmx[gx::E] = ni;
    xmx[gx::N] = flogsum(
        xmx[5 + gx::N] + xsc[xs::N][xs::LOOP],
        b + xsc[xs::N][xs::MOVE],
    );
    for k in (1..=m).rev() {
        dp[k * 3 + MS] = ni;
        dp[k * 3 + IS] = ni;
        dp[k * 3 + DS] = ni;
    }
    xmx[gx::N]
}

/// `p7_GDomainDecoding`: from Forward and Backward matrices of the same target, the
/// cumulative expected domain starts `btot`, ends `etot` and the posterior `mocc` that each
/// residue is in a domain, each 0..=L (entry 0 is 0).
pub fn g_domain_decoding(
    gm: &Profile,
    fwd: &GMatrix,
    bck: &GMatrix,
    btot: &mut Vec<f32>,
    etot: &mut Vec<f32>,
    mocc: &mut Vec<f32>,
) {
    let l = fwd.l;
    for v in [&mut *btot, &mut *etot, &mut *mocc] {
        v.clear();
        v.resize(l + 1, 0.0);
    }
    let (f, b) = (&fwd.xmx, &bck.xmx);
    let xsc = &gm.xsc;
    let overall = ftz(f[5 * l + gx::C] + xsc[xs::C][xs::MOVE]);
    // float sum and difference, then the double exp() of it, added to a float in double
    let dexp = |a: f32, c: f32| -> f64 {
        let v = ftz(ftz(a + c) - overall);
        crate::float::ftz64((v as f64).exp())
    };
    for i in 1..=l {
        let (p, q) = ((i - 1) * 5, i * 5);
        btot[i] = to_f32(btot[i - 1] as f64 + dexp(f[p + gx::B], b[p + gx::B]));
        etot[i] = to_f32(etot[i - 1] as f64 + dexp(f[q + gx::E], b[q + gx::E]));
        let ef = |s: usize, t: f32| expf(ftz(ftz(ftz(f[p + s] + b[q + s]) + t) - overall));
        let mut njcp = ef(gx::N, xsc[xs::N][xs::LOOP]);
        njcp = ftz(njcp + ef(gx::J, xsc[xs::J][xs::LOOP]));
        njcp = ftz(njcp + ef(gx::C, xsc[xs::C][xs::LOOP]));
        mocc[i] = to_f32(1.0 - njcp as f64);
    }
}

/// `esl_vec_FLogNorm`: a vector of log probabilities made a probability vector.
fn flognorm(v: &mut [f32]) {
    // esl_vec_FLogSum
    let mut max = v[0];
    for &x in &v[1..] {
        if x > max {
            max = x;
        }
    }
    let denom = if max == f32::INFINITY {
        f32::INFINITY
    } else {
        let mut sum = 0.0f32;
        for &x in v.iter() {
            if (x as f64) > max as f64 - 50.0 {
                sum = ftz(sum + expf(ftz(x - max)));
            }
        }
        ftz(logf(sum) + max)
    };
    // esl_vec_FIncrement(v, -1.*denom), esl_vec_FExp, esl_vec_FNorm
    let inc = to_f32(-(denom as f64));
    for x in v.iter_mut() {
        *x = expf(ftz(*x + inc));
    }
    crate::dp::stotrace::fnorm(v);
}

/// `p7_GStochasticTrace`: a path sampled from the Forward matrix `mx` of `dsq`, into `tr`
/// (reused first).
pub fn g_stochastic_trace(rng: &mut Rng, dsq: &[u8], gm: &Profile, mx: &GMatrix, tr: &mut Trace) {
    let (m, l) = (gm.m, dsq.len());
    let ni = f32::NEG_INFINITY;
    let xsc = &gm.xsc;
    let mut sc = vec![0.0f32; 2 * m + 1];
    tr.reuse();
    let mut k: usize = 0;
    let mut i: usize = l;
    tr.append(St::T, 0, i as i32, 0.0);
    tr.append(St::C, 0, i as i32, 0.0);
    let mut sprv = St::C;
    let pick2 = |rng: &mut Rng, a: f32, b: f32, s0: St, s1: St| -> St {
        let mut v = [a, b];
        flognorm(&mut v);
        if rng.fchoose(&v) == 0 { s0 } else { s1 }
    };
    while sprv != St::S {
        let cur = *tr.st.last().unwrap();
        let scur = match cur {
            St::C => {
                assert!(mx.x(i, gx::C) != ni, "impossible C reached at i={i}");
                pick2(
                    rng,
                    mx.x(i - 1, gx::C) + xsc[xs::C][xs::LOOP],
                    mx.x(i, gx::E) + xsc[xs::E][xs::MOVE],
                    St::C,
                    St::E,
                )
            }
            St::E => {
                assert!(mx.x(i, gx::E) != ni, "impossible E reached at i={i}");
                if gm.mode.is_local() {
                    sc[0] = ni;
                    sc[m + 1] = ni;
                    for (kk, v) in sc.iter_mut().enumerate().take(m + 1).skip(1) {
                        *v = mx.cell(i, kk, MS);
                    }
                    for kk in 2..=m {
                        sc[kk + m] = mx.cell(i, kk, DS);
                    }
                    flognorm(&mut sc[..2 * m + 1]);
                    k = rng.fchoose(&sc[..2 * m + 1]);
                    if k <= m {
                        St::M
                    } else {
                        k -= m;
                        St::D
                    }
                } else {
                    k = m;
                    pick2(rng, mx.cell(i, m, MS), mx.cell(i, m, DS), St::M, St::D)
                }
            }
            St::M => {
                assert!(
                    mx.cell(i, k, MS) != ni,
                    "impossible M reached at k={k},i={i}"
                );
                let t = &gm.tsc[k - 1];
                sc[0] = mx.x(i - 1, gx::B) + t[ts::BM];
                sc[1] = mx.cell(i - 1, k - 1, MS) + t[ts::MM];
                sc[2] = mx.cell(i - 1, k - 1, IS) + t[ts::IM];
                sc[3] = mx.cell(i - 1, k - 1, DS) + t[ts::DM];
                flognorm(&mut sc[..4]);
                let s = match rng.fchoose(&sc[..4]) {
                    0 => St::B,
                    1 => St::M,
                    2 => St::I,
                    _ => St::D,
                };
                k -= 1;
                i -= 1;
                s
            }
            St::D => {
                assert!(
                    mx.cell(i, k, DS) != ni,
                    "impossible D reached at k={k},i={i}"
                );
                let t = &gm.tsc[k - 1];
                let s = pick2(
                    rng,
                    mx.cell(i, k - 1, MS) + t[ts::MD],
                    mx.cell(i, k - 1, DS) + t[ts::DD],
                    St::M,
                    St::D,
                );
                k -= 1;
                s
            }
            St::I => {
                assert!(
                    mx.cell(i, k, IS) != ni,
                    "impossible I reached at k={k},i={i}"
                );
                let t = &gm.tsc[k];
                let s = pick2(
                    rng,
                    mx.cell(i - 1, k, MS) + t[ts::MI],
                    mx.cell(i - 1, k, IS) + t[ts::II],
                    St::M,
                    St::I,
                );
                i -= 1;
                s
            }
            St::N => {
                assert!(mx.x(i, gx::N) != ni, "impossible N reached at i={i}");
                if i == 0 { St::S } else { St::N }
            }
            St::B => {
                assert!(mx.x(i, gx::B) != ni, "impossible B reached at i={i}");
                pick2(
                    rng,
                    mx.x(i, gx::N) + xsc[xs::N][xs::MOVE],
                    mx.x(i, gx::J) + xsc[xs::J][xs::MOVE],
                    St::N,
                    St::J,
                )
            }
            St::J => {
                assert!(mx.x(i, gx::J) != ni, "impossible J reached at i={i}");
                pick2(
                    rng,
                    mx.x(i - 1, gx::J) + xsc[xs::J][xs::LOOP],
                    mx.x(i, gx::E) + xsc[xs::E][xs::LOOP],
                    St::J,
                    St::E,
                )
            }
            s => panic!("bogus state {s:?} in traceback"),
        };
        tr.append(scur, k as i32, i as i32, 0.0);
        if matches!(scur, St::N | St::J | St::C) && scur == sprv {
            i -= 1;
        }
        sprv = scur;
    }
    tr.reverse();
    tr.m = m;
    tr.l = l;
}
