//! The 4-lane Forward and Backward, which skip the flush where bounds prove it changes nothing,
//! against the kernels as they were ([`crate::dp::fwdback_ref`]), bit for bit: every DP cell,
//! special cell and score, on models, emission tables and special transitions made to cross the
//! subnormal boundary.

use crate::dp::f4::F4;
use crate::dp::fwdback::{
    BckJob, D_, DpRange, FMatrix, FwdJob, I_, M_, Xf, backward_batch, backward_with, bck_dd_rest,
    dd_plan_for, forward_batch, forward_with, fwd_dd_rest, half_gap_for, ways, xc,
};
use crate::dp::fwdback_ref::{self as old, backward_ref, forward_ref};
use crate::dp::testrand::{Rand, fixture_models, random_seq, resized};
use crate::oprofile::{OProfile, nqf, ots};
use crate::profile::xs;
use crate::{Bg, Hmm, Mode, Profile};

/// Every DP value, special cell and score bit of two matrices (Backward's row 0 DP is never
/// written, so `skip0` leaves it out).
fn same(a: &FMatrix, b: &FMatrix, skip0: bool, what: &str) {
    assert_eq!(
        (a.l, a.q, a.full, a.rows),
        (b.l, b.q, b.full, b.rows),
        "{what}: shape"
    );
    assert_eq!(
        a.totscale.to_bits(),
        b.totscale.to_bits(),
        "{what}: totscale"
    );
    assert_eq!(a.has_own_scales, b.has_own_scales, "{what}: own scales");
    for i in 0..=a.l {
        let (x, y) = (a.xmx[i].map(f32::to_bits), b.xmx[i].map(f32::to_bits));
        assert_eq!(x, y, "{what}: specials of row {i}");
    }
    let n3 = 3 * a.q;
    for r in usize::from(skip0)..a.rows {
        for v in r * n3..(r + 1) * n3 {
            let (x, y) = (a.dp[v].to_array(), b.dp[v].to_array());
            assert_eq!(
                x.map(f32::to_bits),
                y.map(f32::to_bits),
                "{what}: dp row {r}, vector {v}"
            );
        }
    }
}

fn bits(r: Result<f32, DpRange>) -> Result<u32, DpRange> {
    r.map(f32::to_bits)
}

/// Forward and Backward, new and old, with full matrices and as parsers.
fn compare(om: &OProfile, rf: &[F4], xf: &Xf, xfb: &Xf, dsq: &[u8], what: &str) {
    for full in [true, false] {
        let (mut f1, mut f0) = (FMatrix::new(), FMatrix::new());
        let s1 = bits(forward_with(om, rf, xf, dsq, &mut f1, full));
        let s0 = bits(forward_ref(om, rf, xf, dsq, &mut f0, full));
        let w = format!("{what}, full {full}");
        assert_eq!(s1, s0, "{w}: Forward score");
        same(&f1, &f0, false, &format!("{w}: Forward"));
        if dsq.is_empty() {
            continue;
        }
        let (mut b1, mut b0) = (FMatrix::new(), FMatrix::new());
        let s1 = bits(backward_with(om, rf, xfb, dsq, &f1, &mut b1, full));
        let s0 = bits(backward_ref(om, rf, xfb, dsq, &f0, &mut b0, full));
        assert_eq!(s1, s0, "{w}: Backward score");
        same(&b1, &b0, true, &format!("{w}: Backward"));
    }
}

/// Checks what the 4-lane kernels assume when they skip the flush, on full matrices. The bounds
/// kept for each row hold for its cells: Forward, each M cell of a real node >= `m_lo` (or NaN)
/// and each M, D and I cell 0, NaN, +inf or >= its `nz` bound; Backward, each M and D cell >=
/// `m` (or NaN, padding included) and each I cell 0, NaN, +inf or >= `i`. And where a row's
/// main loop ran plain, none of its products is a positive subnormal (each worked out here
/// from the row before, as HMMER computes it). Returns the rows with a lower bound on every M
/// cell above 0, and the plain rows checked.
fn check_bounds(
    om: &OProfile,
    rf: &[F4],
    xf: &Xf,
    xfb: &Xf,
    dsq: &[u8],
    what: &str,
) -> (usize, usize) {
    let (m, nq) = (om.m, nqf(om.m));
    let nz = |v: f32, b: f32| v.is_nan() || v == 0.0 || v == f32::INFINITY || v >= b;
    let lo = |v: f32, b: f32| v.is_nan() || v >= b;
    let sub = |v: f32| v > 0.0 && v < f32::MIN_POSITIVE;
    let ftz = |v: f32| if sub(v) { 0.0 } else { v };
    // node k's cell `s` of row i (0 outside the model's segments), transition j, odds of c
    let cell = |mx: &FMatrix, i: usize, s: usize, k: usize| {
        if k == 0 || k > 4 * nq {
            return 0.0;
        }
        let (q, z) = ((k - 1) % nq, (k - 1) / nq);
        mx.dp[i * 3 * nq + 3 * q + s].to_array()[z]
    };
    let t = |j: usize, k: usize| {
        if k > 4 * nq {
            return 0.0;
        }
        let (v, z) = tpos(nq, j, k);
        om.tf4[v].to_array()[z]
    };
    let odds = |c: u8, k: usize| {
        if k > 4 * nq {
            return 0.0;
        }
        let (q, z) = ((k - 1) % nq, (k - 1) / nq);
        rf[c as usize * nq + q].to_array()[z]
    };
    let (mut live, mut plain) = (0, 0);
    let mut f = FMatrix::new();
    ways::record_rows(true);
    let ok = forward_with(om, rf, xf, dsq, &mut f, true).is_ok();
    for (i, [m_nz, m_lo, d_nz, i_nz], fast) in ways::record_rows(false) {
        if !ok {
            break;
        }
        let w = |k: usize| {
            format!("{what}: Forward row {i}, node {k}, bounds {m_nz:e} {m_lo:e} {d_nz:e} {i_nz:e}")
        };
        for k in 1..=4 * nq {
            let (mv, dv, iv) = (cell(&f, i, M_, k), cell(&f, i, D_, k), cell(&f, i, I_, k));
            assert!(
                nz(mv, m_nz) && nz(dv, d_nz) && nz(iv, i_nz),
                "{}: M {mv:e} D {dv:e} I {iv:e}",
                w(k)
            );
            assert!(k > m || lo(mv, m_lo), "{}: M {mv:e}", w(k));
            if fast {
                let into = [
                    f.xmx[i - 1][xc::B] * t(ots::BM, k),
                    cell(&f, i - 1, M_, k - 1) * t(ots::MM, k),
                    cell(&f, i - 1, I_, k - 1) * t(ots::IM, k),
                    cell(&f, i - 1, D_, k - 1) * t(ots::DM, k),
                ];
                let sv = into.iter().fold(0.0, |a, &p| a + ftz(p));
                let mk = sv * odds(dsq[i - 1], k);
                let rest = [
                    mk,
                    ftz(mk) * t(ots::MD, k),
                    cell(&f, i - 1, M_, k) * t(ots::MI, k),
                    cell(&f, i - 1, I_, k) * t(ots::II, k),
                ];
                for (n, p) in into.iter().chain(&rest).enumerate() {
                    assert!(!sub(*p), "{}: plain, but product {n} is {p:e}", w(k));
                }
            }
        }
        live += usize::from(m_lo > 0.0);
        plain += usize::from(fast);
    }
    if dsq.is_empty() {
        return (live, plain);
    }
    let mut b = FMatrix::new();
    ways::record_rows(true);
    let ok = backward_with(om, rf, xfb, dsq, &f, &mut b, true).is_ok();
    for (i, [mb, ib, _, _], fast) in ways::record_rows(false) {
        if !ok {
            break;
        }
        let w = |k: usize| format!("{what}: Backward row {i}, node {k}, bounds {mb:e} {ib:e}");
        let mp = |k: usize| cell(&b, i + 1, M_, k) * odds(dsq[i], k);
        for k in 1..=4 * nq {
            let (mv, dv, iv) = (cell(&b, i, M_, k), cell(&b, i, D_, k), cell(&b, i, I_, k));
            assert!(
                lo(mv, mb) && lo(dv, mb) && nz(iv, ib),
                "{}: M {mv:e} D {dv:e} I {iv:e}",
                w(k)
            );
            if fast {
                let (m1, m2, ip) = (ftz(mp(k)), ftz(mp(k + 1)), cell(&b, i + 1, I_, k));
                let products = [
                    mp(k),
                    ip * t(ots::II, k),
                    m2 * t(ots::IM, k + 1),
                    m2 * t(ots::DM, k + 1),
                    ip * t(ots::MI, k),
                    m2 * t(ots::MM, k + 1),
                    m1 * t(ots::BM, k),
                ];
                for (n, p) in products.iter().enumerate() {
                    assert!(!sub(*p), "{}: plain, but product {n} is {p:e}", w(k));
                }
            }
        }
        live += usize::from(mb > 0.0);
        plain += usize::from(fast);
    }
    (live, plain)
}

/// Lane `z` of segment `q` of every transition vector of kind `j` (0..7 in `ots` order, 7 DD),
/// as (vector index, lane) pairs, for node `k` (1-based).
fn tpos(nq: usize, j: usize, k: usize) -> (usize, usize) {
    let (q, z) = ((k - 1) % nq, (k - 1) / nq);
    (if j == 7 { 7 * nq + q } else { 7 * q + j }, z)
}

fn set_t(om: &mut OProfile, j: usize, k: usize, f: impl Fn(f32) -> f32) {
    let (v, z) = tpos(nqf(om.m), j, k);
    let mut a = om.tf4[v].to_array();
    a[z] = f(a[z]);
    om.tf4[v] = F4::from_array(a);
}

/// Changes `om`'s transitions (before any Forward has run on it) in one of 9 ways: none; one
/// kind scaled down by up to 1e-36; every tDD close to 1 (long D->D chains); zeros that break
/// the bounds' structure (a tBM, a tMD with tDD > 0, a tMI with tII > 0, a tIM); a -0, or a
/// node of them; every transition scaled down; tDD > 1 along up to 16 nodes; a tiny tDD; and
/// tMD and tIM zero at about half the nodes, with tDD and tII scaled down by up to 1e-36 (D
/// and I cells fed only by their own chains).
fn perturb(om: &mut OProfile, kind: usize, rng: &mut Rand) {
    let (m, nq) = (om.m, nqf(om.m));
    let node = |rng: &mut Rand| 1 + rng.below(m);
    match kind {
        1 => {
            let j = rng.below(8);
            let s = 10f32.powi(-(rng.below(37) as i32));
            for k in 1..=4 * nq {
                set_t(om, j, k, |v| v * s);
            }
        }
        2 => {
            for k in 1..=4 * nq {
                set_t(
                    om,
                    7,
                    k,
                    |v| if v > 0.0 { 1.0 - (1.0 - v) * 1e-3 } else { v },
                );
            }
        }
        3 => {
            for j in [0, 4, 5, 2] {
                let k = node(rng);
                set_t(om, j, k, |_| 0.0);
            }
        }
        4 => {
            let (j, k) = (rng.below(8), 1 + rng.below(4 * nq));
            if rng.below(2) == 0 {
                set_t(om, j, k, |_| -0.0);
            } else {
                for j in 0..8 {
                    set_t(om, j, k, |_| -0.0);
                }
            }
        }
        5 => {
            let s = 10f32.powi(-(rng.below(14) as i32));
            for v in om.tf4.iter_mut() {
                *v = F4::from_array(v.to_array().map(|x| x * s));
            }
        }
        6 => {
            let k = node(rng);
            for k in k..(k + 1 + rng.below(16)).min(m + 1) {
                set_t(om, 7, k, |v| if v > 0.0 { 1.25 } else { v });
            }
        }
        7 => {
            let k = node(rng);
            set_t(om, 7, k, |v| if v > 0.0 { 1e-30 } else { v });
        }
        8 => {
            let s = 10f32.powi(-(rng.below(37) as i32));
            for k in 1..=m {
                if rng.below(2) == 0 {
                    set_t(om, 4, k, |_| 0.0);
                    set_t(om, 2, k, |_| 0.0);
                }
                set_t(om, 7, k, |v| v * s);
                set_t(om, 6, k, |v| v * s);
            }
        }
        _ => {}
    }
}

/// An emission table for a target: the model's, or its own (as nhmmer's reparameterised
/// envelopes): scaled down by up to 1e-37, with zeros, or with an odds in the padding.
fn emissions(om: &OProfile, rng: &mut Rand) -> Option<Vec<F4>> {
    let nq = nqf(om.m);
    match rng.below(6) {
        0 => {
            let s = 10f32.powi(-(5 + rng.below(33) as i32));
            Some(
                om.rf4
                    .iter()
                    .map(|v| F4::from_array(v.to_array().map(|x| x * s)))
                    .collect(),
            )
        }
        1 => Some(
            om.rf4
                .iter()
                .map(|v| {
                    F4::from_array(
                        v.to_array()
                            .map(|x| if rng.below(8) == 0 { 0.0 } else { x }),
                    )
                })
                .collect(),
        ),
        2 if 4 * nq > om.m => {
            let mut rf = om.rf4.clone();
            let (q, z) = ((4 * nq - 1) % nq, (4 * nq - 1) / nq);
            for x in 0..rf.len() / nq {
                let mut a = rf[x * nq + q].to_array();
                a[z] = 0.5;
                rf[x * nq + q] = F4::from_array(a);
            }
            Some(rf)
        }
        _ => None,
    }
}

/// Special transitions for a target: the model's, or with tiny N, J and C, a huge E, or B's
/// entry scaled down by up to 1e-40 (bringing the M cells down to the boundary).
fn specials(xf: Xf, rng: &mut Rand) -> Xf {
    let mut x = xf;
    match rng.below(6) {
        0 => {
            for s in [xs::N, xs::J, xs::C] {
                x[s] = [1e-30, 1e-30];
            }
        }
        1 => x[xs::E] = [1e30, 1e30],
        2 | 3 => {
            let s = 10f32.powi(-(10 + rng.below(31) as i32));
            x[xs::N][0] *= s;
            x[xs::J][0] *= s;
        }
        _ => {}
    }
    x
}

fn consensus(hmm: &Hmm) -> Vec<u8> {
    (1..=hmm.m)
        .map(|k| {
            let p = hmm.mat(k);
            (0..p.len()).max_by(|&a, &b| p[a].total_cmp(&p[b])).unwrap() as u8
        })
        .collect()
}

/// The fixture models of up to 300 nodes, and a protein and a DNA model resized to node counts
/// around the 4-lane segments and either side of HMMER's D->D check (M >= 100).
fn models() -> Vec<Hmm> {
    let fixtures = fixture_models();
    let mut models: Vec<Hmm> = fixtures.iter().filter(|h| h.m <= 300).cloned().collect();
    let prot = fixtures
        .iter()
        .find(|h| !h.alphabet.is_nucleic() && h.m > 100)
        .unwrap();
    let dna = fixtures
        .iter()
        .find(|h| h.alphabet.is_nucleic() && h.m > 100)
        .unwrap();
    for m in [1, 2, 3, 4, 5, 7, 8, 9, 13, 99, 100, 101] {
        models.push(resized(prot, m));
    }
    for m in [1, 6, 100, 900] {
        models.push(resized(dna, m));
    }
    models
}

/// A target: empty, 1-4 residues, up to 300, 400-1200 (random), or the consensus repeated.
fn target(rng: &mut Rand, hmm: &Hmm, cons: &[u8]) -> Vec<u8> {
    let l = match rng.below(5) {
        0 => 0,
        1 => 1 + rng.below(4),
        2 => 400 + rng.below(800),
        _ => 1 + rng.below(300),
    };
    match l {
        0 => cons.repeat(1 + rng.below(3)),
        _ => random_seq(rng, hmm.alphabet, l),
    }
}

#[test]
fn kernels_match_reference() {
    let mut rng = Rand(0x0123_4567_89ab_cdef);
    let before = ways::counts();
    let (mut cases, mut live, mut plain) = (0, 0, 0);
    for (n, hmm) in models().iter().enumerate() {
        let bg = Bg::new(hmm.alphabet);
        let cons = consensus(hmm);
        for (mi, mode) in [Mode::Local, Mode::UniLocal, Mode::Glocal]
            .into_iter()
            .enumerate()
        {
            let gm = Profile::config(hmm, &bg, 100, mode);
            for kind in 0..9 {
                if (mi > 0 || hmm.m > 300) && rng.below(3) != 0 {
                    continue;
                }
                let mut om = OProfile::convert(&gm);
                perturb(&mut om, kind, &mut rng);
                for _ in 0..2 {
                    let dsq = target(&mut rng, hmm, &cons);
                    om.reconfig_length(dsq.len());
                    let own = emissions(&om, &mut rng);
                    let rf = own.as_deref().unwrap_or(&om.rf4);
                    let (xf, xfb) = (specials(om.xf, &mut rng), specials(om.xf, &mut rng));
                    let what = format!(
                        "model {n} (M={}), mode {mi}, change {kind}, L={}",
                        hmm.m,
                        dsq.len()
                    );
                    compare(&om, rf, &xf, &xfb, &dsq, &what);
                    let (l, p) = check_bounds(&om, rf, &xf, &xfb, &dsq, &what);
                    (live, plain) = (live + l, plain + p);
                    cases += 1;
                }
            }
        }
    }
    let w = ways::since(before);
    eprintln!(
        "{cases} cases, {live} rows with a lower bound on M, {plain} plain rows' products checked; rows plain/flushed {:?}",
        &w[..ways::PFWD]
    );
    // every way taken, plain and flushed, many times
    assert!(w[..ways::PFWD].iter().all(|&n| n > 100), "{w:?}");
    assert!(live > 10000 && plain > 10000, "{live} {plain}");
}

/// A target, its own emission table if any, and its special transitions for Forward and for
/// Backward.
type Target = (Vec<u8>, Option<Vec<F4>>, Xf, Xf);

/// [`forward_batch`] and [`backward_batch`] on `ts`, with full matrices and as parsers, against
/// the old kernels one target at a time.
fn compare_batch(om: &OProfile, ts: &[Target], what: &str) {
    let fresh = || -> Vec<FMatrix> { ts.iter().map(|_| FMatrix::new()).collect() };
    for full in [false, true] {
        let (mut f0, mut b0) = (fresh(), fresh());
        let (mut fs, mut bs) = (Vec::new(), Vec::new());
        for (k, (dsq, own, xf, xfb)) in ts.iter().enumerate() {
            let rf = own.as_deref().unwrap_or(&om.rf4);
            fs.push(bits(forward_ref(om, rf, xf, dsq, &mut f0[k], full)));
            bs.push(if dsq.is_empty() {
                Ok(0)
            } else {
                bits(backward_ref(om, rf, xfb, dsq, &f0[k], &mut b0[k], full))
            });
        }
        let mut f1 = fresh();
        let mut jobs: Vec<FwdJob> = ts
            .iter()
            .zip(f1.iter_mut())
            .map(|((dsq, own, xf, _), mx)| FwdJob {
                dsq,
                xf: *xf,
                rf: own.as_deref(),
                mx,
                sc: Ok(-1.0),
            })
            .collect();
        forward_batch(om, &mut jobs, full);
        let got: Vec<_> = jobs.iter().map(|j| bits(j.sc)).collect();
        drop(jobs);
        let w = |k: usize| format!("{what}, target {k} (L={}), full {full}", ts[k].0.len());
        for k in 0..ts.len() {
            assert_eq!(got[k], fs[k], "{}: Forward score", w(k));
            same(&f1[k], &f0[k], false, &format!("{}: Forward", w(k)));
        }
        let live: Vec<usize> = (0..ts.len()).filter(|&k| !ts[k].0.is_empty()).collect();
        let mut b1: Vec<FMatrix> = live.iter().map(|_| FMatrix::new()).collect();
        let mut jobs: Vec<BckJob> = live
            .iter()
            .zip(b1.iter_mut())
            .map(|(&k, bck)| BckJob {
                dsq: &ts[k].0,
                xf: ts[k].3,
                rf: ts[k].1.as_deref(),
                fwd: &f1[k],
                bck,
                sc: Ok(-1.0),
            })
            .collect();
        backward_batch(om, &mut jobs, full);
        let got: Vec<_> = jobs.iter().map(|j| bits(j.sc)).collect();
        drop(jobs);
        for (m, &k) in live.iter().enumerate() {
            assert_eq!(got[m], bs[k], "{}: Backward score", w(k));
            same(&b1[m], &b0[k], true, &format!("{}: Backward", w(k)));
        }
    }
}

/// The batched kernels (two problems in each 256-bit register where AVX2 is there; a step skips
/// the flush only where every problem in it can) against the kernels as they were, on the
/// models, emission tables and special transitions of [`kernels_match_reference`], in batches of
/// 2 to 9 targets.
#[test]
fn batches_match_reference() {
    let mut rng = Rand(0x2468_ace0_1357_9bdf);
    let before = ways::counts();
    let mut batches = 0;
    for (n, hmm) in models().iter().enumerate() {
        let bg = Bg::new(hmm.alphabet);
        let cons = consensus(hmm);
        for (mi, mode) in [Mode::Local, Mode::UniLocal, Mode::Glocal]
            .into_iter()
            .enumerate()
        {
            let gm = Profile::config(hmm, &bg, 100, mode);
            for kind in 0..9 {
                if (mi > 0 || hmm.m > 300) && rng.below(3) != 0 {
                    continue;
                }
                let mut om = OProfile::convert(&gm);
                perturb(&mut om, kind, &mut rng);
                let mut ts: Vec<Target> = Vec::new();
                for _ in 0..2 + rng.below(8) {
                    let dsq = target(&mut rng, hmm, &cons);
                    om.reconfig_length(dsq.len());
                    let own = emissions(&om, &mut rng);
                    let (xf, xfb) = (specials(om.xf, &mut rng), specials(om.xf, &mut rng));
                    ts.push((dsq, own, xf, xfb));
                }
                let what = format!(
                    "model {n} (M={}), mode {mi}, change {kind}, batch of {}",
                    hmm.m,
                    ts.len()
                );
                compare_batch(&om, &ts, &what);
                batches += 1;
            }
        }
    }
    let w = ways::since(before);
    eprintln!(
        "{batches} batches; paired steps plain/flushed {:?}",
        &w[ways::PFWD..]
    );
    #[cfg(x86simd)]
    if std::arch::is_x86_feature_detected!("avx2") && std::env::var_os("MMHM_NOPAIR").is_none() {
        assert!(w[ways::PFWD..].iter().all(|&n| n > 100), "{w:?}");
    }
}

/// Random D rows, carried values and tDDs for passes 2-4: the dropping of lanes below the
/// threshold and the plain steps between checks against the passes as they were. The D cells
/// that can receive are at least `d` (some exactly `d`, or a power of 2), the carried values
/// straddle the threshold (some exactly at it), and the tDDs are in [0, 1].
#[test]
fn dd_rest_matches_reference() {
    let mut rng = Rand(0xfeed_beef_0bad_cafe);
    let uniform = |rng: &mut Rand| (rng.next() >> 40) as f32 / (1u64 << 24) as f32;
    let (mut plain, mut dropped) = (0, 0);
    for trial in 0..20000 {
        let nq = 2 + rng.below(40);
        let d = 10f32.powi(-(rng.below(40) as i32)) * (0.5 + uniform(&mut rng));
        let tau = half_gap_for(d);
        let tdd: Vec<F4> = (0..nq)
            .map(|_| {
                F4::from_array(std::array::from_fn(|_| match rng.below(10) {
                    0 => 0.0,
                    1 => 1.0,
                    2 => 10f32.powi(-(rng.below(8) as i32)),
                    _ => uniform(&mut rng),
                }))
            })
            .collect();
        let row: Vec<[F4; 3]> = (0..nq)
            .map(|_| {
                let v = F4::from_array(std::array::from_fn(|_| match rng.below(6) {
                    0 => d,
                    1 => f32::from_bits(d.to_bits() & 0x7f80_0000).max(d) * 2.0,
                    _ => d * (1.0 + 1000.0 * uniform(&mut rng)),
                }));
                [F4::zero(), v, F4::zero()]
            })
            .collect();
        let dcv = F4::from_array(std::array::from_fn(|_| match rng.below(6) {
            0 => tau,
            1 => f32::from_bits(tau.to_bits().saturating_sub(1)),
            2 => 0.0,
            _ => d * 10f32.powi(-(rng.below(10) as i32)) * uniform(&mut rng),
        }));
        let check = trial % 2 == 0;
        let (t, fast) = dd_plan_for(&tdd, d);
        assert_eq!(t, tau);
        plain += usize::from(fast);
        let mut want = row.clone();
        old::fwd_dd_rest(&mut want, &tdd, dcv, check);
        let mut got = row.clone();
        if fast {
            fwd_dd_rest::<true>(&mut got, &tdd, dcv, check, tau);
        } else {
            fwd_dd_rest::<false>(&mut got, &tdd, dcv, check, tau);
        }
        let b = |r: &[[F4; 3]]| {
            r.iter()
                .map(|c| c[1].to_array().map(f32::to_bits))
                .collect::<Vec<_>>()
        };
        assert_eq!(
            b(&got),
            b(&want),
            "Forward trial {trial}: d {d:e}, tau {tau:e}"
        );
        let mut want = row.clone();
        old::bck_dd_rest(&mut want, &tdd, dcv);
        let mut got = row.clone();
        if fast {
            bck_dd_rest::<true>(&mut got, &tdd, dcv, tau);
        } else {
            bck_dd_rest::<false>(&mut got, &tdd, dcv, tau);
        }
        assert_eq!(
            b(&got),
            b(&want),
            "Backward trial {trial}: d {d:e}, tau {tau:e}"
        );
        dropped += usize::from(dcv.to_array().iter().any(|&v| v > 0.0 && v < tau));
    }
    assert!(
        plain > 2000 && plain < 18000 && dropped > 1000,
        "{plain} {dropped}"
    );
}

/// Adding less than [`half_gap_for`]`(x)` to any float >= `x` gives it back; adding the next
/// float up from it doesn't always.
#[test]
fn half_gap_is_below_half_an_ulp() {
    let mut rng = Rand(0x1357_9bdf_2468_ace0);
    let mut rounds_up = 0;
    for _ in 0..200000 {
        let x = f32::from_bits(0x0080_0000 + (rng.next() % 0x7e80_0000) as u32);
        let h = half_gap_for(x);
        assert!(h >= 0.0 && h < x);
        let y = f32::from_bits(
            x.to_bits() + (rng.next() % 3) as u32 * (rng.next() % 0x0100_0000) as u32 % 0x0080_0000,
        );
        let below = f32::from_bits(h.to_bits().saturating_sub(1));
        if h > 0.0 && y.is_finite() {
            assert_eq!((y + below).to_bits(), y.to_bits(), "{x:e} {y:e} {h:e}");
            assert_eq!((x + below).to_bits(), x.to_bits(), "{x:e} {h:e}");
            let up = f32::from_bits(h.to_bits() + 1);
            rounds_up += usize::from((x + up).to_bits() != x.to_bits());
        }
    }
    assert!(rounds_up > 1000, "{rounds_up}");
}
