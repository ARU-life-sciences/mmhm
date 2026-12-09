//! The paired kernels against the 4-lane ones, bit for bit, on real and random targets.

use crate::dp::f4::F4;
use crate::dp::f8::F8;
use crate::dp::fwdback::{
    BckJob, DpRange, FMatrix, FwdJob, Xf, backward_batch, backward_with, forward_batch,
    forward_with, fwd_dd_rest, xc,
};
use crate::dp::fwdpair::{Inter, PAIRS, Split};
use crate::profile::xs;
use crate::seqfile::read_fasta;
use crate::{Alphabet, Bg, HmmReader, Mode, OProfile, Profile};
use std::path::Path;

/// xorshift64*, seeded.
pub(crate) struct Rand(pub u64);
impl Rand {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

fn data(p: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(p)
        .to_str()
        .unwrap()
        .to_string()
}

/// Every DP value, special cell and score bit of two matrices (all rows held; Backward's row 0
/// DP is never written, so `skip0` leaves it out).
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
                "{what}: dp row {r}"
            );
        }
    }
}

fn bits(r: Result<f32, DpRange>) -> Result<u32, DpRange> {
    r.map(f32::to_bits)
}

/// A target and the special transitions it runs with (`xf_fwd` for Forward, `xf_bck` for
/// Backward: different ones can make Backward outgrow Forward's scale factors), and its own
/// match odds if it has them (as nhmmer's reparameterised envelopes).
struct Case {
    dsq: Vec<u8>,
    xf_fwd: Xf,
    xf_bck: Xf,
    rf: Option<Vec<F4>>,
}

#[derive(Default, Debug)]
struct Seen {
    pairs: usize,
    rescaled: usize,
    own_scales: usize,
    errors: [usize; 3],
    short: usize,
    own_rf: usize,
}

/// Runs every case alone, then in batches of several sizes (in shuffled orders), and compares
/// scores and matrices. Scores must also not depend on whether the matrices are full (nhmmer
/// scores its bias corrections on parser matrices).
fn check_batches(om: &OProfile, cases: &[Case], rng: &mut Rand, seen: &mut Seen) {
    let mut by_mode = Vec::new();
    for full in [false, true] {
        let mut fs: Vec<FMatrix> = cases.iter().map(|_| FMatrix::new()).collect();
        let mut bs: Vec<FMatrix> = cases.iter().map(|_| FMatrix::new()).collect();
        let mut fsc = Vec::new();
        let mut bsc = Vec::new();
        for (k, c) in cases.iter().enumerate() {
            let rf = c.rf.as_deref().unwrap_or(&om.rf4);
            fsc.push(bits(forward_with(
                om, rf, &c.xf_fwd, &c.dsq, &mut fs[k], full,
            )));
            bsc.push(if c.dsq.is_empty() {
                Ok(0)
            } else {
                bits(backward_with(
                    om, rf, &c.xf_bck, &c.dsq, &fs[k], &mut bs[k], full,
                ))
            });
        }
        by_mode.push((fsc.clone(), bsc.clone()));
        if let [parser, full] = &by_mode[..] {
            assert_eq!(parser, full, "scores: parser matrices vs full");
        }
        for k in 0..cases.len() {
            if fs[k].xmx[..=fs[k].l].iter().any(|x| x[xc::SCALE] > 1.0) {
                seen.rescaled += 1;
            }
            if bs[k].has_own_scales {
                seen.own_scales += 1;
            }
            for r in [&fsc[k], &bsc[k]] {
                if let Err(e) = r {
                    seen.errors[*e as usize] += 1;
                }
            }
            if cases[k].dsq.len() <= 2 {
                seen.short += 1;
            }
        }
        let mut order: Vec<usize> = (0..cases.len()).collect();
        for size in [2, 3, 5, cases.len()] {
            for k in (1..order.len()).rev() {
                order.swap(k, rng.below(k + 1));
            }
            for chunk in order.chunks(size) {
                let mut f2: Vec<FMatrix> = chunk.iter().map(|_| FMatrix::new()).collect();
                let mut jobs: Vec<FwdJob> = chunk
                    .iter()
                    .zip(f2.iter_mut())
                    .map(|(&k, mx)| FwdJob {
                        dsq: &cases[k].dsq,
                        xf: cases[k].xf_fwd,
                        rf: cases[k].rf.as_deref(),
                        mx,
                        sc: Ok(-1.0),
                    })
                    .collect();
                forward_batch(om, &mut jobs, full);
                let got: Vec<_> = jobs.iter().map(|j| bits(j.sc)).collect();
                drop(jobs);
                for (n, &k) in chunk.iter().enumerate() {
                    let l = cases[k].dsq.len();
                    let what = format!("Forward case {k} (L={l}, full {full})");
                    assert_eq!(got[n], fsc[k], "{what}: score");
                    same(&f2[n], &fs[k], false, &what);
                }
                let live: Vec<usize> = (0..chunk.len())
                    .filter(|&n| !cases[chunk[n]].dsq.is_empty())
                    .collect();
                let mut b2: Vec<FMatrix> = live.iter().map(|_| FMatrix::new()).collect();
                let mut jobs: Vec<BckJob> = live
                    .iter()
                    .zip(b2.iter_mut())
                    .map(|(&n, bck)| BckJob {
                        dsq: &cases[chunk[n]].dsq,
                        xf: cases[chunk[n]].xf_bck,
                        rf: cases[chunk[n]].rf.as_deref(),
                        fwd: &f2[n],
                        bck,
                        sc: Ok(-1.0),
                    })
                    .collect();
                backward_batch(om, &mut jobs, full);
                let got: Vec<_> = jobs.iter().map(|j| bits(j.sc)).collect();
                drop(jobs);
                for (m, &n) in live.iter().enumerate() {
                    let k = chunk[n];
                    let l = cases[k].dsq.len();
                    let what = format!("Backward case {k} (L={l}, full {full})");
                    assert_eq!(got[m], bsc[k], "{what}: score");
                    same(&b2[m], &bs[k], true, &what);
                }
                seen.pairs += chunk.len() / 2;
            }
        }
    }
}

pub(crate) fn random_seq(rng: &mut Rand, abc: Alphabet, l: usize) -> Vec<u8> {
    (0..l)
        .map(|_| {
            if rng.below(10) == 0 {
                // a degenerate code (X, N, B, ...)
                loop {
                    let x = (abc.k() + 1 + rng.below(abc.kp() - abc.k() - 3)) as u8;
                    if abc.is_residue(x) {
                        break x;
                    }
                }
            } else {
                rng.below(abc.k()) as u8
            }
        })
        .collect()
}

#[test]
fn paired_kernels_match_single() {
    if !std::arch::is_x86_feature_detected!("avx2") {
        return;
    }
    let mut rng = Rand(0x9e37_79b9_7f4a_7c15);
    let mut seen = Seen::default();
    let models = [
        ("models/fn3.hmm", "seqs/stress_protein.fa"),
        ("models/RRM_1.3e.hmm", "seqs/mixed_protein.fa"),
        ("models/globins4.hmm", "seqs/globins45.fa"),
        ("models/Pkinase.hmm", "seqs/7LESS_DROME.fa"),
        ("models/mixed_protein.hmm", "seqs/stress_protein.fa"),
        ("models/te_hat42.hmm", "seqs/te_subnormal.fa"),
        ("models/AATase.hmm", "seqs/mixed_protein.fa"),
        ("models/MADE1.hmm", "seqs/dna_target.fa"),
    ];
    for (mpath, spath) in models {
        for hmm in HmmReader::open(data(mpath)).unwrap().read_all().unwrap() {
            let abc = hmm.alphabet;
            let bg = Bg::new(abc);
            let gm = Profile::config(&hmm, &bg, 100, Mode::Local);
            let mut om = OProfile::convert(&gm);
            let mut real: Vec<Vec<u8>> = read_fasta(&data(spath), abc)
                .unwrap()
                .into_iter()
                .map(|s| s.dsq)
                .collect();
            real.truncate(12);
            // a strong target repeated: rescaling, and large Backward values
            if let Some(s) = real.iter().max_by_key(|s| s.len()).cloned() {
                real.push(s[..s.len().min(400)].repeat(4));
            }
            for unihit in [false, true] {
                let mut seqs = real.clone();
                for l in [0, 1, 2, 3, 4, 5, 7, 8, 9, 31, 100, 257] {
                    seqs.push(random_seq(&mut rng, abc, l));
                }
                for _ in 0..6 {
                    let l = 1 + rng.below(600);
                    seqs.push(random_seq(&mut rng, abc, l));
                }
                let mut cases = Vec::new();
                for dsq in seqs {
                    let l = dsq.len();
                    if unihit {
                        om.reconfig_unihit(l);
                    } else {
                        om.reconfig_multihit(l);
                    }
                    let xf = om.xf;
                    // awkward special transitions now and then: overflow, underflow, and a
                    // Forward whose scale factors Backward outgrows
                    let (mut xf_fwd, mut xf_bck) = (xf, xf);
                    match rng.below(8) {
                        0 => {
                            xf_fwd[xs::E] = [1e30, 1e30];
                            xf_bck[xs::E] = [1e30, 1e30];
                        }
                        1 => {
                            for s in [xs::N, xs::J, xs::C] {
                                xf_fwd[s] = [1e-30, 1e-30];
                                xf_bck[s] = [1e-30, 1e-30];
                            }
                        }
                        2 => xf_fwd[xs::N] = [1e-25, xf[xs::N][1]],
                        _ => {}
                    }
                    // own match odds for one target in three: the model's, each scaled by 1/4
                    // to 4 (or zero now and then)
                    let rf = (rng.below(3) == 0).then(|| {
                        seen.own_rf += 1;
                        om.rf4
                            .iter()
                            .map(|v| {
                                F4::from_array(v.to_array().map(|x| match rng.below(16) {
                                    0 => 0.0,
                                    k => x * (k as f32 / 4.0),
                                }))
                            })
                            .collect()
                    });
                    cases.push(Case {
                        dsq,
                        xf_fwd,
                        xf_bck,
                        rf,
                    });
                }
                check_batches(&om, &cases, &mut rng, &mut seen);
            }
        }
    }
    eprintln!("{seen:?}");
    assert!(seen.pairs > 1000, "{seen:?}");
    assert!(
        seen.rescaled > 50 && seen.own_scales > 5 && seen.short > 50 && seen.own_rf > 100,
        "{seen:?}"
    );
    assert!(seen.errors.iter().all(|&n| n > 0), "{seen:?}");
}

/// Forward's D passes 2-4 for pairs against the 4-lane ones (with the sum of E taken after
/// them), on rows built so that one half's early exit comes before another's, and an extra
/// pass would still change the half that stopped (a chain still running into a lane whose D
/// values are zero). Every combination of three kinds of row, for one, two and three pairs.
#[target_feature(enable = "avx2")]
fn dd_rest_halves() {
    type Kind = ([[f32; 4]; 2], [f32; 4], f32);
    let row = |d: [[f32; 4]; 2]| -> Vec<[F4; 3]> {
        d.iter()
            .map(|v| [F4::zero(), F4::from_array(*v), F4::zero()])
            .collect()
    };
    let tdd = [F4::splat(0.5), F4::splat(0.5)];
    let tdd8: Vec<F8> = tdd.iter().map(F8::both).collect();
    // stops after pass 2 (lane 1 absorbs the chain), though pass 3 would reach lane 2's zeros
    let stops: Kind = (
        [[0.0, 1e30, 0.0, 0.0], [0.0, 1e30, 0.0, 0.0]],
        [1.0, 0.0, 0.0, 0.0],
        0.25,
    );
    // changes in every pass
    let runs: Kind = ([[1e-3; 4], [1e-3; 4]], [1.0; 4], 3.0);
    // changes nothing at all
    let still: Kind = ([[1e30; 4], [1e30; 4]], [1e-30, 0.0, 0.0, 0.0], 0.0);
    let kinds = [stops, runs, still];
    let dbits = |r: &[[F4; 3]]| -> Vec<[u32; 4]> {
        r.iter()
            .map(|c| c[1].to_array().map(f32::to_bits))
            .collect()
    };
    // one problem alone: D after the passes, and the sum of E
    let single = |k: &Kind, check: bool| -> (Vec<[F4; 3]>, [u32; 4]) {
        let mut r = row(k.0);
        fwd_dd_rest(&mut r, &tdd, F4::from_array(k.1), check);
        let mut x = F4::splat(k.2);
        for c in &r {
            x = c[1].plus(x);
        }
        (r, x.to_array().map(f32::to_bits))
    };
    let mut stopped = false;
    for check in [true, false] {
        let (full, _) = single(&stops, false);
        let (early, _) = single(&stops, true);
        stopped |= dbits(&full) != dbits(&early);
        for n in 0..729 {
            let k: [usize; 6] = std::array::from_fn(|z| n / 3usize.pow(z as u32) % 3);
            let want: Vec<_> = k.iter().map(|&i| single(&kinds[i], check)).collect();
            let mut rows: Vec<Vec<[F4; 3]>> = k.iter().map(|&i| row(kinds[i].0)).collect();
            let v = |x: usize, y: usize| {
                F8::join(F4::from_array(kinds[x].1), F4::from_array(kinds[y].1))
            };
            let xm = |x: usize, y: usize| F8::splat2(kinds[x].2, kinds[y].2);
            let got: Vec<F8> = match n % 3 {
                0 => {
                    let [a, b, ..] = &mut rows[..] else { panic!() };
                    let cur = [[&mut a[..], &mut b[..]]];
                    fwd_dd_pairs(cur, &tdd8, [v(k[0], k[1])], [xm(k[0], k[1])], check).to_vec()
                }
                1 => {
                    let [a, b, c, d, ..] = &mut rows[..] else {
                        panic!()
                    };
                    let cur = [[&mut a[..], &mut b[..]], [&mut c[..], &mut d[..]]];
                    let vs = [v(k[0], k[1]), v(k[2], k[3])];
                    let xs = [xm(k[0], k[1]), xm(k[2], k[3])];
                    fwd_dd_pairs(cur, &tdd8, vs, xs, check).to_vec()
                }
                _ => {
                    let [a, b, c, d, e, f] = &mut rows[..] else {
                        panic!()
                    };
                    let cur = [
                        [&mut a[..], &mut b[..]],
                        [&mut c[..], &mut d[..]],
                        [&mut e[..], &mut f[..]],
                    ];
                    let vs = [v(k[0], k[1]), v(k[2], k[3]), v(k[4], k[5])];
                    let xs = [xm(k[0], k[1]), xm(k[2], k[3]), xm(k[4], k[5])];
                    fwd_dd_pairs(cur, &tdd8, vs, xs, check).to_vec()
                }
            };
            for (z, x) in got.iter().enumerate() {
                for (h, half) in [x.lo(), x.hi()].iter().enumerate() {
                    let w = &want[2 * z + h];
                    let what = format!("kinds {k:?}, problem {}, check {check}", 2 * z + h);
                    assert_eq!(dbits(&rows[2 * z + h]), dbits(&w.0), "{what}: D");
                    assert_eq!(half.to_array().map(f32::to_bits), w.1, "{what}: E");
                }
            }
        }
    }
    assert!(stopped);
}

#[test]
fn dd_rest_early_exit_per_half() {
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 is present
        unsafe { dd_rest_halves() }
    }
}

/// Random values for [`dd_rest_random`]: zero, tiny, near the smallest normal, or ordinary
/// (not near the smallest normal for transitions).
fn dd_val(r: &mut Rand, tdd: bool) -> f32 {
    let u = (r.next() >> 40) as f32 / (1u64 << 24) as f32;
    match r.below(if tdd { 5 } else { 6 }) {
        0 => 0.0,
        1 => 1e-30,
        2 => 1e-12 * u,
        3 => u,
        4 => 1.0,
        _ => 2e-38 * u,
    }
}

/// The D->D passes for pairs against the 4-lane ones on random rows whose chains die out
/// (become +0) at random points, or never: zero and tiny tDD, zero and tiny D, 1 to 13
/// segments, one to three pairs, with and without the early exit. Forward's D values and sums
/// of E, and Backward's D and M values, bit for bit.
#[target_feature(enable = "avx2")]
fn dd_rest_random_avx2() {
    use crate::dp::fwdback::bck_dd_rest;
    use crate::oprofile::ots;
    const D: usize = 1;
    const M: usize = 0;
    let mut r = Rand(0x5eed_dead_c4a1_0001);
    let f4 = |r: &mut Rand, tdd: bool| F4::from_array(std::array::from_fn(|_| dd_val(r, tdd)));
    type Rows = Vec<Vec<[F4; 3]>>;
    let bits = |rows: &Rows| -> Vec<Vec<[[u32; 4]; 3]>> {
        rows.iter()
            .map(|r| {
                r.iter()
                    .map(|c| c.map(|v| v.to_array().map(f32::to_bits)))
                    .collect()
            })
            .collect()
    };
    for trial in 0..6000 {
        let nq = 1 + r.below(13);
        let np = 1 + trial % 3;
        let check = r.below(2) == 0;
        let tdd: Vec<F4> = (0..nq).map(|_| f4(&mut r, true)).collect();
        let tq: Vec<[F4; 7]> = (0..nq)
            .map(|_| std::array::from_fn(|_| f4(&mut r, true)))
            .collect();
        let tdd8: Vec<F8> = tdd.iter().map(F8::both).collect();
        let tq8: Vec<[F8; 7]> = tq.iter().map(|t| t.map(|v| F8::both(&v))).collect();
        let rows: Rows = (0..2 * np)
            .map(|_| {
                (0..nq)
                    .map(|_| std::array::from_fn(|_| f4(&mut r, false)))
                    .collect()
            })
            .collect();
        let v0: Vec<F4> = (0..2 * np).map(|_| f4(&mut r, false)).collect();
        let xm: Vec<F8> = (0..np)
            .map(|_| F8::join(f4(&mut r, false), f4(&mut r, false)))
            .collect();
        let vs: Vec<F8> = (0..np)
            .map(|p| F8::join(v0[2 * p], v0[2 * p + 1]))
            .collect();
        // one problem at a time
        let (mut fw, mut bw) = (rows.clone(), rows.clone());
        let mut fx = Vec::new();
        for (k, row) in fw.iter_mut().enumerate() {
            fwd_dd_rest(row, &tdd, v0[k], check);
            let x = if k % 2 == 0 {
                xm[k / 2].lo()
            } else {
                xm[k / 2].hi()
            };
            fx.push(
                row.iter()
                    .fold(x, |s, c| c[D].plus(s))
                    .to_array()
                    .map(f32::to_bits),
            );
        }
        for (k, row) in bw.iter_mut().enumerate() {
            bck_dd_rest(row, &tdd, v0[k]);
            let mut dcv = row[0][D].shift_out_zero();
            for q in (0..nq).rev() {
                row[q][M] = row[q][M].plus(dcv.mul_ftz_nn(tq[q][ots::MD]));
                dcv = row[q][D];
            }
        }
        // in pairs
        let (mut fp, mut bp) = (rows.clone(), rows.clone());
        let mut fs = fp.iter_mut();
        let mut bs = bp.iter_mut();
        let mut pairs = || {
            let (a, b) = (fs.next().unwrap(), fs.next().unwrap());
            let (c, d) = (bs.next().unwrap(), bs.next().unwrap());
            ([&mut a[..], &mut b[..]], [&mut c[..], &mut d[..]])
        };
        let xev: Vec<F8> = match np {
            1 => {
                let (f0, b0) = pairs();
                bck_dd_pairs([b0], &tq8, &tdd8, [vs[0]]);
                fwd_dd_pairs([f0], &tdd8, [vs[0]], [xm[0]], check).to_vec()
            }
            2 => {
                let ((f0, b0), (f1, b1)) = (pairs(), pairs());
                bck_dd_pairs([b0, b1], &tq8, &tdd8, [vs[0], vs[1]]);
                let x = [xm[0], xm[1]];
                fwd_dd_pairs([f0, f1], &tdd8, [vs[0], vs[1]], x, check).to_vec()
            }
            _ => {
                let ((f0, b0), (f1, b1), (f2, b2)) = (pairs(), pairs(), pairs());
                let v = [vs[0], vs[1], vs[2]];
                bck_dd_pairs([b0, b1, b2], &tq8, &tdd8, v);
                let x = [xm[0], xm[1], xm[2]];
                fwd_dd_pairs([f0, f1, f2], &tdd8, v, x, check).to_vec()
            }
        };
        let what = format!("trial {trial}: {np} pairs, {nq} segments, check {check}");
        assert_eq!(bits(&fp), bits(&fw), "{what}: Forward rows");
        assert_eq!(bits(&bp), bits(&bw), "{what}: Backward rows");
        let got: Vec<[u32; 4]> = xev
            .iter()
            .flat_map(|x| [x.lo(), x.hi()])
            .map(|x| x.to_array().map(f32::to_bits))
            .collect();
        assert_eq!(got, fx, "{what}: sums of E");
    }
}

#[test]
fn dd_rest_random() {
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 is present
        unsafe { dd_rest_random_avx2() }
    }
}

/// Each lane's bits, both halves.
fn bits8(x: F8) -> [[u32; 4]; 2] {
    [x.lo(), x.hi()].map(|h| h.to_array().map(f32::to_bits))
}

/// `cur` (pairs of rows) interleaved, as a [`Pool`](super::Pool) keeps them.
#[target_feature(enable = "avx2")]
fn interleave<const P: usize>(cur: &[[&mut [[F4; 3]]; 2]; P], nq: usize) -> Vec<[[F8; 3]; PAIRS]> {
    let mut ib = vec![[[F8::zero(); 3]; PAIRS]; nq];
    for (p, [a, b]) in cur.iter().enumerate() {
        for q in 0..nq {
            for s in 0..3 {
                ib[q][p][s] = F8::join(a[q][s], b[q][s]);
            }
        }
    }
    ib
}

/// Are the interleaved rows `ib` the rows `cur`, bit for bit?
fn same_rows<const P: usize>(cur: &[[&mut [[F4; 3]]; 2]; P], ib: &[[[F8; 3]; PAIRS]]) {
    for (p, [a, b]) in cur.iter().enumerate() {
        for (q, v) in ib.iter().enumerate() {
            for s in 0..3 {
                let want = [a[q][s], b[q][s]].map(|h| h.to_array().map(f32::to_bits));
                assert_eq!(
                    bits8(v[p][s]),
                    want,
                    "interleaved vs split: pair {p}, q {q}, s {s}"
                );
            }
        }
    }
}

/// The paired Forward D passes on `cur`, on both row layouts ([`Split`], whose result is
/// left in `cur`, and [`Inter`]), which must agree.
#[target_feature(enable = "avx2")]
fn fwd_dd_pairs<const P: usize>(
    mut cur: [[&mut [[F4; 3]]; 2]; P],
    tdd: &[F8],
    v: [F8; P],
    xm: [F8; P],
    check: bool,
) -> [F8; P] {
    let nq = tdd.len();
    let mut ib = interleave(&cur, nq);
    let old = ib.clone();
    let xi = super::fwd_dd_rest(&mut Inter::new(&old, &mut ib), tdd, v, xm, check);
    let z = vec![[F4::zero(); 3]; nq];
    let rows = cur.each_mut().map(|[a, b]| [&mut **a, &mut **b]);
    let xs = super::fwd_dd_rest(
        &mut Split::new([[&z[..], &z[..]]; P], rows),
        tdd,
        v,
        xm,
        check,
    );
    same_rows(&cur, &ib);
    for p in 0..P {
        assert_eq!(
            bits8(xi[p]),
            bits8(xs[p]),
            "sums of E: interleaved vs split"
        );
    }
    xs
}

/// The paired Backward D passes on `cur`, on both row layouts, which must agree.
#[target_feature(enable = "avx2")]
fn bck_dd_pairs<const P: usize>(
    mut cur: [[&mut [[F4; 3]]; 2]; P],
    tq: &[[F8; 7]],
    tdd: &[F8],
    v: [F8; P],
) {
    let nq = tdd.len();
    let mut ib = interleave(&cur, nq);
    let old = ib.clone();
    super::bck_dd_rest(&mut Inter::new(&old, &mut ib), tq, tdd, v);
    let z = vec![[F4::zero(); 3]; nq];
    let rows = cur.each_mut().map(|[a, b]| [&mut **a, &mut **b]);
    super::bck_dd_rest(&mut Split::new([[&z[..], &z[..]]; P], rows), tq, tdd, v);
    same_rows(&cur, &ib);
}
