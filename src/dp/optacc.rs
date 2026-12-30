//! Optimal accuracy alignment (`impl_sse/optacc.c`): the path maximising the summed posterior
//! probability of its residues, from a posterior matrix, and its traceback.
//!
//! HMMER aligns each domain this way: Forward and Backward (full matrices), posterior
//! decoding, [`optimal_accuracy`], then [`oa_trace`] for the [`Trace`].
//!
//! ```
//! use mmhm::dp::decoding::decoding;
//! use mmhm::dp::fwdback::{FMatrix, backward, forward};
//! use mmhm::dp::optacc::{oa_trace, optimal_accuracy};
//! use mmhm::trace::Trace;
//! use mmhm::{Bg, HmmReader, Mode, OProfile, Profile, seqfile};
//!
//! # let (hmm_path, fasta) = ("tests/data/models/globins4.hmm", "tests/data/seqs/globins45.fa");
//! let hmm = HmmReader::open(hmm_path)?.read()?.unwrap();
//! let seq = &seqfile::read_fasta(fasta, hmm.alphabet)?[0]; // MYG_ESCGI, 153 residues
//! let gm = Profile::config(&hmm, &Bg::new(hmm.alphabet), 100, Mode::Local);
//! let mut om = OProfile::convert(&gm);
//! om.reconfig_length(seq.dsq.len());
//! let (mut fwd, mut bck, mut ox) = (FMatrix::new(), FMatrix::new(), FMatrix::new());
//! forward(&om, &seq.dsq, &mut fwd, true).unwrap();
//! backward(&om, &seq.dsq, &fwd, &mut bck, true).unwrap();
//! decoding(&om, &fwd, &mut bck).unwrap(); // bck now holds the posteriors
//! let expected = optimal_accuracy(&om, &bck, &mut ox);
//! let mut tr = Trace::new(true);
//! oa_trace(&om, &bck, &ox, &mut tr);
//! tr.index();
//! assert_eq!(tr.ndom, 1);
//! // hmmsearch aligns MYG_ESCGI 1..147 to globins4 2..149
//! assert_eq!((tr.sqfrom[0], tr.sqto[0], tr.hmmfrom[0], tr.hmmto[0]), (1, 147, 2, 149));
//! assert!(expected > 140.0 && expected <= 153.0);
//! # Ok::<(), mmhm::Error>(())
//! ```

use crate::dp::f4::F4;
use crate::dp::fwdback::{DpRange, FMatrix, tvec, xc};
use crate::float::{ftz, to_f32};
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
/// correctly aligned residues of the best path. `pp` is a posterior matrix, as
/// [`decoding`](crate::dp::decoding::decoding) leaves it.
///
/// # Panics
///
/// If `pp` is not a full matrix for `om`'s model size.
#[allow(clippy::needless_range_loop)]
pub fn optimal_accuracy(om: &OProfile, pp: &FMatrix, ox: &mut FMatrix) -> f32 {
    let l = pp.l;
    let nq = nqf(om.m);
    assert!(pp.full && pp.q == nq);
    ox.resize(nq, l, true); // (keeps the scale column, which HMMER leaves as it was)
    let tfv = tvec(om);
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
        let prev = ox.xmx[i - 1];
        oa_specials(om, xev.hmax(), &prev, &pp.xmx[i], &mut ox.xmx[i]);
    }
    ox.xmx[l][xc::C]
}

/// [`decoding`](crate::dp::decoding::decoding) of `bck` (with `fwd`), then
/// [`optimal_accuracy`] of the posteriors into `fwd`, in one pass over the rows: each row's
/// posteriors are made as its alignment row needs them, while Forward's row is still in cache,
/// instead of in a pass of their own. Leaves both matrices, and returns the score, as the two
/// would; `Err` where decoding would fail (the alignment is then meaningless).
///
/// Both passes are limited by memory traffic on large envelopes (an rRNA model's matrices
/// run to hundreds of MB): together they read Forward's matrix and the posteriors once
/// fewer.
pub fn decoding_optacc(
    om: &OProfile,
    fwd: &mut FMatrix,
    bck: &mut FMatrix,
) -> Result<f32, DpRange> {
    let l = fwd.l;
    let nq = nqf(om.m);
    assert!(fwd.full && bck.full && bck.l == l && bck.q == nq && fwd.q == nq);
    let fm = |a: f32, b: f32| ftz(a * b);
    let xf = &om.xf;
    let n3 = 3 * nq;
    // decoding's row 0
    let mut sp: f32 = to_f32(1.0 / bck.xmx[0][xc::N] as f64);
    bck.dp[..n3].fill(F4::zero());
    for v in &mut bck.xmx[0][..5] {
        *v = 0.0;
    }
    // Forward's special cells of the row before, which the alignment overwrites
    let mut fprev = fwd.xmx[0];
    // the alignment's row 0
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
        // decoding of row i
        let totr = F4::splat(fm(sp, fwd.xmx[i][xc::SCALE]));
        {
            let b = &mut bck.xmx[i];
            let post =
                |s: usize, t: usize, b: &[f32; 6]| fm(fm(fm(fprev[s], b[s]), xf[t][oxs::LOOP]), sp);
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
            sp = fm(sp, ftz(fwd.xmx[i][xc::SCALE] / bck.xmx[i][xc::SCALE]));
        }
        fprev = fwd.xmx[i];
        // the alignment's row i, from its row i-1 and the posteriors of row i (made here)
        let (before, rest) = fwd.dp.split_at_mut(i * n3);
        let (prev, _) = before[(i - 1) * n3..].as_chunks::<3>();
        let (cur, _) = rest[..n3].as_chunks_mut::<3>();
        let (pp, _) = bck.dp[i * n3..(i + 1) * n3].as_chunks_mut::<3>();
        let mut dcv = inf;
        let mut xev = inf;
        let xbv = F4::splat(fwd.xmx[i - 1][xc::B]);
        let mut mpv = prev[nq - 1][M_].shift_in(inf);
        let mut dpv = prev[nq - 1][D_].shift_in(inf);
        let mut ipv = prev[nq - 1][I_].shift_in(inf);
        for q in 0..nq {
            let t = &tq[q];
            let pm = cur[q][M_].mul_ftz(pp[q][M_]).mul_ftz(totr);
            let pi = cur[q][I_].mul_ftz(pp[q][I_]).mul_ftz(totr);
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
        oa_specials(
            om,
            xev.hmax(),
            &fwd.xmx[i - 1].clone(),
            &bck.xmx[i],
            &mut fwd.xmx[i],
        );
    }
    if sp.is_infinite() {
        Err(DpRange::Overflow)
    } else {
        Ok(fwd.xmx[l][xc::C])
    }
}

/// The alignment's special cells of row i, from its E (`e`), its specials of row i-1 (`prev`)
/// and the posteriors of the special states of row i (`ppx`).
#[inline(always)]
fn oa_specials(om: &OProfile, e: f32, prev: &[f32; 6], ppx: &[f32; 6], x: &mut [f32; 6]) {
    let xf = &om.xf;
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
    x[xc::E] = e;
    x[xc::J] = j;
    x[xc::C] = c;
    x[xc::N] = n;
    x[xc::B] = b;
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
/// empty trace `tr` (built with posteriors), in forward order, with each residue's posterior.
///
/// # Panics
///
/// If `tr` is not empty or was not made with posteriors ([`Trace::new`]`(true)`).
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::decoding::decoding;
    use crate::dp::fwdback::{backward_xf, forward_xf};
    use crate::dp::testrand::{Rand, random_seq};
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

    /// The fused pass leaves both matrices and the score as decoding then optimal accuracy
    /// do, bit for bit: real and random targets, unihit and multihit, special transitions that
    /// overflow decoding, and Backward with its own scale factors.
    #[test]
    fn fused_decoding_and_alignment_match_separate() {
        let mut rng = Rand(0x0a0c_c0de_5eed_0001);
        let (mut n, mut overflow, mut own) = (0, 0, 0);
        for (mpath, spath) in [
            ("models/globins4.hmm", "seqs/globins45.fa"),
            ("models/fn3.hmm", "seqs/stress_protein.fa"),
            ("models/te_hat42.hmm", "seqs/te_subnormal.fa"),
            ("models/MADE1.hmm", "seqs/dna_target.fa"),
            ("models/mixed_dna.hmm", "seqs/dna_target.fa"),
            ("models/Pkinase.hmm", "seqs/7LESS_DROME.fa"),
            ("models/RRM_1.3e.hmm", "seqs/mixed_protein.fa"),
            ("models/AATase.hmm", "seqs/mixed_protein.fa"),
        ] {
            for hmm in HmmReader::open(data(mpath)).unwrap().read_all().unwrap() {
                let bg = Bg::new(hmm.alphabet);
                let gm = Profile::config(&hmm, &bg, 100, Mode::Local);
                let mut om = OProfile::convert(&gm);
                let mut seqs: Vec<Vec<u8>> = read_fasta(&data(spath), hmm.alphabet)
                    .unwrap()
                    .into_iter()
                    .map(|s| s.dsq[..s.dsq.len().min(700)].to_vec())
                    .take(8)
                    .collect();
                for l in [1, 2, 5, 40, 300] {
                    seqs.push(random_seq(&mut rng, hmm.alphabet, l));
                }
                for dsq in &seqs {
                    for unihit in [false, true] {
                        if unihit {
                            om.reconfig_unihit(dsq.len());
                        } else {
                            om.reconfig_multihit(dsq.len());
                        }
                        let mut xf = om.xf;
                        if rng.below(6) == 0 {
                            xf[crate::profile::xs::N] = [1e-25, 1.0];
                        }
                        let (mut f, mut b) = (FMatrix::new(), FMatrix::new());
                        if forward_xf(&om, &xf, dsq, &mut f, true).is_err()
                            || backward_xf(&om, &xf, dsq, &f, &mut b, true).is_err()
                        {
                            continue;
                        }
                        own += b.has_own_scales as usize;
                        let (mut f2, mut b2) = (f.clone(), b.clone());
                        let want =
                            decoding(&om, &f, &mut b).map(|_| optimal_accuracy(&om, &b, &mut f));
                        let got = decoding_optacc(&om, &mut f2, &mut b2);
                        let what = format!("{} L={} unihit {unihit}", hmm.name, dsq.len());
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
            }
        }
        assert!(n > 100 && own > 0, "{n} cases, {own} with own scales");
        eprintln!("{n} cases, {overflow} overflowed, {own} with Backward's own scales");
    }
}
