//! The Viterbi filter (`impl_sse/vitfilter.c`): local Viterbi in saturating 16-bit words, with
//! the N, C and J loops approximated as free (the -3 nat allowance) and Farrar's "lazy F" D->D
//! evaluation.
//!
//! Lazy F is reproduced as HMMER decides it: D->D paths are closed over only when
//! `max_k D(i,k) + ddbound_w > xB(i)`, the maximum taken over the M->D values (including
//! `M(M) + -32768` for the transition out of the last node that the striped code computes).
//! When HMMER skips them, they are skipped here too, so the scores agree even where the bound
//! would not be exact.

use crate::dp::FilterScore;
use crate::oprofile::{OProfile, ots, oxs};
use crate::profile::xs;

/// The Viterbi filter's word scores in node order: each of the 8 transitions as a row over
/// nodes 0..=M (node 0 at -32768), and the match scores as a row per residue code. With a
/// [`VitDp`], [`VitRows::row`] computes the cells of [`vit_filter_scalar`] a row at a time
/// over plain slices, which the compiler turns into vector instructions on any architecture
/// (the Viterbi filters on CPUs without AVX2, and on Apple silicon).
#[derive(Clone, Debug)]
pub struct VitRows {
    m: usize,
    t: [Vec<i16>; 8],
    rw: Vec<i16>,
    /// When every D->D score is <= 0 (scaled log probabilities always are): S(k), the sum
    /// of the D->D scores from node 1 to node k; else empty.
    dd_sum: Vec<i32>,
}

/// The DP rows for [`VitRows`]: the previous row's M, I, D and the current row's.
#[derive(Clone, Debug, Default)]
pub struct VitDp {
    pub(crate) mm: Vec<i16>,
    pub(crate) ii: Vec<i16>,
    pub(crate) dd: Vec<i16>,
    pub(crate) nm: Vec<i16>,
    pub(crate) ni: Vec<i16>,
    pub(crate) nd: Vec<i16>,
}

const NEG: i16 = -32768;

impl VitDp {
    /// Every cell -infinity, for a model of `m` nodes.
    pub(crate) fn reset(&mut self, m: usize) {
        for v in [&mut self.mm, &mut self.ii, &mut self.nm, &mut self.ni] {
            v.clear();
            v.resize(m + 1, NEG);
        }
        for v in [&mut self.dd, &mut self.nd] {
            v.clear();
            v.resize(m + 2, NEG);
        }
    }

    /// The current row becomes the previous one.
    pub(crate) fn advance(&mut self) {
        std::mem::swap(&mut self.mm, &mut self.nm);
        std::mem::swap(&mut self.ii, &mut self.ni);
        std::mem::swap(&mut self.dd, &mut self.nd);
    }
}

impl VitRows {
    /// The rows of `om`'s word scores. They don't depend on the target length.
    pub fn new(om: &OProfile) -> VitRows {
        let (m, kp) = (om.m, om.abc.kp());
        let t: [Vec<i16>; 8] = std::array::from_fn(|s| {
            (0..=m)
                .map(|k| if k == 0 { NEG } else { om.tw(k, s) })
                .collect()
        });
        let mut rw = vec![0i16; kp * (m + 1)];
        for x in 0..kp {
            for k in 1..=m {
                rw[x * (m + 1) + k] = om.rw(k, x);
            }
        }
        let dd_sum = dd_sums(&t[ots::DD]);
        VitRows { m, t, rw, dd_sum }
    }

    /// Model length.
    pub fn m(&self) -> usize {
        self.m
    }

    /// One row for residue `x`: the M, I and D cells (D before D->D paths) from the previous
    /// row in `d`, as [`vit_filter_scalar`] computes them; returns the row's maximum M and
    /// maximum M->D value.
    #[inline(always)]
    pub(crate) fn row(&self, x: usize, xb: i16, d: &mut VitDp) -> (i16, i16) {
        let m = self.m;
        let t = &self.t;
        let mut xe = NEG;
        let mut dmax = NEG;
        d.nd[1] = NEG;
        // node k at index k - 1 of each slice
        let (tbm, tmm, tim, tdm) = (
            &t[ots::BM][1..=m],
            &t[ots::MM][1..=m],
            &t[ots::IM][1..=m],
            &t[ots::DM][1..=m],
        );
        let (tmd, tmi, tii) = (&t[ots::MD][1..=m], &t[ots::MI][1..=m], &t[ots::II][1..=m]);
        let rwx = &self.rw[x * (m + 1) + 1..(x + 1) * (m + 1)];
        let (mp, ip, dp) = (&d.mm[..m], &d.ii[..m], &d.dd[..m]);
        let (mk, ik) = (&d.mm[1..=m], &d.ii[1..=m]);
        let (om_, oi, od) = (&mut d.nm[1..=m], &mut d.ni[1..=m], &mut d.nd[2..=m + 1]);
        for j in 0..m {
            let mut sv = xb.saturating_add(tbm[j]);
            sv = sv.max(mp[j].saturating_add(tmm[j]));
            sv = sv.max(ip[j].saturating_add(tim[j]));
            sv = sv.max(dp[j].saturating_add(tdm[j]));
            sv = sv.saturating_add(rwx[j]);
            om_[j] = sv;
            xe = xe.max(sv);
            // M->D into node k+1 (for k = M the transition is -32768, but HMMER's Dmax sees it)
            let dcv = sv.saturating_add(tmd[j]);
            od[j] = dcv;
            dmax = dmax.max(dcv);
            oi[j] = mk[j]
                .saturating_add(tmi[j])
                .max(ik[j].saturating_add(tii[j]));
        }
        (xe, dmax)
    }

    /// Lazy F: the D->D paths through the current row's D cells, `D(k+1) = max(D(k+1),
    /// D(k) + DD(k))` for k = 1..M-1 in turn. Until a cell changes, every cell still holds
    /// its value, so the first change is found with a vector search.
    ///
    /// From there, when no D->D score is positive, the saturating adds never saturate (a step
    /// that raises D(k+1) gives a value above it, so above -32768, and at most D(k)), so the
    /// closed D(k) is the largest `D(j) + S(k) - S(j)` over j <= k: `S(k)` plus a running
    /// maximum of `D(j) - S(j)`, without branches. Otherwise the cells are followed one at a
    /// time.
    #[inline]
    pub(crate) fn close_dd(&self, d: &mut VitDp) {
        let tdd = &self.t[ots::DD];
        let (m, nd) = (self.m, &mut d.nd);
        if m < 2 {
            return;
        }
        let Some(j) = first_rise(&nd[1..m], &tdd[1..m], &nd[2..=m]) else {
            return;
        };
        let k0 = 1 + j;
        if !self.dd_sum.is_empty() {
            let mut run = i32::MIN;
            for (v, &s) in nd[k0..=m].iter_mut().zip(&self.dd_sum[k0..=m]) {
                run = run.max(*v as i32 - s);
                *v = (s + run) as i16;
            }
            return;
        }
        let mut k = k0;
        while k < m {
            let v = nd[k].saturating_add(tdd[k]);
            k += 1;
            nd[k] = nd[k].max(v);
        }
    }
}

/// S(k) for k = 0..=M (S(0) = S(1) = 0) from the D->D scores; empty if one is positive, or
/// if a sum is so large (a long model of near-impossible D->D steps) that `D(j) - S(j)` might
/// not fit an i32.
fn dd_sums(tdd: &[i16]) -> Vec<i32> {
    let m = tdd.len() - 1;
    if tdd[1..].iter().any(|&v| v > 0) {
        return Vec::new();
    }
    let mut s = vec![0i32; m + 1];
    for k in 1..m {
        let v = s[k] as i64 + tdd[k] as i64;
        if v < -(1 << 30) {
            return Vec::new();
        }
        s[k + 1] = v as i32;
    }
    s
}

/// The first j with `d[j] + t[j] > e[j]` (saturating), searched 16 at a time.
#[inline]
fn first_rise(d: &[i16], t: &[i16], e: &[i16]) -> Option<usize> {
    let rises = |j: usize| d[j].saturating_add(t[j]) > e[j];
    let n = d.len();
    let (d16, t16, e16) = (
        d.as_chunks::<16>().0,
        t[..n].as_chunks::<16>().0,
        e[..n].as_chunks::<16>().0,
    );
    for (c, ((dc, tc), ec)) in d16.iter().zip(t16).zip(e16).enumerate() {
        let mut any = false;
        for j in 0..16 {
            any |= dc[j].saturating_add(tc[j]) > ec[j];
        }
        if any {
            return (c * 16..c * 16 + 16).find(|&j| rises(j));
        }
    }
    (d16.len() * 16..n).find(|&j| rises(j))
}

/// [`vit_filter_scalar`] on word-score rows built from `om`, with the DP in `d`.
pub fn vit_filter_rows(om: &OProfile, r: &VitRows, d: &mut VitDp, dsq: &[u8]) -> FilterScore {
    assert_eq!(r.m, om.m);
    let xw = &om.xw;
    d.reset(r.m);
    let wrap = |v: i32| v as i16; // C stores int results in int16_t
    let mut xn: i16 = om.base_w;
    let mut xb: i16 = wrap(xn as i32 + xw[xs::N][oxs::MOVE] as i32);
    let mut xj: i16 = NEG;
    let mut xc: i16 = NEG;

    for &x in dsq {
        let (xe, dmax) = r.row(x as usize, xb, d);
        if xe == i16::MAX {
            return FilterScore::Overflow;
        }
        xn = wrap(xn as i32 + xw[xs::N][oxs::LOOP] as i32);
        xc = wrap(
            (xc as i32 + xw[xs::C][oxs::LOOP] as i32).max(xe as i32 + xw[xs::E][oxs::MOVE] as i32),
        );
        xj = wrap(
            (xj as i32 + xw[xs::J][oxs::LOOP] as i32).max(xe as i32 + xw[xs::E][oxs::LOOP] as i32),
        );
        xb = wrap(
            (xj as i32 + xw[xs::J][oxs::MOVE] as i32).max(xn as i32 + xw[xs::N][oxs::MOVE] as i32),
        );
        // lazy F: close over D->D paths only if they could beat B->M on the next row
        if dmax as i32 + om.ddbound_w as i32 > xb as i32 {
            r.close_dd(d);
        }
        d.advance();
    }
    if xc > NEG {
        let sc = xc as f32 + xw[xs::C][oxs::MOVE] as f32 - om.base_w as f32;
        let sc = sc / om.scale_w;
        FilterScore::Score((sc as f64 - 3.0) as f32)
    } else {
        FilterScore::Score(f32::NEG_INFINITY)
    }
}

/// `p7_ViterbiFilter`, node order. Local modes only, as in HMMER.
pub fn vit_filter_scalar(om: &OProfile, dsq: &[u8]) -> FilterScore {
    const NEG: i16 = -32768;
    let m = om.m;
    let xw = &om.xw;
    // per-node transitions: into node k (BM MM IM DM) and out of it (MD MI II DD)
    let tw: Vec<[i16; 8]> = (0..=m)
        .map(|k| {
            if k == 0 {
                [NEG; 8]
            } else {
                std::array::from_fn(|t| om.tw(k, t))
            }
        })
        .collect();
    let mut mm = vec![NEG; m + 1];
    let mut ii = vec![NEG; m + 1];
    let mut dd = vec![NEG; m + 2];
    let (mut nm, mut ni, mut nd) = (mm.clone(), ii.clone(), dd.clone());

    let wrap = |v: i32| v as i16; // C stores int results in int16_t
    let mut xn: i16 = om.base_w;
    let mut xb: i16 = wrap(xn as i32 + xw[xs::N][oxs::MOVE] as i32);
    let mut xj: i16 = NEG;
    let mut xc: i16 = NEG;

    for &x in dsq {
        let x = x as usize;
        let mut xe = NEG;
        let mut dmax = NEG;
        nd[1] = NEG;
        for k in 1..=m {
            let t = &tw[k];
            let mut sv = xb.saturating_add(t[ots::BM]);
            sv = sv.max(mm[k - 1].saturating_add(t[ots::MM]));
            sv = sv.max(ii[k - 1].saturating_add(t[ots::IM]));
            sv = sv.max(dd[k - 1].saturating_add(t[ots::DM]));
            sv = sv.saturating_add(om.rw(k, x));
            nm[k] = sv;
            xe = xe.max(sv);
            // M->D into node k+1 (for k = M the transition is -32768, but HMMER's Dmax sees it)
            let dcv = sv.saturating_add(t[ots::MD]);
            nd[k + 1] = dcv;
            dmax = dmax.max(dcv);
            ni[k] = mm[k]
                .saturating_add(t[ots::MI])
                .max(ii[k].saturating_add(t[ots::II]));
        }
        if xe == i16::MAX {
            return FilterScore::Overflow;
        }
        xn = wrap(xn as i32 + xw[xs::N][oxs::LOOP] as i32);
        xc = wrap(
            (xc as i32 + xw[xs::C][oxs::LOOP] as i32).max(xe as i32 + xw[xs::E][oxs::MOVE] as i32),
        );
        xj = wrap(
            (xj as i32 + xw[xs::J][oxs::LOOP] as i32).max(xe as i32 + xw[xs::E][oxs::LOOP] as i32),
        );
        xb = wrap(
            (xj as i32 + xw[xs::J][oxs::MOVE] as i32).max(xn as i32 + xw[xs::N][oxs::MOVE] as i32),
        );
        // lazy F: close over D->D paths only if they could beat B->M on the next row
        if dmax as i32 + om.ddbound_w as i32 > xb as i32 {
            for k in 1..m {
                let v = nd[k].saturating_add(tw[k][ots::DD]);
                nd[k + 1] = nd[k + 1].max(v);
            }
        }
        std::mem::swap(&mut mm, &mut nm);
        std::mem::swap(&mut ii, &mut ni);
        std::mem::swap(&mut dd, &mut nd);
    }
    if xc > NEG {
        let sc = xc as f32 + xw[xs::C][oxs::MOVE] as f32 - om.base_w as f32;
        let sc = sc / om.scale_w;
        FilterScore::Score((sc as f64 - 3.0) as f32)
    } else {
        FilterScore::Score(f32::NEG_INFINITY)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::testrand::{Rand, filter_targets, fixture_models};
    use crate::{Bg, Mode, Profile};

    /// The Viterbi filter on node-order rows (the vectorized one on CPUs without AVX2 and on
    /// Apple silicon) against [`vit_filter_scalar`]: every fixture model, random and
    /// consensus-built targets, one set of rows reused across targets; scores and overflows
    /// must both be reached.
    /// The D->D closure (a vector search for the first change, then the chain) against the
    /// plain serial loop, on random D rows and DD scores for every model length up to 80:
    /// changes at every node, chains of every length, values saturating at -32768.
    #[test]
    fn close_dd_matches_serial() {
        let mut rng = Rand(0x5eed_0f00_dd00_0001);
        let (mut cases, mut changed, mut longest, mut nsat) = (0, 0, 0, 0);
        for m in 1..=80 {
            for _ in 0..400 {
                let mut r = VitRows {
                    m,
                    t: std::array::from_fn(|_| vec![NEG; m + 1]),
                    rw: Vec::new(),
                    dd_sum: Vec::new(),
                };
                // mostly cheap D->D steps (long chains), some dear ones and -infinity; in
                // one case in 8, some positive scores (never in a model), for the
                // saturating chain
                let pos = rng.below(8) == 0;
                for v in &mut r.t[ots::DD][1..] {
                    *v = match rng.below(10) {
                        0 => NEG,
                        1..=3 => -(rng.below(3000) as i16),
                        4 if pos => rng.below(30000) as i16,
                        _ => -(rng.below(40) as i16),
                    };
                }
                r.dd_sum = dd_sums(&r.t[ots::DD]);
                nsat += r.dd_sum.is_empty() as usize;
                let mut d = VitDp::default();
                d.reset(m);
                let lo = [-32768, -32000, -3000][rng.below(3)];
                for v in &mut d.nd[2..=m + 1] {
                    *v = match rng.below(8) {
                        0 => NEG,
                        _ => lo + rng.below((-(lo as i32)) as usize) as i16,
                    };
                }
                let mut want = d.nd.clone();
                for k in 1..m {
                    let v = want[k].saturating_add(r.t[ots::DD][k]);
                    want[k + 1] = want[k + 1].max(v);
                }
                let before = d.nd.clone();
                r.close_dd(&mut d);
                assert_eq!(d.nd, want, "m {m} D {before:?} DD {:?}", r.t[ots::DD]);
                cases += 1;
                let run = (0..=m + 1)
                    .scan(0, |n, k| {
                        *n = if want[k] != before[k] { *n + 1 } else { 0 };
                        Some(*n)
                    })
                    .max()
                    .unwrap();
                changed += (run > 0) as usize;
                longest = longest.max(run);
            }
        }
        assert!(
            changed > cases / 2 && longest >= 20 && nsat > 1000,
            "{changed} of {cases} changed, longest chain {longest}, {nsat} with positive DD"
        );
    }

    #[test]
    fn vit_rows_match_node_order() {
        let mut rng = Rand(0x0b1e_55ed_0000_0007);
        let mut seen = std::collections::BTreeMap::<i32, usize>::new();
        for hmm in fixture_models() {
            let bg = Bg::new(hmm.alphabet);
            let gm = Profile::config(&hmm, &bg, 100, Mode::Local);
            let mut om = OProfile::convert(&gm);
            let rows = VitRows::new(&om);
            let mut dp = VitDp::default();
            for dsq in &filter_targets(&mut rng, &hmm) {
                om.reconfig_length(dsq.len());
                let a = vit_filter_rows(&om, &rows, &mut dp, dsq);
                let b = vit_filter_scalar(&om, dsq);
                assert_eq!(a, b, "Viterbi {} L={}", hmm.name, dsq.len());
                *seen.entry(a.status()).or_default() += 1;
            }
        }
        assert!(seen.contains_key(&0) && seen.contains_key(&16), "{seen:?}");
    }
}
