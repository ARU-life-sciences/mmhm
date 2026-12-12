//! The integer filters (SSV, MSV, Viterbi) striped 16 bytes or 8 words wide, on any
//! architecture: NEON on Apple silicon and ARM Linux, SSE2 on x86 CPUs without AVX2.
//!
//! The layouts and the order of operations are those of [`super::avx2`] (and so of HMMER's
//! SSE code) at half the width: node `k` (1-based) sits in vector `q = (k-1) % Q`, lane
//! `z = (k-1) / Q`; lanes past M are padding that can't contribute. The scores don't depend on
//! the width (see [`crate::dp`]). The vectors are [`super::vec16`]'s: NEON or SSE2
//! instructions, or arrays on other architectures.
//!
//! SSV keeps bands of up to [`BANDS`] vectors in registers while the whole sequence streams
//! past, as Bjarne Knudsen's scheme in `ssvfilter.c` does. Every register index is a constant
//! once a band width is chosen, so the compiler can keep the band out of memory.

use crate::dp::FilterScore;
use crate::dp::longtarget::Window;
use crate::dp::msv::{byte_score, ssv_applies, ssv_finish};
use crate::oprofile::{OProfile, nqb, nqw, ots, oxs};
use crate::profile::xs;

pub use super::vec16::{V16, W8};

const NEG: i16 = -32768;

/// Registers per SSV band: 24 of NEON's 32 registers; 12 of SSE2's 16, which (without AVX's
/// three-operand forms) spills at 13. HMMER's `MAX_BANDS` is 14 for SSE.
#[cfg(target_arch = "aarch64")]
pub const BANDS: usize = 24;
#[cfg(not(target_arch = "aarch64"))]
pub const BANDS: usize = 12;

/// A model's byte scores striped 16 wide.
#[derive(Clone, Debug)]
pub struct Profile16 {
    pub m: usize,
    /// Byte vectors per row.
    pub qb: usize,
    /// SSV scores `[x][q]`, `qb + BANDS - 1` vectors per code (the tail wraps around).
    sbv: Vec<V16>,
    /// MSV costs `[x][q]`, `qb` vectors per code.
    rbv: Vec<V16>,
}

impl Profile16 {
    pub fn new(om: &OProfile) -> Profile16 {
        let m = om.m;
        let kp = om.abc.kp();
        let qb = nqb(m);
        let stride = qb + BANDS - 1;
        let mut sbv = Vec::with_capacity(kp * stride);
        let mut rbv = Vec::with_capacity(kp * qb);
        for x in 0..kp {
            for q in 0..qb {
                // padding: cost 255, whose SSV score byte is ((127+bias) -sat 255) ^ 127
                let k = |z: usize| q + 1 + z * qb;
                rbv.push(V16::from_array(std::array::from_fn(|z| {
                    if k(z) <= m { om.rb(k(z), x) } else { 255 }
                })));
                sbv.push(V16::from_array(std::array::from_fn(|z| {
                    if k(z) <= m { om.sb(k(z), x) } else { 127 }
                })));
            }
            for q in qb..stride {
                sbv.push(sbv[x * stride + q % qb]);
            }
        }
        Profile16 { m, qb, sbv, rbv }
    }
}

/// A model's Viterbi word scores striped 8 wide.
#[derive(Clone, Debug)]
pub struct VitProfile8 {
    /// Word vectors per row.
    pub qw: usize,
    /// Match scores `[x][q]`.
    rwv: Vec<W8>,
    /// Transitions: per q the seven vectors BM MM IM DM MD MI II, then `qw` DD vectors.
    twv: Vec<W8>,
}

impl VitProfile8 {
    pub fn new(om: &OProfile) -> VitProfile8 {
        let m = om.m;
        let kp = om.abc.kp();
        let qw = nqw(m);
        let words = |f: &dyn Fn(usize) -> i16| -> W8 { W8::from_array(std::array::from_fn(f)) };
        let mut rwv = Vec::with_capacity(kp * qw);
        for x in 0..kp {
            for q in 0..qw {
                rwv.push(words(&|z| {
                    let k = q + 1 + z * qw;
                    if k <= m { om.rw(k, x) } else { NEG }
                }));
            }
        }
        let mut twv = Vec::with_capacity(8 * qw);
        for q in 0..qw {
            for t in 0..7 {
                twv.push(words(&|z| {
                    let k = q + 1 + z * qw;
                    if k <= m { om.tw(k, t) } else { NEG }
                }));
            }
        }
        for q in 0..qw {
            twv.push(words(&|z| {
                let k = q + 1 + z * qw;
                if k <= m { om.tw(k, ots::DD) } else { NEG }
            }));
        }
        VitProfile8 { qw, rwv, twv }
    }
}

// ---- SSV ----

/// One band of `W` diagonal registers starting at vector `q`, streamed over the whole
/// sequence (`calc_band_W` in `ssvfilter.c`); returns the band's running maximum. Register
/// `e` follows its diagonals through vectors `q + e`, `q + e + 1`, ...; on passing the last
/// vector they move up a lane and carry on from vector 0.
#[inline(always)]
fn ssv_band<const W: usize>(dsq: &[u8], p: &Profile16, q: usize) -> V16 {
    let nq = p.qb;
    let stride = nq + BANDS - 1;
    let sbv = &p.sbv[..];
    let begin = V16::splat(0x80);
    let mut sv = [begin; W];
    // two running maxima, for even and odd registers
    let (mut xa, mut xb) = (begin, begin);
    let l = dsq.len();

    // every register takes its next diagonal step; register e's score vector is at `off + e`
    macro_rules! step {
        ($off:expr) => {{
            let off = $off;
            let rsc: &[V16; W] = sbv[off..off + W].try_into().unwrap();
            for e in 0..W {
                sv[e] = sv[e].subs_i8(rsc[e]);
                if e % 2 == 0 {
                    xa = xa.max(sv[e]);
                } else {
                    xb = xb.max(sv[e]);
                }
            }
        }};
    }
    // W steps as the registers wrap past the last vector, last register first; each register
    // index is a literal, those past W skipped
    macro_rules! convert {
        ($i:ident, $check:expr) => {
            convert!(@ $i, $check, 27 26 25 24 23 22 21 20 19 18 17 16 15 14 13 12 11 10 9 8 7 6 5 4 3 2 1 0)
        };
        (@ $i:ident, $check:expr, $($r:literal)*) => {{
            'conv: {
                $(
                    if $r < W {
                        if $check && $i >= l {
                            break 'conv;
                        }
                        step!(dsq[$i] as usize * stride + nq - 1 - $r);
                        sv[$r] = sv[$r].shl1(0x80);
                        $i += 1;
                    }
                )*
            }
        }};
    }
    const { assert!(W <= 28) };

    let mut i = 0;
    while i < l && i + q + W < nq {
        step!(dsq[i] as usize * stride + i + q);
        i += 1;
    }
    let mut i = nq - q - W;
    convert!(i, true);
    let _ = i;

    let mut i2 = nq - q;
    while i2 + nq < l {
        for i in 0..nq - W {
            step!(dsq[i2 + i] as usize * stride + i);
        }
        let mut i = i2 + nq - W;
        convert!(i, false);
        let _ = i;
        i2 += nq;
    }
    let mut i = 0;
    while i2 + i < l && i < nq - W {
        step!(dsq[i2 + i] as usize * stride + i);
        i += 1;
    }
    let mut i = i + i2;
    convert!(i, true);
    let _ = i;
    xa.max(xb)
}

/// [`ssv_band`] at width `w` (1 to [`BANDS`]).
fn ssv_band_w(w: usize, dsq: &[u8], p: &Profile16, q: usize) -> V16 {
    macro_rules! widths {
        ($($n:literal)*) => {
            match w {
                $($n if $n <= BANDS => ssv_band::<$n>(dsq, p, q),)*
                _ => unreachable!("band width {w}"),
            }
        };
    }
    widths!(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24)
}

/// The SSV diagonals' maximum (see [`super::msv::ssv_xe_scalar`]).
fn ssv_xe(p: &Profile16, dsq: &[u8]) -> u16 {
    let nq = p.qb;
    let mut xe = V16::splat(0x80);
    let bands = nq.div_ceil(BANDS);
    let mut last_q = 0;
    for b in 0..bands {
        let q = nq * (b + 1) / bands;
        xe = xe.max(ssv_band_w(q - last_q, dsq, p, last_q));
        last_q = q;
    }
    xe.hmax() as u16
}

/// `p7_SSVFilter`, 16 bytes wide.
pub fn ssv_filter(om: &OProfile, p: &Profile16, dsq: &[u8]) -> FilterScore {
    if !ssv_applies(om) {
        return FilterScore::Undecided;
    }
    ssv_finish(om, ssv_xe(p, dsq))
}

// ---- MSV ----

/// The full MSV filter without SSV first (row-by-row striped DP). `dp` is scratch.
pub fn msv_full(om: &OProfile, p: &Profile16, dsq: &[u8], dp: &mut Vec<V16>) -> FilterScore {
    let nq = p.qb;
    dp.clear();
    dp.resize(nq, V16::splat(0));
    let biasv = V16::splat(om.bias_b);
    let (base, tec) = (om.base_b, om.tec_b);
    let tjbm = om.tjb_b.wrapping_add(om.tbm_b);
    let mut xj: u8 = 0;
    let mut xb = base.saturating_sub(tjbm);
    for &x in dsq {
        let x = x as usize;
        let rsc = &p.rbv[x * nq..(x + 1) * nq];
        let xbv = V16::splat(xb);
        let mut xev = V16::splat(0);
        let mut mpv = dp[nq - 1].shl1(0);
        for (d, &c) in dp.iter_mut().zip(rsc) {
            let sv = mpv.max(xbv).adds(biasv).subs(c);
            xev = xev.max(sv);
            mpv = std::mem::replace(d, sv);
        }
        let xe = xev.hmax();
        if xe.saturating_add(om.bias_b) == 255 {
            return FilterScore::Overflow;
        }
        let xe = xe.saturating_sub(tec);
        xj = xj.max(xe);
        xb = base.max(xj).saturating_sub(tjbm);
    }
    FilterScore::Score(byte_score(om, xj as i32))
}

/// `p7_MSVFilter`, 16 bytes wide: SSV, then the full filter if SSV can't decide.
pub fn msv_filter(om: &OProfile, p: &Profile16, dsq: &[u8], dp: &mut Vec<V16>) -> FilterScore {
    match ssv_filter(om, p, dsq) {
        FilterScore::Undecided => msv_full(om, p, dsq, dp),
        r => r,
    }
}

// ---- Viterbi filter ----

/// The Viterbi DP's cells for one row: M, D, I vectors per q.
const MM: usize = 0;
const DD: usize = 1;
const II: usize = 2;

/// One Viterbi row for residue `x` (the inner loop of `p7_ViterbiFilter`): the M, D (before
/// D->D paths) and I cells, in place of the previous row's. Returns the row's largest M, and
/// the M->D values out of the row's last vectors (`dcv`) with the largest M->D value.
#[inline(always)]
fn vit_row(p: &VitProfile8, x: usize, xb: i16, dp: &mut [W8]) -> (i16, W8, i16) {
    let nq = p.qw;
    let neg = W8::splat(NEG);
    let rsc = &p.rwv[x * nq..(x + 1) * nq];
    let tsc = &p.twv[..7 * nq];
    let mut dcv = neg;
    let mut xev = neg;
    let mut dmaxv = neg;
    let xbv = W8::splat(xb);
    let last = 3 * (nq - 1);
    let mut mpv = dp[last + MM].shl1_neg();
    let mut dpv = dp[last + DD].shl1_neg();
    let mut ipv = dp[last + II].shl1_neg();
    let cells = dp.as_chunks_mut::<3>().0;
    for ((cell, t), &r) in cells.iter_mut().zip(tsc.as_chunks::<7>().0).zip(rsc) {
        let mut sv = xbv.adds(t[ots::BM]);
        sv = sv.max(mpv.adds(t[ots::MM]));
        sv = sv.max(ipv.adds(t[ots::IM]));
        sv = sv.max(dpv.adds(t[ots::DM]));
        sv = sv.adds(r);
        xev = xev.max(sv);
        mpv = cell[MM];
        dpv = cell[DD];
        ipv = cell[II];
        cell[MM] = sv;
        cell[DD] = dcv;
        dcv = sv.adds(t[ots::MD]);
        dmaxv = dcv.max(dmaxv);
        cell[II] = mpv.adds(t[ots::MI]).max(ipv.adds(t[ots::II]));
    }
    (xev.hmax(), dcv, dmaxv.hmax())
}

/// Farrar's lazy F for the row [`vit_row`] left in `dp`: with `close`, the D->D paths (a full
/// pass, then more while crossing a segment boundary helps); otherwise only the M->D values
/// out of the last vectors, into vector 0.
#[inline(always)]
fn vit_dd(p: &VitProfile8, dp: &mut [W8], dcv: W8, close: bool) {
    let nq = p.qw;
    let tdd = &p.twv[7 * nq..8 * nq];
    let mut dcv = dcv.shl1_neg();
    if !close {
        dp[DD] = dcv;
        return;
    }
    for (cell, &t) in dp.as_chunks_mut::<3>().0.iter_mut().zip(tdd) {
        let v = dcv.max(cell[DD]);
        cell[DD] = v;
        dcv = v.adds(t);
    }
    loop {
        dcv = dcv.shl1_neg();
        let mut q = 0;
        while q < nq {
            let cur = dp[3 * q + DD];
            if !dcv.any_gt(cur) {
                break;
            }
            let v = dcv.max(cur);
            dp[3 * q + DD] = v;
            dcv = v.adds(tdd[q]);
            q += 1;
        }
        if q < nq {
            break;
        }
    }
}

/// `p7_ViterbiFilter`, 8 words wide. `dp` is scratch.
pub fn vit_filter(om: &OProfile, p: &VitProfile8, dsq: &[u8], dp: &mut Vec<W8>) -> FilterScore {
    dp.clear();
    dp.resize(3 * p.qw, W8::splat(NEG));
    let xw = &om.xw;
    let wrap = |v: i32| v as i16;
    let mut xn: i16 = om.base_w;
    let mut xb: i16 = wrap(xn as i32 + xw[xs::N][oxs::MOVE] as i32);
    let mut xj: i16 = NEG;
    let mut xc: i16 = NEG;
    for &x in dsq {
        let (xe, dcv, dmax) = vit_row(p, x as usize, xb, dp);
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
        vit_dd(p, dp, dcv, dmax as i32 + om.ddbound_w as i32 > xb as i32);
    }
    if xc > NEG {
        let sc = xc as f32 + xw[xs::C][oxs::MOVE] as f32 - om.base_w as f32;
        let sc = sc / om.scale_w;
        FilterScore::Score((sc as f64 - 3.0) as f32)
    } else {
        FilterScore::Score(f32::NEG_INFINITY)
    }
}

/// `p7_ViterbiFilter_longtarget`, 8 words wide (the same windows as
/// [`super::longtarget::vit_longtarget_scalar`], bit for bit): a length-1 window at every
/// (row, node) holding a row's maximum when that maximum reaches `sc_thresh`, then the DP
/// restarts. `om` gives the special transitions for the window's length; `dp` is scratch.
pub fn vit_longtarget(
    om: &OProfile,
    p: &VitProfile8,
    dsq: &[u8],
    sc_thresh: i16,
    dp: &mut Vec<W8>,
    out: &mut Vec<Window>,
) {
    let (m, l, nq) = (om.m, dsq.len(), p.qw);
    assert_eq!(nq, nqw(m));
    dp.clear();
    dp.resize(3 * nq, W8::splat(NEG));
    let xw = &om.xw;
    let wrap = |v: i32| v as i16;
    let mut xn: i16 = om.base_w;
    let mut xb: i16 = wrap(xn as i32 + xw[xs::N][oxs::MOVE] as i32);
    let mut xj: i16 = NEG;
    for (r, &x) in dsq.iter().enumerate() {
        let (xe, dcv, dmax) = vit_row(p, x as usize, xb, dp);
        if xe >= sc_thresh {
            // every node at the row's maximum, in the order of HMMER's 8-lane striping (by
            // (k - 1) mod Q, then k), which is this layout's
            for q in 0..nq {
                for (z, &v) in dp[3 * q + MM].to_array().iter().enumerate() {
                    let k = q + 1 + z * nq;
                    if k <= m && v == xe {
                        out.push(Window::new((r + 1) as i64, k as i64, 1, l as i64));
                    }
                }
            }
            dp.fill(W8::splat(NEG));
            continue;
        }
        // (xC is updated too, but a long-target scan never reads it)
        xn = wrap(xn as i32 + xw[xs::N][oxs::LOOP] as i32);
        xj = wrap(
            (xj as i32 + xw[xs::J][oxs::LOOP] as i32).max(xe as i32 + xw[xs::E][oxs::LOOP] as i32),
        );
        xb = wrap(
            (xj as i32 + xw[xs::J][oxs::MOVE] as i32).max(xn as i32 + xw[xs::N][oxs::MOVE] as i32),
        );
        vit_dd(p, dp, dcv, dmax as i32 + om.ddbound_w as i32 > xb as i32);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::msv::{msv_filter_scalar, ssv_filter_scalar};
    use crate::dp::testrand::{Rand, filter_targets, fixture_models};
    use crate::dp::vit::vit_filter_scalar;
    use crate::{Bg, Mode, Profile};

    /// The striped SSV, MSV and Viterbi filters against the node-order ones: every fixture
    /// model, random targets of awkward lengths, and consensus-built targets that overflow or
    /// need the J state; every outcome (score, overflow, SSV deferring to MSV) must be
    /// reached, and SSV must run with several bands and with bands of every width.
    #[test]
    fn striped16_matches_node_order() {
        let mut rng = Rand(0x5eed_0f00_de00_0016);
        let mut seen = std::collections::BTreeMap::<String, usize>::new();
        for hmm in fixture_models() {
            let bg = Bg::new(hmm.alphabet);
            for mode in [Mode::Local, Mode::UniLocal] {
                let gm = Profile::config(&hmm, &bg, 100, mode);
                let mut om = OProfile::convert(&gm);
                let p = Profile16::new(&om);
                let vp = VitProfile8::new(&om);
                let (mut dp, mut wdp) = (Vec::new(), Vec::new());
                let bands = p.qb.div_ceil(BANDS);
                *seen.entry(format!("bands{}", bands.min(3))).or_default() += 1;
                for dsq in &filter_targets(&mut rng, &hmm) {
                    om.reconfig_length(dsq.len());
                    let ctx = format!("{} {mode:?} L={}", hmm.name, dsq.len());
                    let a = ssv_filter(&om, &p, dsq);
                    assert_eq!(a, ssv_filter_scalar(&om, dsq), "SSV {ctx}");
                    let b = msv_filter(&om, &p, dsq, &mut dp);
                    assert_eq!(b, msv_filter_scalar(&om, dsq), "MSV {ctx}");
                    let v = vit_filter(&om, &vp, dsq, &mut wdp);
                    assert_eq!(v, vit_filter_scalar(&om, dsq), "Viterbi {ctx}");
                    *seen.entry(format!("ssv{}", a.status())).or_default() += 1;
                    *seen.entry(format!("msv{}", b.status())).or_default() += 1;
                    *seen.entry(format!("vit{}", v.status())).or_default() += 1;
                }
            }
        }
        for k in [
            "ssv0", "ssv16", "ssv19", "msv0", "msv16", "vit0", "vit16", "bands1", "bands2",
        ] {
            assert!(
                seen.get(k).copied().unwrap_or(0) > 0,
                "no {k} case: {seen:?}"
            );
        }
    }

    /// Every band width on its own, against the node-order SSV maximum: Pkinase cut or
    /// repeated to M = 16 w - 3 nodes for w = 2 to BANDS (one band of each width), then to
    /// sizes needing two and three bands, on random targets, some shorter than the model.
    #[test]
    fn ssv_bands_of_every_width() {
        use crate::dp::msv::ssv_xe_scalar;
        use crate::dp::testrand::{random_seq, resized};
        let mut rng = Rand(0x5eed_0f00_ba4d_0016);
        let pk = fixture_models()
            .into_iter()
            .find(|h| h.name == "Pkinase")
            .unwrap();
        let mut widths = std::collections::BTreeSet::new();
        let sizes = (2..=BANDS).map(|w| 16 * w - 3).chain([
            16 * BANDS + 1,
            16 * 2 * BANDS + 7,
            16 * 3 * BANDS - 3,
        ]);
        for m in sizes {
            let hmm = resized(&pk, m);
            let bg = Bg::new(hmm.alphabet);
            let gm = Profile::config(&hmm, &bg, 100, Mode::Local);
            let om = OProfile::convert(&gm);
            let p = Profile16::new(&om);
            let bands = p.qb.div_ceil(BANDS);
            widths.insert(p.qb / bands);
            for len in [1, 2, 3, m / 2, m, 2 * m + 5, 3 * m + 1] {
                let dsq = random_seq(&mut rng, hmm.alphabet, len);
                assert_eq!(ssv_xe(&p, &dsq), ssv_xe_scalar(&om, &dsq), "M={m} L={len}");
            }
        }
        assert!(
            (2..=BANDS).all(|w| widths.contains(&w)),
            "band widths {widths:?}"
        );
    }
}
