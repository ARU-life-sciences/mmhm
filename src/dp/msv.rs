//! The SSV and MSV filters (`impl_sse/ssvfilter.c`, `msvfilter.c`): ungapped local alignment
//! scores in saturating unsigned bytes.
//!
//! SSV ignores the J state, so it runs as independent diagonals; when J could have mattered, or
//! when the shortcut's shifted baseline can't tell an overflow, it returns
//! [`FilterScore::Undecided`] and the full MSV filter decides, as `p7_MSVFilter` does.

use crate::dp::FilterScore;
use crate::oprofile::OProfile;

/// The SSV verdict from its raw maximum `xe` (the end of `p7_SSVFilter`).
pub(crate) fn ssv_finish(om: &OProfile, xe: u16) -> FilterScore {
    let (bias, base) = (om.bias_b as u16, om.base_b as u16);
    let (tjb, tbm, tec) = (om.tjb_b as u16, om.tbm_b as u16, om.tec_b as u16);
    if xe >= 255 - bias {
        // overflow; the full filter overflows too only if our baseline is no higher than its
        return if (base as i32 - tjb as i32 - tbm as i32) < 128 {
            FilterScore::Undecided
        } else {
            FilterScore::Overflow
        };
    }
    let xe = xe
        .wrapping_add((base as i32 - tjb as i32 - tbm as i32) as u16)
        .wrapping_sub(128);
    if xe >= 255 - bias {
        return FilterScore::Overflow;
    }
    let xj = xe.wrapping_sub(tec);
    if xj > base {
        return FilterScore::Undecided; // the J state could have been used
    }
    FilterScore::Score(byte_score(om, xj as i32))
}

/// Can the SSV shortcut be used at all for this configuration?
#[inline]
pub fn ssv_applies(om: &OProfile) -> bool {
    (om.tjb_b as u32 + om.tbm_b as u32 + om.tec_b as u32 + om.bias_b as u32) < 127
}

/// `((float) (xJ - tjb_b) - (float) base_b) / scale_b - 3.0`: a byte score in nats, with the
/// -3 nat allowance for the N, C and J loops.
pub(crate) fn byte_score(om: &OProfile, xj: i32) -> f32 {
    let sc = (xj - om.tjb_b as i32) as f32 - om.base_b as f32;
    let sc = sc / om.scale_b;
    (sc as f64 - 3.0) as f32
}

/// The SSV diagonals' maximum, in node order: every diagonal starts at signed -128 and adds
/// the match score with signed saturation; the maximum is taken unsigned (`get_xE`). Values
/// after an overflow differ from HMMER's striped code, but only once an overflow is certain.
pub fn ssv_xe_scalar(om: &OProfile, dsq: &[u8]) -> u16 {
    let m = om.m;
    let mut prev = vec![-128i8; m + 1];
    let mut cur = vec![-128i8; m + 1];
    let mut xe: u8 = 128;
    for &x in dsq {
        for k in 1..=m {
            let v = prev[k - 1].saturating_sub(om.sb(k, x as usize) as i8);
            cur[k] = v;
            xe = xe.max(v as u8);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    xe as u16
}

/// `p7_SSVFilter`, node order.
pub fn ssv_filter_scalar(om: &OProfile, dsq: &[u8]) -> FilterScore {
    if !ssv_applies(om) {
        return FilterScore::Undecided;
    }
    ssv_finish(om, ssv_xe_scalar(om, dsq))
}

/// The full MSV filter with the J state (the body of `p7_MSVFilter` after SSV), node order.
pub fn msv_full_scalar(om: &OProfile, dsq: &[u8]) -> FilterScore {
    let m = om.m;
    let (bias, base, tec) = (om.bias_b, om.base_b, om.tec_b);
    let tjbm = om.tjb_b.wrapping_add(om.tbm_b);
    let mut dp = vec![0u8; m + 1]; // dp[0] stays 0: -infinity
    let mut xj: u8 = 0;
    let mut xb = base.saturating_sub(tjbm);
    for &x in dsq {
        let x = x as usize;
        let mut xe: u8 = 0;
        // dp[k] depends on the previous row's dp[k-1]: update from the top down
        for k in (1..=m).rev() {
            let sv = dp[k - 1]
                .max(xb)
                .saturating_add(bias)
                .saturating_sub(om.rb(k, x));
            dp[k] = sv;
            xe = xe.max(sv);
        }
        if xe.saturating_add(bias) == 255 {
            return FilterScore::Overflow;
        }
        let xe = xe.saturating_sub(tec);
        xj = xj.max(xe);
        xb = base.max(xj).saturating_sub(tjbm);
    }
    FilterScore::Score(byte_score(om, xj as i32))
}

/// The SSV and MSV byte costs in node order, one row of `M + 1` per residue code (node 0
/// unused), with the filters' DP rows: the same cells as [`ssv_xe_scalar`] and
/// [`msv_full_scalar`], computed a row at a time over plain slices, which the compiler turns
/// into vector instructions on any architecture (the filters on CPUs without AVX2, and on
/// Apple silicon).
#[derive(Clone, Debug)]
pub struct NodeRows {
    m: usize,
    sb: Vec<i8>,
    rb: Vec<u8>,
    s: [Vec<i8>; 2],
    r: [Vec<u8>; 2],
}

impl NodeRows {
    /// The rows of `om`'s byte costs. They don't depend on the target length.
    pub fn new(om: &OProfile) -> NodeRows {
        let (m, kp) = (om.m, om.abc.kp());
        let (mut sb, mut rb) = (vec![0i8; kp * (m + 1)], vec![0u8; kp * (m + 1)]);
        for x in 0..kp {
            for k in 1..=m {
                sb[x * (m + 1) + k] = om.sb(k, x) as i8;
                rb[x * (m + 1) + k] = om.rb(k, x);
            }
        }
        NodeRows {
            m,
            sb,
            rb,
            s: [Vec::new(), Vec::new()],
            r: [Vec::new(), Vec::new()],
        }
    }

    /// [`ssv_xe_scalar`].
    fn ssv_xe(&mut self, dsq: &[u8]) -> u16 {
        let m = self.m;
        let [prev, cur] = &mut self.s;
        for v in [&mut *prev, &mut *cur] {
            v.clear();
            v.resize(m + 1, -128);
        }
        let mut xe: u8 = 128;
        for &x in dsq {
            let x = x as usize;
            let c = &self.sb[x * (m + 1) + 1..(x + 1) * (m + 1)];
            for ((o, &p), &c) in cur[1..].iter_mut().zip(&prev[..m]).zip(c) {
                let v = p.saturating_sub(c);
                *o = v;
                xe = xe.max(v as u8);
            }
            std::mem::swap(prev, cur);
        }
        xe as u16
    }

    /// [`msv_full_scalar`].
    fn msv_full(&mut self, om: &OProfile, dsq: &[u8]) -> FilterScore {
        let m = self.m;
        let (bias, base, tec) = (om.bias_b, om.base_b, om.tec_b);
        let tjbm = om.tjb_b.wrapping_add(om.tbm_b);
        let [prev, cur] = &mut self.r;
        for v in [&mut *prev, &mut *cur] {
            v.clear();
            v.resize(m + 1, 0); // dp[0] stays 0: -infinity
        }
        let mut xj: u8 = 0;
        let mut xb = base.saturating_sub(tjbm);
        for &x in dsq {
            let x = x as usize;
            let c = &self.rb[x * (m + 1) + 1..(x + 1) * (m + 1)];
            let mut xe: u8 = 0;
            for ((o, &p), &c) in cur[1..].iter_mut().zip(&prev[..m]).zip(c) {
                let sv = p.max(xb).saturating_add(bias).saturating_sub(c);
                *o = sv;
                xe = xe.max(sv);
            }
            std::mem::swap(prev, cur);
            if xe.saturating_add(bias) == 255 {
                return FilterScore::Overflow;
            }
            let xe = xe.saturating_sub(tec);
            xj = xj.max(xe);
            xb = base.max(xj).saturating_sub(tjbm);
        }
        FilterScore::Score(byte_score(om, xj as i32))
    }
}

/// [`ssv_filter_scalar`] on node-order rows built from `om`.
pub fn ssv_filter_rows(om: &OProfile, r: &mut NodeRows, dsq: &[u8]) -> FilterScore {
    assert_eq!(r.m, om.m);
    if !ssv_applies(om) {
        return FilterScore::Undecided;
    }
    ssv_finish(om, r.ssv_xe(dsq))
}

/// [`msv_filter_scalar`] on node-order rows built from `om`.
pub fn msv_filter_rows(om: &OProfile, r: &mut NodeRows, dsq: &[u8]) -> FilterScore {
    match ssv_filter_rows(om, r, dsq) {
        FilterScore::Undecided => r.msv_full(om, dsq),
        s => s,
    }
}

/// `p7_MSVFilter`: SSV, then the full filter when SSV can't decide. Node order.
pub fn msv_filter_scalar(om: &OProfile, dsq: &[u8]) -> FilterScore {
    match ssv_filter_scalar(om, dsq) {
        FilterScore::Undecided => msv_full_scalar(om, dsq),
        r => r,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::testrand::{Rand, filter_targets, fixture_models};
    use crate::{Bg, Mode, Profile};

    /// The node-row SSV and MSV filters (the vectorized ones on CPUs without AVX2 and on Apple
    /// silicon) against the node-order ones: every fixture model, random targets of awkward
    /// lengths, and consensus-built targets that overflow or need the J state; every outcome
    /// (score, overflow, SSV deferring to MSV) must be reached.
    #[test]
    fn node_rows_match_node_order() {
        let mut rng = Rand(0x5eed_0f00_de00_0001);
        let mut seen = std::collections::BTreeMap::<String, usize>::new();
        for hmm in fixture_models() {
            let bg = Bg::new(hmm.alphabet);
            let gm = Profile::config(&hmm, &bg, 100, Mode::Local);
            let mut om = OProfile::convert(&gm);
            let mut rows = NodeRows::new(&om);
            for dsq in &filter_targets(&mut rng, &hmm) {
                om.reconfig_length(dsq.len());
                let ctx = format!("{} L={}", hmm.name, dsq.len());
                let a = ssv_filter_rows(&om, &mut rows, dsq);
                assert_eq!(a, ssv_filter_scalar(&om, dsq), "SSV {ctx}");
                let b = msv_filter_rows(&om, &mut rows, dsq);
                assert_eq!(b, msv_filter_scalar(&om, dsq), "MSV {ctx}");
                *seen.entry(format!("ssv{}", a.status())).or_default() += 1;
                *seen.entry(format!("msv{}", b.status())).or_default() += 1;
            }
        }
        for k in ["ssv0", "ssv16", "ssv19", "msv0", "msv16"] {
            assert!(
                seen.get(k).copied().unwrap_or(0) > 0,
                "no {k} case: {seen:?}"
            );
        }
    }
}
