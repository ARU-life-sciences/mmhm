//! nhmmer's long-target filters, node order: the scanning SSV filter that finds high-scoring
//! diagonals in a long sequence (`p7_SSVFilter_longtarget`), the Viterbi filter that marks
//! where a window's alignments end (`p7_ViterbiFilter_longtarget`), and the windows they
//! produce (`P7_HMM_WINDOW`), extended and merged as `p7_pli_ExtendAndMergeWindows` does with
//! the per-node prefix and suffix lengths of `P7_SCOREDATA`.
//!
//! Both filters reset their DP when a row reaches the threshold, so they are reproduced row by
//! row, including which model position HMMER's striped code finds first when several hold the
//! row's maximum (its order is by striped vector, then lane, at SSE width).

use crate::dp::avx2::V32;
use crate::float::{ftz, log};
use crate::oprofile::{OProfile, nqb, nqf, nqw, ots, oxs};
use crate::profile::xs;

/// `eslCONST_LOG2`.
const LOG2: f64 = std::f64::consts::LN_2;

/// `P7_HMM_WINDOW`, the fields the sequence pipeline uses. The struct holds `n` and
/// `target_len` as `int64_t`, `length` as `int32_t` and `k` as `int16_t`; values are stored
/// through `p7_hmmwindow_new`'s narrower parameters, as [`Window::new`] does.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Window {
    /// First target position, 1-based.
    pub n: i64,
    /// Model position the seed diagonal ends at.
    pub k: i64,
    pub length: i64,
    /// Length of the sequence the window lies in.
    pub target_len: i64,
}

impl Window {
    /// `p7_hmmwindow_new(list, 0, pos, 0, k, length, .., target_len)`.
    pub fn new(pos: i64, k: i64, length: i64, target_len: i64) -> Window {
        Window {
            n: pos as u32 as i64,
            k: k as u16 as i16 as i64,
            length: length as u32 as i32 as i64,
            target_len: target_len as u32 as i64,
        }
    }
}

/// `(int) x` for a double: `cvttsd2si`, which gives `INT_MIN` for NaN and out-of-range values.
#[inline]
pub(crate) fn c_int(x: f64) -> i32 {
    if x.is_nan() || x >= 2147483648.0 || x <= -2147483649.0 {
        i32::MIN
    } else {
        x as i32
    }
}

/// `P7_SCOREDATA` for the standard (non-FM) pipeline: the SSV costs in node order, and the
/// relative prefix and suffix lengths that size a window around a seed.
#[derive(Clone, Debug)]
pub struct ScoreData {
    pub m: usize,
    pub kp: usize,
    /// MSV match costs `[k * kp + x]` for nodes 1..=M (`p7_oprofile_GetSSVEmissionScoreArray`).
    pub ssv: Vec<u8>,
    /// `prefix_lengths[0..=M]`, cumulative.
    pub prefix: Vec<f32>,
    /// `suffix_lengths[0..=M]`.
    pub suffix: Vec<f32>,
}

impl ScoreData {
    /// `p7_hmm_ScoreDataCreate` and `p7_hmm_ScoreDataComputeRest` (which HMMER runs the first
    /// time a seed is found; its values depend only on the model).
    #[allow(clippy::needless_range_loop)]
    pub fn new(om: &OProfile) -> ScoreData {
        let (m, kp) = (om.m, om.abc.kp());
        let mut ssv = vec![0u8; (m + 1) * kp];
        for k in 1..=m {
            for x in 0..kp {
                ssv[k * kp + x] = om.rb(k, x);
            }
        }
        // MI and II probabilities out of node k, as the striped Forward profile holds them
        let nq = nqf(m);
        let tf = |k: usize, t: usize| {
            let (q, z) = ((k - 1) % nq, (k - 1) / nq);
            om.tfv[(q * 7 + t) * 4 + z]
        };
        let mut prefix = vec![0.0f32; m + 1];
        let mut suffix = vec![0.0f32; m + 1];
        let mut sum = 0.0f32;
        for k in 1..m {
            let (t_mi, t_ii) = (tf(k, ots::MI), tf(k, ots::II));
            prefix[k] = if t_mi == 0.0 {
                1.0
            } else {
                // 1 + (int)(log(1e-7 / t_mis[k]) / log(t_iis[k]))
                let l = log(1e-7 / t_mi as f64) / log(t_ii as f64);
                (1i32.wrapping_add(c_int(l))) as f32
            };
            sum = ftz(sum + prefix[k]);
        }
        for p in prefix.iter_mut().take(m).skip(1) {
            *p = ftz(*p / sum);
        }
        if m >= 1 {
            suffix[m] = prefix[m - 1];
            for k in (1..m).rev() {
                suffix[k] = ftz(suffix[k + 1] + prefix[k - 1]);
            }
        }
        for k in 2..m {
            prefix[k] = ftz(prefix[k] + prefix[k - 1]);
        }
        ScoreData {
            m,
            kp,
            ssv,
            prefix,
            suffix,
        }
    }

    #[inline]
    fn cost(&self, k: usize, x: u8) -> i32 {
        self.ssv[k * self.kp + x as usize] as i32
    }

    /// The costs by residue in 32-node chunks for the AVX2 SSV scan: chunk `c` of residue `x`
    /// at `[x * nc + c]` holds nodes `32c + 1 ..= 32c + 32`, 255 past M.
    pub fn ssv_rows(&self) -> Vec<V32> {
        let nc = self.m.div_ceil(32).max(1);
        let mut v = vec![V32([255; 32]); self.kp * nc];
        for x in 0..self.kp {
            for k in 1..=self.m {
                v[x * nc + (k - 1) / 32].0[(k - 1) % 32] = self.ssv[k * self.kp + x];
            }
        }
        v
    }
}

/// The SSV threshold byte of `p7_SSVFilter_longtarget`: the score that a window of length
/// `max_length` needs for P <= F1. `om` is configured for `max_length` (`tjb_b`), `nullsc` is
/// the null score at that length, and `invp` is `esl_gumbel_invsurv(F1, mmu, mlambda)` as a
/// float.
pub fn ssv_threshold(om: &OProfile, nullsc: f32, invp: f32) -> u8 {
    let v = ((nullsc as f64 + invp as f64 * LOG2 + 3.0) * om.scale_b as f64)
        + om.base_b as f64
        + om.tec_b as f64
        + om.tjb_b as f64;
    c_int(v.ceil()) as u8
}

/// The Viterbi threshold word of `p7_ViterbiFilter_longtarget` for a window whose filter score
/// is `filtersc`; `invp` is `esl_gumbel_invsurv(F2, vmu, vlambda)` as a float. `om` is
/// configured for the window's length model.
pub fn vit_threshold(om: &OProfile, filtersc: f32, invp: f32) -> i16 {
    let v = ((filtersc as f64 + LOG2 * invp as f64 + 3.0) * om.scale_w as f64)
        - om.xw[xs::E][oxs::MOVE] as f32 as f64
        - om.xw[xs::C][oxs::MOVE] as f32 as f64
        + om.base_w as f32 as f64;
    c_int(v.ceil()) as i16
}

/// After a row reached the SSV threshold at model position `end` with score `sc` (row `i`,
/// 1-based): recover the diagonal's start, extend it while it can still gain, and return the
/// window and the row the scan resumes after (the diagonal's best end).
pub(crate) fn ssv_seed(
    om: &OProfile,
    sd: &ScoreData,
    dsq: &[u8],
    i: usize,
    end: usize,
    sc: i32,
) -> (Window, usize) {
    let l = dsq.len();
    let m = om.m;
    let (base, tjb, tbm, bias) = (
        om.base_b as i32,
        om.tjb_b as i32,
        om.tbm_b as i32,
        om.bias_b as i32,
    );
    // back along the diagonal to where it rose from the B state
    let mut rem_sc = sc;
    let (mut start, mut target_start) = (end as i64, i as i64);
    while rem_sc > base - tjb - tbm && start >= 1 && target_start >= 1 {
        rem_sc -= bias - sd.cost(start as usize, dsq[target_start as usize - 1]);
        start -= 1;
        target_start -= 1;
    }
    start += 1;
    target_start += 1;

    // forward along it, while some extension within 5 residues still scores as high
    let (mut k, mut n) = (end + 1, i + 1);
    let (mut max_end, mut max_sc, mut sc, mut since) = (i, sc, sc, 0);
    while k < m && n <= l {
        sc += bias - sd.cost(k, dsq[n - 1]);
        if sc >= max_sc {
            max_sc = sc;
            max_end = n;
            since = 0;
        } else {
            since += 1;
            if since == 5 {
                break;
            }
        }
        k += 1;
        n += 1;
    }
    let end = end as i64 + (max_end - i) as i64;
    (
        Window::new(target_start, end, end - start + 1, l as i64),
        max_end,
    )
}

/// The SSV row maximum's position as HMMER's striped code finds it: among positions holding
/// `best` (>= the threshold), the first by SSE vector `q = (k-1) % Q`, then lane.
pub(crate) fn ssv_pick(m: usize, row: impl Fn(usize) -> u8, best: u8) -> usize {
    let nq = nqb(m);
    for q in 0..nq {
        let mut k = q + 1;
        while k <= m {
            if row(k) == best {
                return k;
            }
            k += nq;
        }
    }
    unreachable!("SSV row maximum not found")
}

/// `p7_SSVFilter_longtarget`, node order: scan `dsq` (unpadded) and append a window for each
/// seed whose diagonal reaches `sc_thresh`. `om` is configured for the model's `max_length`.
pub fn ssv_longtarget_scalar(
    om: &OProfile,
    sd: &ScoreData,
    dsq: &[u8],
    sc_thresh: u8,
    out: &mut Vec<Window>,
) {
    let m = om.m;
    let l = dsq.len();
    let bias = om.bias_b;
    let xb = om.base_b.saturating_sub(om.tjb_b.wrapping_add(om.tbm_b));
    let mut dp = vec![0u8; m + 1]; // dp[0] stays 0: -infinity
    let mut i = 1;
    while i <= l {
        let x = dsq[i - 1];
        let mut xe = 0u8;
        for k in (1..=m).rev() {
            let v = dp[k - 1]
                .max(xb)
                .saturating_add(bias)
                .saturating_sub(sd.cost(k, x) as u8);
            dp[k] = v;
            xe = xe.max(v);
        }
        if xe >= sc_thresh {
            let end = ssv_pick(m, |k| dp[k], xe);
            dp.fill(0);
            let (w, resume) = ssv_seed(om, sd, dsq, i, end, xe as i32);
            out.push(w);
            i = resume;
        }
        i += 1;
    }
}

/// `p7_ViterbiFilter_longtarget`, node order: append a length-1 window at every (row, node)
/// holding a row's maximum when that maximum reaches `sc_thresh`, then restart the DP. `om` is
/// configured (local multihit) for the window's length model.
/// [`ssv_longtarget_scalar`] on AVX2 (same windows, bit for bit): the DP row in node order,
/// 32 nodes a vector, each node fed by its diagonal predecessor one byte lane down. `rows`
/// is [`ScoreData::ssv_rows`] and `dp` a reusable buffer.
pub fn ssv_longtarget_avx2(
    om: &OProfile,
    sd: &ScoreData,
    rows: &[V32],
    dsq: &[u8],
    sc_thresh: u8,
    dp: &mut Vec<V32>,
    out: &mut Vec<Window>,
) {
    assert!(crate::dp::avx2::available());
    // SAFETY: AVX2 is available (checked above)
    unsafe { ssv_lt_avx2(om, sd, rows, dsq, sc_thresh, dp, out) }
}

#[target_feature(enable = "avx2")]
unsafe fn ssv_lt_avx2(
    om: &OProfile,
    sd: &ScoreData,
    rows: &[V32],
    dsq: &[u8],
    sc_thresh: u8,
    dp: &mut Vec<V32>,
    out: &mut Vec<Window>,
) {
    use std::arch::x86_64::*;
    // SAFETY: AVX2 is enabled; every pointer is into `rows` (nc chunks per residue) or `dp`
    // (nc chunks), within bounds
    unsafe {
        let m = om.m;
        let l = dsq.len();
        let nc = m.div_ceil(32).max(1);
        assert_eq!(rows.len(), sd.kp * nc);
        dp.clear();
        dp.resize(nc, V32([0; 32]));
        let xb = om.base_b.saturating_sub(om.tjb_b.wrapping_add(om.tbm_b));
        let (xbv, biasv) = (
            _mm256_set1_epi8(xb as i8),
            _mm256_set1_epi8(om.bias_b as i8),
        );
        let tv = _mm256_set1_epi8(sc_thresh as i8);
        let zero = _mm256_setzero_si256();
        let p = dp.as_mut_ptr() as *mut __m256i;
        let mut i = 1;
        while i <= l {
            let cost = rows.as_ptr().add(dsq[i - 1] as usize * nc) as *const __m256i;
            let mut acc = zero;
            // descending, so that each chunk still sees the previous row's chunk below it
            let mut cur = _mm256_load_si256(p.add(nc - 1));
            for c in (0..nc).rev() {
                let below = if c > 0 {
                    _mm256_load_si256(p.add(c - 1))
                } else {
                    zero
                };
                // [below[31], cur[0..31]]: each node's diagonal predecessor
                let t = _mm256_permute2x128_si256::<0x03>(cur, below);
                let prev = _mm256_alignr_epi8::<15>(cur, t);
                let v = _mm256_subs_epu8(
                    _mm256_adds_epu8(_mm256_max_epu8(prev, xbv), biasv),
                    _mm256_load_si256(cost.add(c)),
                );
                _mm256_store_si256(p.add(c), v);
                acc = _mm256_max_epu8(acc, v);
                cur = below;
            }
            if _mm256_movemask_epi8(_mm256_cmpeq_epi8(_mm256_max_epu8(acc, tv), acc)) != 0 {
                let row = |k: usize| dp[(k - 1) / 32].0[(k - 1) % 32];
                let xe = (1..=m).map(row).max().unwrap();
                let end = ssv_pick(m, row, xe);
                dp.iter_mut().for_each(|v| v.0 = [0; 32]);
                let (w, resume) = ssv_seed(om, sd, dsq, i, end, xe as i32);
                out.push(w);
                i = resume;
            }
            i += 1;
        }
    }
}

/// [`vit_longtarget_scalar`] on AVX2 (same windows, bit for bit), striped 16 words wide as
/// [`crate::dp::avx2`]'s Viterbi filter. `p` is built from the same model; `om` gives the
/// special transitions for the window's length. `dp` is a reusable buffer.
pub fn vit_longtarget_avx2(
    om: &OProfile,
    p: &crate::dp::avx2::Avx2Profile,
    dsq: &[u8],
    sc_thresh: i16,
    dp: &mut Vec<V32>,
    out: &mut Vec<Window>,
) {
    assert!(crate::dp::avx2::available() && p.m == om.m);
    // SAFETY: AVX2 is available (checked above)
    unsafe { vit_lt_avx2(om, p, dsq, sc_thresh, dp, out) }
}

#[target_feature(enable = "avx2")]
unsafe fn vit_lt_avx2(
    om: &OProfile,
    p: &crate::dp::avx2::Avx2Profile,
    dsq: &[u8],
    sc_thresh: i16,
    dp: &mut Vec<V32>,
    out: &mut Vec<Window>,
) {
    use std::arch::x86_64::*;
    const NEG: i16 = -32768;
    // SAFETY: AVX2 is enabled; every pointer is into `dp` (3 Q vectors), `p.twv` (8 Q) or
    // `p.rwv` (Q per residue), within bounds
    unsafe {
        let ld = |v: *const V32| _mm256_load_si256(v as *const __m256i);
        // words up one lane, -32768 into lane 0
        let neg_lane0 = _mm256_setr_epi16(NEG, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
        let shift_neg = |v: __m256i| {
            let t = _mm256_permute2x128_si256::<0x08>(v, v);
            _mm256_or_si256(_mm256_alignr_epi8::<14>(v, t), neg_lane0)
        };
        let hmax = |v: __m256i| {
            let m = _mm_max_epi16(_mm256_castsi256_si128(v), _mm256_extracti128_si256::<1>(v));
            let m = _mm_max_epi16(m, _mm_srli_si128::<8>(m));
            let m = _mm_max_epi16(m, _mm_srli_si128::<4>(m));
            let m = _mm_max_epi16(m, _mm_srli_si128::<2>(m));
            _mm_cvtsi128_si32(m) as i16
        };
        let (m, l, nq) = (om.m, dsq.len(), p.qw);
        let nq8 = nqw(m);
        dp.clear();
        dp.resize(3 * nq, V32([0; 32]));
        let d = dp.as_mut_ptr() as *mut __m256i;
        let neg = _mm256_set1_epi16(NEG);
        let reset = |d: *mut __m256i| {
            for v in 0..3 * nq {
                _mm256_store_si256(d.add(v), neg);
            }
        };
        reset(d);
        let mm = |q: usize| 3 * q;
        let dd = |q: usize| 3 * q + 1;
        let ii = |q: usize| 3 * q + 2;
        let xw = &om.xw;
        let wrap = |v: i32| v as i16;
        let mut xn: i16 = om.base_w;
        let mut xb: i16 = wrap(xn as i32 + xw[xs::N][oxs::MOVE] as i32);
        let mut xj: i16 = NEG;
        let tsc0 = p.twv.as_ptr();
        let tdd = tsc0.add(7 * nq);
        let mut at_max: Vec<(usize, usize)> = Vec::new();
        for (r, &x) in dsq.iter().enumerate() {
            let rsc = p.rwv.as_ptr().add(x as usize * nq);
            let mut dcv = neg;
            let mut xev = neg;
            let mut dmaxv = neg;
            let xbv = _mm256_set1_epi16(xb);
            let mut mpv = shift_neg(_mm256_load_si256(d.add(mm(nq - 1))));
            let mut dpv = shift_neg(_mm256_load_si256(d.add(dd(nq - 1))));
            let mut ipv = shift_neg(_mm256_load_si256(d.add(ii(nq - 1))));
            for q in 0..nq {
                let t = tsc0.add(7 * q);
                let mut sv = _mm256_adds_epi16(xbv, ld(t.add(ots::BM)));
                sv = _mm256_max_epi16(sv, _mm256_adds_epi16(mpv, ld(t.add(ots::MM))));
                sv = _mm256_max_epi16(sv, _mm256_adds_epi16(ipv, ld(t.add(ots::IM))));
                sv = _mm256_max_epi16(sv, _mm256_adds_epi16(dpv, ld(t.add(ots::DM))));
                sv = _mm256_adds_epi16(sv, ld(rsc.add(q)));
                xev = _mm256_max_epi16(xev, sv);
                mpv = _mm256_load_si256(d.add(mm(q)));
                dpv = _mm256_load_si256(d.add(dd(q)));
                ipv = _mm256_load_si256(d.add(ii(q)));
                _mm256_store_si256(d.add(mm(q)), sv);
                _mm256_store_si256(d.add(dd(q)), dcv);
                dcv = _mm256_adds_epi16(sv, ld(t.add(ots::MD)));
                dmaxv = _mm256_max_epi16(dcv, dmaxv);
                let iv = _mm256_adds_epi16(mpv, ld(t.add(ots::MI)));
                let iv = _mm256_max_epi16(iv, _mm256_adds_epi16(ipv, ld(t.add(ots::II))));
                _mm256_store_si256(d.add(ii(q)), iv);
            }
            let xe = hmax(xev);
            if xe >= sc_thresh {
                // every node at the row's maximum (lane z of vector q is node q + 1 + z Q),
                // in the order of HMMER's 8-lane striping: by (k - 1) mod Q8, then k
                let xe_v = _mm256_set1_epi16(xe);
                for q in 0..nq {
                    let eq = _mm256_cmpeq_epi16(_mm256_load_si256(d.add(mm(q))), xe_v);
                    let mut bits = _mm256_movemask_epi8(eq) as u32 & 0x5555_5555;
                    while bits != 0 {
                        let k = q + 1 + bits.trailing_zeros() as usize / 2 * nq;
                        bits &= bits - 1;
                        if k <= m {
                            at_max.push(((k - 1) % nq8, k));
                        }
                    }
                }
                at_max.sort_unstable();
                for &(_, k) in &at_max {
                    out.push(Window::new((r + 1) as i64, k as i64, 1, l as i64));
                }
                at_max.clear();
                reset(d);
                continue;
            }
            xn = wrap(xn as i32 + xw[xs::N][oxs::LOOP] as i32);
            xj = wrap(
                (xj as i32 + xw[xs::J][oxs::LOOP] as i32)
                    .max(xe as i32 + xw[xs::E][oxs::LOOP] as i32),
            );
            xb = wrap(
                (xj as i32 + xw[xs::J][oxs::MOVE] as i32)
                    .max(xn as i32 + xw[xs::N][oxs::MOVE] as i32),
            );
            let dmax = hmax(dmaxv);
            if dmax as i32 + om.ddbound_w as i32 > xb as i32 {
                dcv = shift_neg(dcv);
                for q in 0..nq {
                    let v = _mm256_max_epi16(dcv, _mm256_load_si256(d.add(dd(q))));
                    _mm256_store_si256(d.add(dd(q)), v);
                    dcv = _mm256_adds_epi16(v, ld(tdd.add(q)));
                }
                loop {
                    dcv = shift_neg(dcv);
                    let mut q = 0;
                    while q < nq {
                        let cur = _mm256_load_si256(d.add(dd(q)));
                        if _mm256_movemask_epi8(_mm256_cmpgt_epi16(dcv, cur)) == 0 {
                            break;
                        }
                        let v = _mm256_max_epi16(dcv, cur);
                        _mm256_store_si256(d.add(dd(q)), v);
                        dcv = _mm256_adds_epi16(v, ld(tdd.add(q)));
                        q += 1;
                    }
                    if q < nq {
                        break;
                    }
                }
            } else {
                _mm256_store_si256(d.add(dd(0)), shift_neg(dcv));
            }
        }
    }
}

pub fn vit_longtarget_scalar(om: &OProfile, dsq: &[u8], sc_thresh: i16, out: &mut Vec<Window>) {
    const NEG: i16 = -32768;
    let m = om.m;
    let l = dsq.len();
    let xw = &om.xw;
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
    let wrap = |v: i32| v as i16;
    let mut xn: i16 = om.base_w;
    let mut xb: i16 = wrap(xn as i32 + xw[xs::N][oxs::MOVE] as i32);
    let mut xj: i16 = NEG;
    let nq = nqw(m);

    for (r, &x) in dsq.iter().enumerate() {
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
            let dcv = sv.saturating_add(t[ots::MD]);
            nd[k + 1] = dcv;
            dmax = dmax.max(dcv);
            ni[k] = mm[k]
                .saturating_add(t[ots::MI])
                .max(ii[k].saturating_add(t[ots::II]));
        }
        if xe >= sc_thresh {
            let i = r + 1;
            for q in 0..nq {
                let mut k = q + 1;
                while k <= m {
                    if nm[k] == xe {
                        out.push(Window::new(i as i64, k as i64, 1, l as i64));
                    }
                    k += nq;
                }
            }
            mm.fill(NEG);
            ii.fill(NEG);
            dd.fill(NEG);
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
}

/// `p7_pli_ExtendAndMergeWindows` for windows on one strand of one sequence block: widen each
/// window by the model's expected prefix and suffix around its seed, then merge neighbours
/// that overlap by more than `pct` of the shorter.
pub fn extend_and_merge(list: &mut Vec<Window>, sd: &ScoreData, max_length: usize, pct: f32) {
    if list.is_empty() {
        return;
    }
    let ml = max_length as i32 as f64;
    for w in list.iter_mut() {
        // the seed's first model position, k - length + 1, in int
        let kstart = (w.k as i32).wrapping_sub(w.length as i32).wrapping_add(1) as usize;
        let s = w.n as f64 - ml * (0.1 + sd.prefix[kstart] as f64);
        let s = if 1.0 > s { 1.0 } else { s };
        let e = (w.n + w.length) as f64 + ml * (0.1 + sd.suffix[w.k as usize] as f64);
        let e = if (w.target_len as f64) < e {
            w.target_len as f64
        } else {
            e
        };
        let (s, e) = (s as i64, e as i64);
        w.length = (e - s + 1) as i32 as i64;
        w.n = s;
    }
    let mut cnt = 0;
    for i in 1..list.len() {
        let (prev, curr) = (list[cnt], list[i]);
        let ws = prev.n.max(curr.n);
        let we = (prev.n + prev.length - 1).min(curr.n + curr.length - 1);
        let wl = (we - ws + 1) as i32;
        if ftz(wl as f32 / prev.length.min(curr.length) as i32 as f32) > pct {
            let s = prev.n.min(curr.n);
            let e = (prev.n + prev.length - 1).max(curr.n + curr.length - 1);
            list[cnt].n = s;
            list[cnt].length = (e - s + 1) as i32 as i64;
        } else {
            cnt += 1;
            list[cnt] = list[i];
        }
    }
    list.truncate(cnt + 1);
}

/// `p7_pli_postSSV_LongTarget`'s split of windows longer than 80 kb, for numeric stability in
/// Forward: the first 80 kb stay in place and the rest follow at the end of the list, as
/// 80 kb pieces overlapping by min(40 kb, max_length).
pub fn split_long(list: &mut Vec<Window>, max_length: usize) {
    const MAXW: u32 = 80_000;
    let overlap = 40_000.min(max_length as i32) as u32;
    let mut i = 0;
    while i < list.len() {
        if list[i].length > MAXW as i64 {
            let mut new_n = list[i].n as u64;
            let mut new_len = list[i].length as u32;
            list[i].length = MAXW as i64;
            loop {
                let shift = MAXW - overlap;
                new_n += shift as u64;
                new_len -= shift;
                list.push(Window::new(
                    new_n as i64,
                    0,
                    MAXW.min(new_len) as i64,
                    new_len as i64,
                ));
                if new_len <= MAXW {
                    break;
                }
            }
        }
        i += 1;
    }
}
