//! AVX2 versions of the integer filters, striped 32 bytes or 16 words wide.
//!
//! The integer filters' scores don't depend on the vector width (see [`crate::dp`]), so these
//! use their own layouts, twice HMMER's SSE width, built from the node-order scores of an
//! [`OProfile`]. Node `k` (1-based) sits in vector `q = (k-1) % Q`, lane `z = (k-1) / Q`;
//! lanes past M are padding that can't contribute (cost 255, score -32768).
//!
//! SSV follows Bjarne Knudsen's scheme in `ssvfilter.c`: bands of up to 14 striped vectors are
//! held in registers while the whole sequence streams past, one band at a time.

use std::arch::x86_64::*;

use crate::dp::FilterScore;
use crate::dp::msv::{byte_score, ssv_applies, ssv_finish};
use crate::oprofile::{OProfile, ots, oxs};
use crate::profile::xs;

/// One 32-byte vector, aligned for loads.
#[derive(Clone, Copy)]
#[repr(C, align(32))]
pub struct V32(pub [u8; 32]);

/// Registers per SSV band (HMMER's `MAX_BANDS` is 14; one register goes to a second running
/// maximum here, so that the max chain isn't the bottleneck on CPUs with four vector pipes).
const MAX_BANDS: usize = 13;

/// Vectors per row for 32 byte lanes.
fn nq32(m: usize) -> usize {
    2.max((m.max(1) - 1) / 32 + 1)
}
/// Vectors per row for 16 word lanes.
fn nq16(m: usize) -> usize {
    2.max((m.max(1) - 1) / 16 + 1)
}

/// A model's scores in the AVX2 layouts.
#[derive(Clone)]
pub struct Avx2Profile {
    pub m: usize,
    /// Byte vectors per row.
    pub qb: usize,
    /// SSV scores `[x][q]`, `qb + MAX_BANDS - 1` vectors per code (the tail wraps around).
    pub sbv: Vec<V32>,
    /// MSV costs `[x][q]`, `qb` vectors per code.
    pub rbv: Vec<V32>,
    /// Word vectors per row.
    pub qw: usize,
    /// Viterbi match scores `[x][q]`.
    pub rwv: Vec<V32>,
    /// Viterbi transitions: per q the seven vectors BM MM IM DM MD MI II, then `qw` DD vectors.
    pub twv: Vec<V32>,
}

impl Avx2Profile {
    pub fn new(om: &OProfile) -> Avx2Profile {
        let m = om.m;
        let kp = om.abc.kp();
        let (qb, qw) = (nq32(m), nq16(m));
        let sb_stride = qb + MAX_BANDS - 1;
        let mut sbv = vec![V32([0; 32]); kp * sb_stride];
        let mut rbv = vec![V32([0; 32]); kp * qb];
        for x in 0..kp {
            for q in 0..qb {
                for z in 0..32 {
                    let k = q + 1 + z * qb;
                    // padding: cost 255, whose SSV score byte is ((127+bias) -sat 255) ^ 127
                    let (r, s) = if k <= m {
                        (om.rb(k, x), om.sb(k, x))
                    } else {
                        (255, 127)
                    };
                    rbv[x * qb + q].0[z] = r;
                    sbv[x * sb_stride + q].0[z] = s;
                }
            }
            for q in qb..sb_stride {
                sbv[x * sb_stride + q] = sbv[x * sb_stride + q % qb];
            }
        }
        let words = |f: &dyn Fn(usize) -> i16| -> V32 {
            let mut v = V32([0; 32]);
            for z in 0..16 {
                v.0[2 * z..2 * z + 2].copy_from_slice(&f(z).to_le_bytes());
            }
            v
        };
        let mut rwv = Vec::with_capacity(kp * qw);
        for x in 0..kp {
            for q in 0..qw {
                rwv.push(words(&|z| {
                    let k = q + 1 + z * qw;
                    if k <= m { om.rw(k, x) } else { -32768 }
                }));
            }
        }
        let mut twv = Vec::with_capacity(8 * qw);
        for q in 0..qw {
            for t in 0..7 {
                twv.push(words(&|z| {
                    let k = q + 1 + z * qw;
                    if k <= m { om.tw(k, t) } else { -32768 }
                }));
            }
        }
        for q in 0..qw {
            twv.push(words(&|z| {
                let k = q + 1 + z * qw;
                if k <= m { om.tw(k, ots::DD) } else { -32768 }
            }));
        }
        Avx2Profile {
            m,
            qb,
            sbv,
            rbv,
            qw,
            rwv,
            twv,
        }
    }
}

/// Is AVX2 available on this CPU?
pub fn available() -> bool {
    is_x86_feature_detected!("avx2")
}

#[inline(always)]
unsafe fn ld(p: *const V32) -> __m256i {
    unsafe { _mm256_load_si256(p as *const __m256i) }
}

/// Shift a whole 256-bit vector up by `N` bytes (toward higher lanes), zeros entering.
#[inline(always)]
unsafe fn shl_bytes<const N: i32>(v: __m256i) -> __m256i {
    unsafe {
        let t = _mm256_permute2x128_si256::<0x08>(v, v); // lo = 0, hi = v.lo
        _mm256_alignr_epi8::<N>(v, t)
    }
}

/// Shift words up one lane, -32768 entering lane 0 (`slli_si128(v, 2) | negInfv`).
#[inline(always)]
unsafe fn shift_neg(v: __m256i, neg_lane0: __m256i) -> __m256i {
    unsafe { _mm256_or_si256(shl_bytes::<14>(v), neg_lane0) }
}

#[inline(always)]
unsafe fn hmax_epu8(v: __m256i) -> u8 {
    unsafe {
        let m = _mm_max_epu8(_mm256_castsi256_si128(v), _mm256_extracti128_si256::<1>(v));
        let m = _mm_max_epu8(m, _mm_srli_si128::<8>(m));
        let m = _mm_max_epu8(m, _mm_srli_si128::<4>(m));
        let m = _mm_max_epu8(m, _mm_srli_si128::<2>(m));
        let m = _mm_max_epu8(m, _mm_srli_si128::<1>(m));
        _mm_cvtsi128_si32(m) as u8
    }
}

#[inline(always)]
unsafe fn hmax_epi16(v: __m256i) -> i16 {
    unsafe {
        let m = _mm_max_epi16(_mm256_castsi256_si128(v), _mm256_extracti128_si256::<1>(v));
        let m = _mm_max_epi16(m, _mm_srli_si128::<8>(m));
        let m = _mm_max_epi16(m, _mm_srli_si128::<4>(m));
        let m = _mm_max_epi16(m, _mm_srli_si128::<2>(m));
        _mm_cvtsi128_si32(m) as i16
    }
}

// ---- SSV ----

/// One band of diagonal registers starting at vector `q`, streamed over the whole sequence
/// (`calc_band_W`). Each width is its own function with every register index a constant, as
/// HMMER's macros make them, so the band stays in registers.
macro_rules! ssv_band {
    ($name:ident, $w:literal, [$($r:literal)*], [$($e:literal)*], [$($o:literal)*]) => {
        #[target_feature(enable = "avx2")]
        unsafe fn $name(dsq: &[u8], p: &Avx2Profile, q: usize, xev: __m256i) -> __m256i {
            unsafe {
                const W: usize = $w;
                let nq = p.qb;
                let stride = nq + MAX_BANDS - 1;
                let base = p.sbv.as_ptr();
                let begin = _mm256_set1_epi8(-128);
                let l = dsq.len();
                let mut sv = [begin; W];
                // two running maxima, for even and odd registers
                #[allow(unused_mut)] // width 1 has no odd register
                let (mut xa, mut xb) = (xev, begin);
                let res = |i: usize| *dsq.get_unchecked(i) as usize;

                // all W registers take their next diagonal step
                macro_rules! step {
                    ($rsc:expr) => {{
                        let rsc = $rsc;
                        $(
                            sv[$e] = _mm256_subs_epi8(sv[$e], ld(rsc.add($e)));
                            xa = _mm256_max_epu8(xa, sv[$e]);
                        )*
                        $(
                            sv[$o] = _mm256_subs_epi8(sv[$o], ld(rsc.add($o)));
                            xb = _mm256_max_epu8(xb, sv[$o]);
                        )*
                    }};
                }
                // W steps as the registers wrap past the last vector, last register first
                macro_rules! convert {
                    ($i:ident, $check:expr) => {{
                        'conv: {
                            $(
                                if $check && $i >= l {
                                    break 'conv;
                                }
                                step!(base.add(res($i) * stride + nq - 1 - $r));
                                sv[$r] = _mm256_or_si256(shl_bytes::<15>(sv[$r]), begin);
                                $i += 1;
                            )*
                        }
                    }};
                }

                let mut i = 0;
                while i < l && i + q + W < nq {
                    step!(base.add(res(i) * stride + i + q));
                    i += 1;
                }
                let mut i = nq - q - W;
                convert!(i, true);
                let _ = i;

                let mut i2 = nq - q;
                while i2 + nq < l {
                    for i in 0..nq - W {
                        step!(base.add(res(i2 + i) * stride + i));
                    }
                    let mut i = i2 + nq - W;
                    convert!(i, false);
                    let _ = i;
                    i2 += nq;
                }
                let mut i = 0;
                while i2 + i < l && i < nq - W {
                    step!(base.add(res(i2 + i) * stride + i));
                    i += 1;
                }
                let mut i = i + i2;
                convert!(i, true);
                let _ = i;
                let _ = sv;
                _mm256_max_epu8(xa, xb)
            }
        }
    };
}

ssv_band!(ssv_band_1, 1, [0], [0], []);
ssv_band!(ssv_band_2, 2, [1 0], [0], [1]);
ssv_band!(ssv_band_3, 3, [2 1 0], [0 2], [1]);
ssv_band!(ssv_band_4, 4, [3 2 1 0], [0 2], [1 3]);
ssv_band!(ssv_band_5, 5, [4 3 2 1 0], [0 2 4], [1 3]);
ssv_band!(ssv_band_6, 6, [5 4 3 2 1 0], [0 2 4], [1 3 5]);
ssv_band!(ssv_band_7, 7, [6 5 4 3 2 1 0], [0 2 4 6], [1 3 5]);
ssv_band!(ssv_band_8, 8, [7 6 5 4 3 2 1 0], [0 2 4 6], [1 3 5 7]);
ssv_band!(ssv_band_9, 9, [8 7 6 5 4 3 2 1 0], [0 2 4 6 8], [1 3 5 7]);
ssv_band!(ssv_band_10, 10, [9 8 7 6 5 4 3 2 1 0], [0 2 4 6 8], [1 3 5 7 9]);
ssv_band!(ssv_band_11, 11, [10 9 8 7 6 5 4 3 2 1 0], [0 2 4 6 8 10], [1 3 5 7 9]);
ssv_band!(ssv_band_12, 12, [11 10 9 8 7 6 5 4 3 2 1 0], [0 2 4 6 8 10], [1 3 5 7 9 11]);
ssv_band!(ssv_band_13, 13, [12 11 10 9 8 7 6 5 4 3 2 1 0], [0 2 4 6 8 10 12], [1 3 5 7 9 11]);

#[target_feature(enable = "avx2")]
unsafe fn ssv_xe_avx2(p: &Avx2Profile, dsq: &[u8]) -> u16 {
    unsafe {
        let nq = p.qb;
        let begin = _mm256_set1_epi8(-128);
        let mut xev = begin;
        let bands = nq.div_ceil(MAX_BANDS);
        let mut last_q = 0;
        for b in 0..bands {
            let q = nq * (b + 1) / bands;
            xev = match q - last_q {
                1 => ssv_band_1(dsq, p, last_q, xev),
                2 => ssv_band_2(dsq, p, last_q, xev),
                3 => ssv_band_3(dsq, p, last_q, xev),
                4 => ssv_band_4(dsq, p, last_q, xev),
                5 => ssv_band_5(dsq, p, last_q, xev),
                6 => ssv_band_6(dsq, p, last_q, xev),
                7 => ssv_band_7(dsq, p, last_q, xev),
                8 => ssv_band_8(dsq, p, last_q, xev),
                9 => ssv_band_9(dsq, p, last_q, xev),
                10 => ssv_band_10(dsq, p, last_q, xev),
                11 => ssv_band_11(dsq, p, last_q, xev),
                12 => ssv_band_12(dsq, p, last_q, xev),
                13 => ssv_band_13(dsq, p, last_q, xev),
                w => unreachable!("band width {w}"),
            };
            last_q = q;
        }
        hmax_epu8(xev) as u16
    }
}

/// `p7_SSVFilter`, AVX2. Call only when [`available`].
pub fn ssv_filter(om: &OProfile, p: &Avx2Profile, dsq: &[u8]) -> FilterScore {
    if !ssv_applies(om) {
        return FilterScore::Undecided;
    }
    // SAFETY: the caller checked AVX2
    ssv_finish(om, unsafe { ssv_xe_avx2(p, dsq) })
}

// ---- MSV ----

/// The full MSV filter, AVX2 (row-by-row striped DP). `dp` is scratch, `qb` vectors.
#[target_feature(enable = "avx2")]
unsafe fn msv_full_avx2(
    om: &OProfile,
    p: &Avx2Profile,
    dsq: &[u8],
    dp: &mut Vec<V32>,
) -> FilterScore {
    unsafe {
        let nq = p.qb;
        dp.clear();
        dp.resize(nq, V32([0; 32]));
        let dpp = dp.as_mut_ptr() as *mut __m256i;
        let biasv = _mm256_set1_epi8(om.bias_b as i8);
        let ceiling = _mm256_set1_epi8(-1);
        let (base, tec) = (om.base_b, om.tec_b);
        let tjbm = om.tjb_b.wrapping_add(om.tbm_b);
        let mut xj: u8 = 0;
        let mut xb = base.saturating_sub(tjbm);
        for &x in dsq {
            let rsc = p.rbv.as_ptr().add(x as usize * nq);
            let xbv = _mm256_set1_epi8(xb as i8);
            let mut xev = _mm256_setzero_si256();
            let mut mpv = shl_bytes::<15>(_mm256_load_si256(dpp.add(nq - 1)));
            for q in 0..nq {
                let mut sv = _mm256_max_epu8(mpv, xbv);
                sv = _mm256_adds_epu8(sv, biasv);
                sv = _mm256_subs_epu8(sv, ld(rsc.add(q)));
                xev = _mm256_max_epu8(xev, sv);
                mpv = _mm256_load_si256(dpp.add(q));
                _mm256_store_si256(dpp.add(q), sv);
            }
            let over = _mm256_cmpeq_epi8(_mm256_adds_epu8(xev, biasv), ceiling);
            if _mm256_movemask_epi8(over) != 0 {
                return FilterScore::Overflow;
            }
            let xe = hmax_epu8(xev).saturating_sub(tec);
            xj = xj.max(xe);
            xb = base.max(xj).saturating_sub(tjbm);
        }
        FilterScore::Score(byte_score(om, xj as i32))
    }
}

/// The full MSV filter, AVX2, without SSV first. Call only when [`available`].
pub fn msv_full(om: &OProfile, p: &Avx2Profile, dsq: &[u8], dp: &mut Vec<V32>) -> FilterScore {
    // SAFETY: the caller checked AVX2
    unsafe { msv_full_avx2(om, p, dsq, dp) }
}

/// `p7_MSVFilter`, AVX2: SSV, then the full filter if SSV can't decide. Call only when
/// [`available`].
pub fn msv_filter(om: &OProfile, p: &Avx2Profile, dsq: &[u8], dp: &mut Vec<V32>) -> FilterScore {
    match ssv_filter(om, p, dsq) {
        // SAFETY: the caller checked AVX2
        FilterScore::Undecided => unsafe { msv_full_avx2(om, p, dsq, dp) },
        r => r,
    }
}

// ---- Viterbi filter ----

/// `p7_ViterbiFilter`, AVX2. `dp` is scratch (3 vectors of M, D, I per q). Call only when
/// [`available`].
pub fn vit_filter(om: &OProfile, p: &Avx2Profile, dsq: &[u8], dp: &mut Vec<V32>) -> FilterScore {
    // SAFETY: the caller checked AVX2
    unsafe { vit_avx2(om, p, dsq, dp) }
}

#[target_feature(enable = "avx2")]
unsafe fn vit_avx2(om: &OProfile, p: &Avx2Profile, dsq: &[u8], dp: &mut Vec<V32>) -> FilterScore {
    unsafe {
        const NEG: i16 = -32768;
        let nq = p.qw;
        dp.clear();
        dp.resize(3 * nq, V32([0; 32]));
        let d = dp.as_mut_ptr() as *mut __m256i;
        let neg = _mm256_set1_epi16(NEG);
        for v in 0..3 * nq {
            _mm256_store_si256(d.add(v), neg);
        }
        let mm = |q: usize| 3 * q;
        let dd = |q: usize| 3 * q + 1;
        let ii = |q: usize| 3 * q + 2;
        // -32768 in lane 0 only, OR'ed in after a shift
        let neg_lane0 = _mm256_setr_epi16(NEG, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
        let xw = &om.xw;
        let wrap = |v: i32| v as i16;
        let mut xn: i16 = om.base_w;
        let mut xb: i16 = wrap(xn as i32 + xw[xs::N][oxs::MOVE] as i32);
        let mut xj: i16 = NEG;
        let mut xc: i16 = NEG;
        let tsc0 = p.twv.as_ptr();
        let tdd = tsc0.add(7 * nq);
        for &x in dsq {
            let rsc = p.rwv.as_ptr().add(x as usize * nq);
            let mut dcv = neg;
            let mut xev = neg;
            let mut dmaxv = neg;
            let xbv = _mm256_set1_epi16(xb);
            let mut mpv = shift_neg(_mm256_load_si256(d.add(mm(nq - 1))), neg_lane0);
            let mut dpv = shift_neg(_mm256_load_si256(d.add(dd(nq - 1))), neg_lane0);
            let mut ipv = shift_neg(_mm256_load_si256(d.add(ii(nq - 1))), neg_lane0);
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
            let xe = hmax_epi16(xev);
            if xe == i16::MAX {
                return FilterScore::Overflow;
            }
            xn = wrap(xn as i32 + xw[xs::N][oxs::LOOP] as i32);
            xc = wrap(
                (xc as i32 + xw[xs::C][oxs::LOOP] as i32)
                    .max(xe as i32 + xw[xs::E][oxs::MOVE] as i32),
            );
            xj = wrap(
                (xj as i32 + xw[xs::J][oxs::LOOP] as i32)
                    .max(xe as i32 + xw[xs::E][oxs::LOOP] as i32),
            );
            xb = wrap(
                (xj as i32 + xw[xs::J][oxs::MOVE] as i32)
                    .max(xn as i32 + xw[xs::N][oxs::MOVE] as i32),
            );
            let dmax = hmax_epi16(dmaxv);
            if dmax as i32 + om.ddbound_w as i32 > xb as i32 {
                // at least one full D->D pass, then more while crossing a segment boundary helps
                dcv = shift_neg(dcv, neg_lane0);
                for q in 0..nq {
                    let v = _mm256_max_epi16(dcv, _mm256_load_si256(d.add(dd(q))));
                    _mm256_store_si256(d.add(dd(q)), v);
                    dcv = _mm256_adds_epi16(v, ld(tdd.add(q)));
                }
                loop {
                    dcv = shift_neg(dcv, neg_lane0);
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
                _mm256_store_si256(d.add(dd(0)), shift_neg(dcv, neg_lane0));
            }
        }
        if xc > NEG {
            let sc = xc as f32 + xw[xs::C][oxs::MOVE] as f32 - om.base_w as f32;
            let sc = sc / om.scale_w;
            FilterScore::Score((sc as f64 - 3.0) as f32)
        } else {
            FilterScore::Score(f32::NEG_INFINITY)
        }
    }
}
