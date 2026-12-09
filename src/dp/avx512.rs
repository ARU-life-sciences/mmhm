//! `p7_SSVFilter` with AVX-512BW: the AVX2 band scan ([`super::avx2`]) on 64 byte lanes.
//!
//! SSV's result is the largest score over every diagonal, which doesn't depend on how the
//! model is striped, so the 64-lane scan gives the AVX2 and node-order results exactly. MSV
//! (when SSV can't decide) and the Viterbi filter stay on AVX2.
//!
//! Off unless `MMHM_AVX512=1`: on the farm's Xeon Gold 6226R (Cascade Lake) it is slower
//! than AVX2 (Pfam-A x 200 proteins, one thread: 66.4 s against 60.7 s; 10 Dfam TE models:
//! 88.7 s against 79.9 s). A Pfam-sized row is 4 vectors of 64 instead of 7 of 32, but
//! 512-bit integer work issues on two ports instead of three and lowers the clock, so the
//! narrower rows gain nothing. CPUs with full-rate 512-bit units may differ.

use std::arch::x86_64::*;

use crate::dp::FilterScore;
use crate::dp::msv::{ssv_applies, ssv_finish};
use crate::dp::ssvlt::A64;
use crate::oprofile::OProfile;

/// Registers per band, as on AVX2 (AVX-512 has twice the registers, but with 64 lanes a band
/// of 13 already covers models up to 832 nodes in one pass).
const MAX_BANDS: usize = 13;

/// Vectors per row for 64 byte lanes.
fn nq64(m: usize) -> usize {
    2.max((m.max(1) - 1) / 64 + 1)
}

/// A model's SSV scores striped over 64 byte lanes.
#[derive(Clone)]
pub struct Avx512Ssv {
    pub m: usize,
    /// Byte vectors per row.
    pub qb: usize,
    /// SSV scores `[x][q]`, `qb + MAX_BANDS - 1` vectors per code (the tail wraps around).
    pub sbv: Vec<A64>,
}

impl Avx512Ssv {
    pub fn new(om: &OProfile) -> Avx512Ssv {
        let m = om.m;
        let kp = om.abc.kp();
        let qb = nq64(m);
        let stride = qb + MAX_BANDS - 1;
        let mut sbv = vec![A64([0; 64]); kp * stride];
        for x in 0..kp {
            for q in 0..qb {
                for (z, b) in sbv[x * stride + q].0.iter_mut().enumerate() {
                    let k = q + 1 + z * qb;
                    // padding: cost 255, whose SSV score byte is ((127+bias) -sat 255) ^ 127
                    *b = if k <= m { om.sb(k, x) } else { 127 };
                }
            }
            for q in qb..stride {
                sbv[x * stride + q] = sbv[x * stride + q % qb];
            }
        }
        Avx512Ssv { m, qb, sbv }
    }
}

/// Does this CPU have AVX-512F and BW?
pub fn available() -> bool {
    crate::dp::ssvlt::avx512_available()
}

/// Whether [`Filters`](super::Filters) uses this SSV: the CPU has it and `MMHM_AVX512` is set.
pub fn wanted() -> bool {
    available() && std::env::var_os("MMHM_AVX512").is_some()
}

#[inline(always)]
unsafe fn ld(p: *const A64) -> __m512i {
    unsafe { _mm512_load_si512(p as *const __m512i) }
}

/// Shift a whole 512-bit vector up one byte, zero entering.
#[inline(always)]
unsafe fn shl1(v: __m512i) -> __m512i {
    unsafe {
        let t = _mm512_alignr_epi64::<6>(v, _mm512_setzero_si512());
        _mm512_alignr_epi8::<15>(v, t)
    }
}

#[inline(always)]
unsafe fn hmax_epu8(v: __m512i) -> u8 {
    unsafe {
        let a = _mm512_castsi512_si256(v);
        let b = _mm512_extracti64x4_epi64::<1>(v);
        let m = _mm256_max_epu8(a, b);
        let m = _mm_max_epu8(_mm256_castsi256_si128(m), _mm256_extracti128_si256::<1>(m));
        let m = _mm_max_epu8(m, _mm_srli_si128::<8>(m));
        let m = _mm_max_epu8(m, _mm_srli_si128::<4>(m));
        let m = _mm_max_epu8(m, _mm_srli_si128::<2>(m));
        let m = _mm_max_epu8(m, _mm_srli_si128::<1>(m));
        _mm_cvtsi128_si32(m) as u8
    }
}

/// One band of diagonal registers starting at vector `q`, streamed over the whole sequence
/// (`calc_band_W`), as [`super::avx2`]'s.
macro_rules! ssv_band {
    ($name:ident, $w:literal, [$($r:literal)*], [$($e:literal)*], [$($o:literal)*]) => {
        #[target_feature(enable = "avx512f,avx512bw")]
        unsafe fn $name(dsq: &[u8], p: &Avx512Ssv, q: usize, xev: __m512i) -> __m512i {
            unsafe {
                const W: usize = $w;
                let nq = p.qb;
                let stride = nq + MAX_BANDS - 1;
                let base = p.sbv.as_ptr();
                let begin = _mm512_set1_epi8(-128);
                let l = dsq.len();
                let mut sv = [begin; W];
                #[allow(unused_mut)] // width 1 has no odd register
                let (mut xa, mut xb) = (xev, begin);
                let res = |i: usize| *dsq.get_unchecked(i) as usize;

                macro_rules! step {
                    ($rsc:expr) => {{
                        let rsc = $rsc;
                        $(
                            sv[$e] = _mm512_subs_epi8(sv[$e], ld(rsc.add($e)));
                            xa = _mm512_max_epu8(xa, sv[$e]);
                        )*
                        $(
                            sv[$o] = _mm512_subs_epi8(sv[$o], ld(rsc.add($o)));
                            xb = _mm512_max_epu8(xb, sv[$o]);
                        )*
                    }};
                }
                macro_rules! convert {
                    ($i:ident, $check:expr) => {{
                        'conv: {
                            $(
                                if $check && $i >= l {
                                    break 'conv;
                                }
                                step!(base.add(res($i) * stride + nq - 1 - $r));
                                sv[$r] = _mm512_or_si512(shl1(sv[$r]), begin);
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
                _mm512_max_epu8(xa, xb)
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

#[target_feature(enable = "avx512f,avx512bw")]
unsafe fn ssv_xe(p: &Avx512Ssv, dsq: &[u8]) -> u16 {
    unsafe {
        let nq = p.qb;
        let mut xev = _mm512_set1_epi8(-128);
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

/// `p7_SSVFilter`, AVX-512BW. Panics unless [`available`].
pub fn ssv_filter(om: &OProfile, p: &Avx512Ssv, dsq: &[u8]) -> FilterScore {
    if !ssv_applies(om) {
        return FilterScore::Undecided;
    }
    assert!(crate::dp::ssvlt::avx512_available(), "no AVX-512BW");
    // SAFETY: checked just above
    ssv_finish(om, unsafe { ssv_xe(p, dsq) })
}
