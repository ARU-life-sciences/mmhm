//! A 4-lane float vector with HMMER's arithmetic: SSE single precision under FTZ/DAZ.
//!
//! HMMER's Forward/Backward run on `__m128` with flush-to-zero and denormals-are-zero set, so
//! their sums can only be reproduced lane for lane in the same order. On x86_64 [`F4`] is an
//! `__m128` driven by the same SSE instructions, with every product flushed explicitly (Rust
//! leaves MXCSR alone); on aarch64 a NEON `float32x4_t` with each SSE instruction's result
//! reproduced exactly (`max` is SSE's `a > b ? a : b`, not NEON's `fmax`); elsewhere it is four
//! floats with the same rules.
//!
//! Only products need flushing: these algorithms add non-negative values, and a sum of two
//! non-negative normal (or zero) floats is never subnormal.

#[cfg(x86simd)]
mod imp {
    use std::arch::x86_64::*;

    #[derive(Clone, Copy, Debug)]
    #[repr(transparent)]
    pub struct F4(__m128);

    // SAFETY (all blocks below): SSE and SSE2 are part of the x86_64 baseline.
    impl F4 {
        #[inline(always)]
        pub fn zero() -> F4 {
            F4(unsafe { _mm_setzero_ps() })
        }
        #[inline(always)]
        pub fn splat(v: f32) -> F4 {
            F4(unsafe { _mm_set1_ps(v) })
        }
        #[inline(always)]
        pub fn from_array(a: [f32; 4]) -> F4 {
            F4(unsafe { _mm_loadu_ps(a.as_ptr()) })
        }
        #[inline(always)]
        pub fn to_array(self) -> [f32; 4] {
            let mut a = [0f32; 4];
            unsafe { _mm_storeu_ps(a.as_mut_ptr(), self.0) };
            a
        }
        /// The `__m128` inside.
        #[inline(always)]
        pub fn raw(self) -> __m128 {
            self.0
        }
        #[inline(always)]
        pub fn from_raw(v: __m128) -> F4 {
            F4(v)
        }
        /// Product, flushed to zero where subnormal.
        #[inline(always)]
        pub fn mul_ftz(self, o: F4) -> F4 {
            unsafe {
                let r = _mm_mul_ps(self.0, o.0);
                let abs = _mm_castsi128_ps(_mm_set1_epi32(0x7fff_ffff));
                let tiny = _mm_cmplt_ps(_mm_and_ps(r, abs), _mm_set1_ps(f32::MIN_POSITIVE));
                F4(_mm_andnot_ps(tiny, r))
            }
        }
        /// Product of non-negative values, flushed to zero where subnormal. One instruction
        /// cheaper than [`mul_ftz`](Self::mul_ftz), and wrong for negative products (they
        /// become zero); NaN and infinity pass through.
        #[inline(always)]
        pub fn mul_ftz_nn(self, o: F4) -> F4 {
            unsafe {
                let r = _mm_mul_ps(self.0, o.0);
                let tiny = _mm_cmplt_ps(r, _mm_set1_ps(f32::MIN_POSITIVE));
                F4(_mm_andnot_ps(tiny, r))
            }
        }
        /// Plain product, not flushed: only where the product is known to be +0 or normal,
        /// when it is the flushed one.
        #[inline(always)]
        pub fn mul_plain(self, o: F4) -> F4 {
            F4(unsafe { _mm_mul_ps(self.0, o.0) })
        }
        /// Per lane `self > o`, as an all-ones mask.
        #[inline(always)]
        pub fn gt_mask(self, o: F4) -> F4 {
            F4(unsafe { _mm_cmpgt_ps(self.0, o.0) })
        }
        /// Bitwise or (of masks).
        #[inline(always)]
        pub fn or(self, o: F4) -> F4 {
            F4(unsafe { _mm_or_ps(self.0, o.0) })
        }
        /// Any lane's sign bit set (a mask lane true)?
        #[inline(always)]
        pub fn any_mask(self) -> bool {
            unsafe { _mm_movemask_ps(self.0) != 0 }
        }
        /// `self` with the lanes below `t` set to +0 (NaN lanes kept): the flush of
        /// [`mul_ftz_nn`](Self::mul_ftz_nn) at another threshold.
        #[inline(always)]
        pub fn zero_below(self, t: F4) -> F4 {
            F4(unsafe { _mm_andnot_ps(_mm_cmplt_ps(self.0, t.0), self.0) })
        }
        /// Are all four lanes +0 (all bits clear)?
        #[inline(always)]
        pub fn is_zero(self) -> bool {
            unsafe {
                let z = _mm_cmpeq_epi32(_mm_castps_si128(self.0), _mm_setzero_si128());
                _mm_movemask_epi8(z) == 0xffff
            }
        }
        /// Sum (of non-negative values: never subnormal).
        #[inline(always)]
        pub fn plus(self, o: F4) -> F4 {
            F4(unsafe { _mm_add_ps(self.0, o.0) })
        }
        /// `esl_sse_rightshiftz_float`: lanes move up one, zero enters lane 0.
        #[inline(always)]
        pub fn shift_in_zero(self) -> F4 {
            F4(unsafe { _mm_castsi128_ps(_mm_slli_si128(_mm_castps_si128(self.0), 4)) })
        }
        /// HMMER's left shift (`_mm_move_ss` with zero, then rotate): lanes move down one,
        /// zero enters lane 3.
        #[inline(always)]
        pub fn shift_out_zero(self) -> F4 {
            F4(unsafe { _mm_castsi128_ps(_mm_srli_si128(_mm_castps_si128(self.0), 4)) })
        }
        /// Any lane of `self` greater than the same lane of `o`?
        #[inline(always)]
        pub fn any_gt(self, o: F4) -> bool {
            unsafe { _mm_movemask_ps(_mm_cmpgt_ps(self.0, o.0)) != 0 }
        }
        /// `_mm_max_ps(self, o)`: per lane `self > o ? self : o`.
        #[inline(always)]
        pub fn max(self, o: F4) -> F4 {
            F4(unsafe { _mm_max_ps(self.0, o.0) })
        }
        /// `_mm_and_ps(_mm_cmpgt_ps(self, 0), v)`: `v` where `self > 0`, else +0.0.
        #[inline(always)]
        pub fn gt0_and(self, v: F4) -> F4 {
            F4(unsafe { _mm_and_ps(_mm_cmpgt_ps(self.0, _mm_setzero_ps()), v.0) })
        }
        /// `esl_sse_rightshift_ps(self, fill)`: lanes move up one, `fill`'s lane 0 enters lane 0.
        #[inline(always)]
        pub fn shift_in(self, fill: F4) -> F4 {
            F4(unsafe { _mm_move_ss(_mm_shuffle_ps(self.0, self.0, 0b10_01_00_00), fill.0) })
        }
        /// `esl_sse_hmax_ps`.
        #[inline(always)]
        pub fn hmax(self) -> f32 {
            unsafe {
                let v = _mm_max_ps(self.0, _mm_shuffle_ps(self.0, self.0, 0b00_11_10_01));
                let v = _mm_max_ps(v, _mm_shuffle_ps(v, v, 0b01_00_11_10));
                _mm_cvtss_f32(v)
            }
        }
        /// HMMER's horizontal sum: `(a0 + a1) + (a2 + a3)`.
        #[inline(always)]
        pub fn hsum(self) -> f32 {
            unsafe {
                let v = _mm_add_ps(self.0, _mm_shuffle_ps(self.0, self.0, 0b00_11_10_01));
                let v = _mm_add_ps(v, _mm_shuffle_ps(v, v, 0b01_00_11_10));
                _mm_cvtss_f32(v)
            }
        }
    }
}

#[cfg(all(not(x86simd), target_arch = "aarch64"))]
mod imp {
    use std::arch::aarch64::*;

    #[derive(Clone, Copy, Debug)]
    #[repr(transparent)]
    pub struct F4(float32x4_t);

    // SAFETY (every `unsafe` block below): NEON is mandatory on aarch64, and these intrinsics
    // don't touch memory; the transmutes are between 16-byte plain-data types.
    #[inline(always)]
    fn bits(v: float32x4_t) -> uint32x4_t {
        unsafe { vreinterpretq_u32_f32(v) }
    }
    #[inline(always)]
    fn float(v: uint32x4_t) -> float32x4_t {
        unsafe { vreinterpretq_f32_u32(v) }
    }
    /// SSE's `maxps`: `a > b ? a : b` in each lane (so `b` when either is NaN, and for ±0).
    #[inline(always)]
    fn sse_max(a: float32x4_t, b: float32x4_t) -> float32x4_t {
        unsafe { vbslq_f32(vcgtq_f32(a, b), a, b) }
    }

    impl F4 {
        #[inline(always)]
        pub fn zero() -> F4 {
            F4(unsafe { vdupq_n_f32(0.0) })
        }
        #[inline(always)]
        pub fn splat(v: f32) -> F4 {
            F4(unsafe { vdupq_n_f32(v) })
        }
        #[inline(always)]
        pub fn from_array(a: [f32; 4]) -> F4 {
            F4(unsafe { std::mem::transmute::<[f32; 4], float32x4_t>(a) })
        }
        #[inline(always)]
        pub fn to_array(self) -> [f32; 4] {
            unsafe { std::mem::transmute::<float32x4_t, [f32; 4]>(self.0) }
        }
        /// Product, flushed to (+) zero where subnormal, as the SSE version does it.
        #[inline(always)]
        pub fn mul_ftz(self, o: F4) -> F4 {
            unsafe {
                let r = vmulq_f32(self.0, o.0);
                let tiny = vcltq_f32(vabsq_f32(r), vdupq_n_f32(f32::MIN_POSITIVE));
                F4(float(vbicq_u32(bits(r), tiny)))
            }
        }
        /// Product of non-negative values, flushed to zero where subnormal (see the SSE
        /// version).
        #[inline(always)]
        pub fn mul_ftz_nn(self, o: F4) -> F4 {
            unsafe {
                let r = vmulq_f32(self.0, o.0);
                let tiny = vcltq_f32(r, vdupq_n_f32(f32::MIN_POSITIVE));
                F4(float(vbicq_u32(bits(r), tiny)))
            }
        }
        #[inline(always)]
        pub fn mul_plain(self, o: F4) -> F4 {
            F4(unsafe { vmulq_f32(self.0, o.0) })
        }
        #[inline(always)]
        pub fn gt_mask(self, o: F4) -> F4 {
            F4(float(unsafe { vcgtq_f32(self.0, o.0) }))
        }
        #[inline(always)]
        pub fn or(self, o: F4) -> F4 {
            F4(float(unsafe { vorrq_u32(bits(self.0), bits(o.0)) }))
        }
        #[inline(always)]
        pub fn any_mask(self) -> bool {
            unsafe { vmaxvq_u32(vshrq_n_u32::<31>(bits(self.0))) != 0 }
        }
        #[inline(always)]
        pub fn plus(self, o: F4) -> F4 {
            F4(unsafe { vaddq_f32(self.0, o.0) })
        }
        #[inline(always)]
        pub fn zero_below(self, t: F4) -> F4 {
            F4(float(unsafe {
                vbicq_u32(bits(self.0), vcltq_f32(self.0, t.0))
            }))
        }
        #[inline(always)]
        pub fn is_zero(self) -> bool {
            unsafe { vmaxvq_u32(bits(self.0)) == 0 }
        }
        #[inline(always)]
        pub fn shift_in_zero(self) -> F4 {
            F4(unsafe { vextq_f32::<3>(vdupq_n_f32(0.0), self.0) })
        }
        #[inline(always)]
        pub fn shift_out_zero(self) -> F4 {
            F4(unsafe { vextq_f32::<1>(self.0, vdupq_n_f32(0.0)) })
        }
        #[inline(always)]
        pub fn any_gt(self, o: F4) -> bool {
            unsafe { vmaxvq_u32(vcgtq_f32(self.0, o.0)) != 0 }
        }
        #[inline(always)]
        pub fn max(self, o: F4) -> F4 {
            F4(sse_max(self.0, o.0))
        }
        #[inline(always)]
        pub fn gt0_and(self, v: F4) -> F4 {
            F4(float(unsafe {
                vandq_u32(vcgtq_f32(self.0, vdupq_n_f32(0.0)), bits(v.0))
            }))
        }
        #[inline(always)]
        pub fn shift_in(self, fill: F4) -> F4 {
            F4(unsafe { vextq_f32::<3>(vdupq_laneq_f32::<0>(fill.0), self.0) })
        }
        /// `esl_sse_hmax_ps`: lanes paired as its shuffles pair them.
        #[inline(always)]
        pub fn hmax(self) -> f32 {
            unsafe {
                let v = sse_max(self.0, vextq_f32::<1>(self.0, self.0));
                let v = sse_max(v, vextq_f32::<2>(v, v));
                vgetq_lane_f32::<0>(v)
            }
        }
        /// HMMER's horizontal sum: `(a0 + a1) + (a2 + a3)`.
        #[inline(always)]
        pub fn hsum(self) -> f32 {
            unsafe {
                let v = vaddq_f32(self.0, vextq_f32::<1>(self.0, self.0));
                let v = vaddq_f32(v, vextq_f32::<2>(v, v));
                vgetq_lane_f32::<0>(v)
            }
        }
    }
}

#[cfg(not(any(x86simd, target_arch = "aarch64")))]
mod imp {

    #[derive(Clone, Copy, Debug)]
    pub struct F4([f32; 4]);

    impl F4 {
        #[inline(always)]
        pub fn zero() -> F4 {
            F4([0.0; 4])
        }
        #[inline(always)]
        pub fn splat(v: f32) -> F4 {
            F4([v; 4])
        }
        #[inline(always)]
        pub fn from_array(a: [f32; 4]) -> F4 {
            F4(a)
        }
        #[inline(always)]
        pub fn to_array(self) -> [f32; 4] {
            self.0
        }
        /// Product, flushed to (+) zero where subnormal, as the SSE version does it.
        #[inline(always)]
        pub fn mul_ftz(self, o: F4) -> F4 {
            F4(std::array::from_fn(|i| {
                let r = self.0[i] * o.0[i];
                if r.abs() < f32::MIN_POSITIVE { 0.0 } else { r }
            }))
        }
        #[inline(always)]
        pub fn mul_ftz_nn(self, o: F4) -> F4 {
            F4(std::array::from_fn(|i| {
                let r = self.0[i] * o.0[i];
                if r < f32::MIN_POSITIVE { 0.0 } else { r }
            }))
        }
        #[inline(always)]
        pub fn mul_plain(self, o: F4) -> F4 {
            F4(std::array::from_fn(|i| self.0[i] * o.0[i]))
        }
        #[inline(always)]
        pub fn gt_mask(self, o: F4) -> F4 {
            F4(std::array::from_fn(|i| {
                if self.0[i] > o.0[i] {
                    f32::from_bits(!0)
                } else {
                    0.0
                }
            }))
        }
        #[inline(always)]
        pub fn or(self, o: F4) -> F4 {
            F4(std::array::from_fn(|i| {
                f32::from_bits(self.0[i].to_bits() | o.0[i].to_bits())
            }))
        }
        #[inline(always)]
        pub fn any_mask(self) -> bool {
            self.0.iter().any(|v| v.to_bits() >> 31 != 0)
        }
        #[inline(always)]
        pub fn plus(self, o: F4) -> F4 {
            F4(std::array::from_fn(|i| self.0[i] + o.0[i]))
        }
        #[inline(always)]
        pub fn zero_below(self, t: F4) -> F4 {
            F4(std::array::from_fn(|i| {
                if self.0[i] < t.0[i] { 0.0 } else { self.0[i] }
            }))
        }
        #[inline(always)]
        pub fn is_zero(self) -> bool {
            self.0.iter().all(|v| v.to_bits() == 0)
        }
        #[inline(always)]
        pub fn shift_in_zero(self) -> F4 {
            F4([0.0, self.0[0], self.0[1], self.0[2]])
        }
        #[inline(always)]
        pub fn shift_out_zero(self) -> F4 {
            F4([self.0[1], self.0[2], self.0[3], 0.0])
        }
        #[inline(always)]
        pub fn any_gt(self, o: F4) -> bool {
            (0..4).any(|i| self.0[i] > o.0[i])
        }
        #[inline(always)]
        pub fn max(self, o: F4) -> F4 {
            F4(std::array::from_fn(|i| {
                if self.0[i] > o.0[i] {
                    self.0[i]
                } else {
                    o.0[i]
                }
            }))
        }
        #[inline(always)]
        pub fn gt0_and(self, v: F4) -> F4 {
            F4(std::array::from_fn(|i| {
                if self.0[i] > 0.0 { v.0[i] } else { 0.0 }
            }))
        }
        #[inline(always)]
        pub fn shift_in(self, fill: F4) -> F4 {
            F4([fill.0[0], self.0[0], self.0[1], self.0[2]])
        }
        #[inline(always)]
        pub fn hmax(self) -> f32 {
            let m = |a: f32, b: f32| if a > b { a } else { b };
            // lanes as the SSE shuffles pair them: (a0|a1, a1|a2, a2|a3, a3|a0), then 0 with 2
            let v = [
                m(self.0[0], self.0[1]),
                m(self.0[1], self.0[2]),
                m(self.0[2], self.0[3]),
            ];
            m(v[0], v[2])
        }
        #[inline(always)]
        pub fn hsum(self) -> f32 {
            (self.0[0] + self.0[1]) + (self.0[2] + self.0[3])
        }
    }
}

pub use imp::F4;

impl F4 {
    /// Lane `r`.
    #[inline(always)]
    pub fn lane(self, r: usize) -> f32 {
        self.to_array()[r]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::testrand::Rand;

    /// Every operation against the SSE instruction it stands for, lane by lane and bit for bit,
    /// on random values with NaN, infinities, signed zeros, subnormals and the smallest
    /// normals planted often: the x86, NEON and array versions must all agree with it.
    #[test]
    fn ops_match_sse_semantics() {
        let mut rng = Rand(0x5eed_0f00_f4f4_0001);
        let edge = [
            0.0f32,
            -0.0,
            1.0,
            -1.0,
            f32::INFINITY,
            f32::NEG_INFINITY,
            f32::NAN,
            f32::MIN_POSITIVE,
            -f32::MIN_POSITIVE,
            1e-20,
            -1e-20,
            1e-30,
            3.0e38,
            1.17e-38,
            f32::from_bits(1),
        ];
        let mut v = || -> [f32; 4] {
            std::array::from_fn(|_| {
                if rng.below(2) == 0 {
                    edge[rng.below(edge.len())]
                } else {
                    f32::from_bits(rng.next() as u32 & 0x87ff_ffff) // |x| < ~1e19, often tiny
                }
            })
        };
        let maxps = |a: f32, b: f32| if a > b { a } else { b };
        let ftz_pos = |r: f32| if r.abs() < f32::MIN_POSITIVE { 0.0 } else { r };
        let same = |x: [f32; 4], y: [f32; 4]| x.map(f32::to_bits) == y.map(f32::to_bits);
        for _ in 0..5000 {
            let (x, y) = (v(), v());
            let (a, b) = (F4::from_array(x), F4::from_array(y));
            let lanes = |f: &dyn Fn(f32, f32) -> f32| -> [f32; 4] {
                std::array::from_fn(|i| f(x[i], y[i]))
            };
            let ctx = format!("{x:?} {y:?}");
            assert!(same(a.to_array(), x), "{ctx}");
            assert!(
                same(a.mul_ftz(b).to_array(), lanes(&|p, q| ftz_pos(p * q))),
                "mul_ftz {ctx}"
            );
            let (xn, yn) = (x.map(f32::abs), y.map(f32::abs));
            let nn = |p: f32, q: f32| {
                let r = p * q;
                if r < f32::MIN_POSITIVE { 0.0 } else { r }
            };
            let got = F4::from_array(xn).mul_ftz_nn(F4::from_array(yn)).to_array();
            assert!(
                same(got, std::array::from_fn(|i| nn(xn[i], yn[i]))),
                "mul_ftz_nn {ctx}"
            );
            assert!(
                same(a.plus(b).to_array(), lanes(&|p, q| p + q)),
                "plus {ctx}"
            );
            assert!(same(a.max(b).to_array(), lanes(&maxps)), "max {ctx}");
            let gt: [bool; 4] = std::array::from_fn(|i| x[i] > y[i]);
            assert_eq!(a.any_gt(b), gt.iter().any(|&g| g), "any_gt {ctx}");
            assert_eq!(
                a.gt_mask(b).any_mask(),
                gt.iter().any(|&g| g),
                "gt_mask {ctx}"
            );
            assert_eq!(
                a.any_mask(),
                x.iter().any(|p| p.is_sign_negative()),
                "any_mask {ctx}"
            );
            assert!(
                same(
                    a.gt0_and(b).to_array(),
                    lanes(&|p, q| if p > 0.0 { q } else { 0.0 })
                ),
                "gt0_and {ctx}"
            );
            assert!(
                same(a.shift_in_zero().to_array(), [0.0, x[0], x[1], x[2]]),
                "shift_in_zero {ctx}"
            );
            assert!(
                same(a.shift_out_zero().to_array(), [x[1], x[2], x[3], 0.0]),
                "shift_out_zero {ctx}"
            );
            assert!(
                same(a.shift_in(b).to_array(), [y[0], x[0], x[1], x[2]]),
                "shift_in {ctx}"
            );
            let hmax = maxps(maxps(x[0], x[1]), maxps(x[2], x[3]));
            assert_eq!(a.hmax().to_bits(), hmax.to_bits(), "hmax {ctx}");
            let hsum = (x[0] + x[1]) + (x[2] + x[3]);
            assert_eq!(a.hsum().to_bits(), hsum.to_bits(), "hsum {ctx}");
            assert!(
                same(a.mul_plain(b).to_array(), lanes(&|p, q| p * q)),
                "mul_plain {ctx}"
            );
            assert!(
                same(
                    a.zero_below(b).to_array(),
                    lanes(&|p, q| if p < q { 0.0 } else { p })
                ),
                "zero_below {ctx}"
            );
            assert_eq!(
                a.is_zero(),
                x.iter().all(|p| p.to_bits() == 0),
                "is_zero {ctx}"
            );
        }
        assert!(F4::zero().is_zero());
        for z in 0..4 {
            for p in [-0.0, f32::from_bits(1), f32::NAN] {
                let mut x = [0.0; 4];
                x[z] = p;
                assert!(!F4::from_array(x).is_zero(), "is_zero {x:?}");
            }
        }
    }

    #[test]
    fn lanes_and_flush() {
        let a = F4::from_array([1.0, 2.0, 3.0, 4.0]);
        assert_eq!(a.shift_in_zero().to_array(), [0.0, 1.0, 2.0, 3.0]);
        assert_eq!(a.shift_out_zero().to_array(), [2.0, 3.0, 4.0, 0.0]);
        assert_eq!(a.hsum(), 10.0);
        let tiny = F4::splat(1e-20).mul_ftz(F4::splat(1e-20));
        assert_eq!(tiny.to_array(), [0.0; 4]);
        let nan = F4::splat(f32::INFINITY).mul_ftz(F4::zero());
        assert!(nan.to_array()[0].is_nan()); // overflow must stay visible
        let nn = F4::from_array([1e-20, 3.0, f32::INFINITY, 1e-30])
            .mul_ftz_nn(F4::from_array([1e-20, 0.5, 2.0, 1e10]));
        assert_eq!(nn.to_array(), [0.0, 1.5, f32::INFINITY, 1e-20]);
        assert!(F4::splat(f32::INFINITY).mul_ftz_nn(F4::zero()).to_array()[0].is_nan());
        assert!(
            F4::splat(2.0)
                .gt_mask(F4::from_array([3.0, 3.0, 1.0, 3.0]))
                .any_mask()
        );
        assert!(
            !F4::splat(2.0)
                .gt_mask(F4::splat(2.0))
                .or(F4::zero())
                .any_mask()
        );
        assert!(F4::splat(2.0).any_gt(F4::from_array([3.0, 3.0, 1.0, 3.0])));
        let inf = F4::splat(f32::NEG_INFINITY);
        assert_eq!(
            a.shift_in(inf).to_array(),
            [f32::NEG_INFINITY, 1.0, 2.0, 3.0]
        );
        assert_eq!(a.hmax(), 4.0);
        assert_eq!(F4::from_array([5.0, 1.0, 2.0, 3.0]).hmax(), 5.0);
        let t = F4::from_array([0.5, 0.0, -1.0, 2.0]);
        assert_eq!(t.gt0_and(a).to_array(), [1.0, 0.0, 0.0, 4.0]);
        assert_eq!(a.max(F4::splat(2.5)).to_array(), [2.5, 2.5, 3.0, 4.0]);
    }
}
