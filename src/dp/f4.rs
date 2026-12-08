//! A 4-lane float vector with HMMER's arithmetic: SSE single precision under FTZ/DAZ.
//!
//! HMMER's Forward/Backward run on `__m128` with flush-to-zero and denormals-are-zero set, so
//! their sums can only be reproduced lane for lane in the same order. On x86_64 [`F4`] is an
//! `__m128` driven by the same SSE instructions, with every product flushed explicitly (Rust
//! leaves MXCSR alone); elsewhere it is four floats with the same rules.
//!
//! Only products need flushing: these algorithms add non-negative values, and a sum of two
//! non-negative normal (or zero) floats is never subnormal.

#[cfg(target_arch = "x86_64")]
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

#[cfg(not(target_arch = "x86_64"))]
mod imp {
    use crate::float::ftz;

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
        #[inline(always)]
        pub fn mul_ftz(self, o: F4) -> F4 {
            F4(std::array::from_fn(|i| ftz(self.0[i] * o.0[i])))
        }
        #[inline(always)]
        pub fn plus(self, o: F4) -> F4 {
            F4(std::array::from_fn(|i| self.0[i] + o.0[i]))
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
        pub fn hsum(self) -> f32 {
            (self.0[0] + self.0[1]) + (self.0[2] + self.0[3])
        }
    }
}

pub use imp::F4;

#[cfg(test)]
mod tests {
    use super::*;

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
        assert!(F4::splat(2.0).any_gt(F4::from_array([3.0, 3.0, 1.0, 3.0])));
    }
}
