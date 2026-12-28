//! Two [`F4`]s in one 256-bit register: problem A in lanes 0-3, problem B in lanes 4-7.
//!
//! Every operation acts on each 128-bit half exactly as the [`F4`] operation of the same name
//! acts on its four lanes (AVX2's byte shifts and `vshufps` work per half), so each half of a
//! result is bit for bit the [`F4`] result. Only for code compiled with AVX2 enabled: the
//! callers check for it at run time.

use std::arch::x86_64::*;

use crate::dp::f4::F4;

#[derive(Clone, Copy)]
#[repr(transparent)]
pub(crate) struct F8(__m256);

// SAFETY (all blocks below): only reached from functions compiled with `avx2` enabled, which
// run only after `is_x86_feature_detected!("avx2")`.
impl F8 {
    #[inline(always)]
    pub fn zero() -> F8 {
        F8(unsafe { _mm256_setzero_ps() })
    }
    /// `lo` in lanes 0-3, `hi` in lanes 4-7.
    #[inline(always)]
    pub fn join(lo: F4, hi: F4) -> F8 {
        F8(unsafe { _mm256_set_m128(hi.raw(), lo.raw()) })
    }
    /// The same four lanes in both halves.
    #[inline(always)]
    pub fn both(v: &F4) -> F8 {
        // SAFETY: an F4 is a transparent __m128
        F8(unsafe { _mm256_broadcast_ps(&*(v as *const F4 as *const __m128)) })
    }
    #[inline(always)]
    pub fn splat2(a: f32, b: f32) -> F8 {
        F8(unsafe { _mm256_set_m128(_mm_set1_ps(b), _mm_set1_ps(a)) })
    }
    #[inline(always)]
    pub fn lo(self) -> F4 {
        F4::from_raw(unsafe { _mm256_castps256_ps128(self.0) })
    }
    #[inline(always)]
    pub fn hi(self) -> F4 {
        F4::from_raw(unsafe { _mm256_extractf128_ps(self.0, 1) })
    }
    /// [`F4::mul_ftz_nn`] per half.
    #[inline(always)]
    pub fn mul_ftz_nn(self, o: F8) -> F8 {
        unsafe {
            let r = _mm256_mul_ps(self.0, o.0);
            let tiny = _mm256_cmp_ps(r, _mm256_set1_ps(f32::MIN_POSITIVE), _CMP_LT_OS);
            F8(_mm256_andnot_ps(tiny, r))
        }
    }
    /// [`F4::mul_plain`] per half.
    #[inline(always)]
    pub fn mul_plain(self, o: F8) -> F8 {
        F8(unsafe { _mm256_mul_ps(self.0, o.0) })
    }
    /// [`F4::zero_below`] per half.
    #[inline(always)]
    pub fn zero_below(self, t: F8) -> F8 {
        unsafe {
            F8(_mm256_andnot_ps(
                _mm256_cmp_ps(self.0, t.0, _CMP_LT_OS),
                self.0,
            ))
        }
    }
    #[inline(always)]
    pub fn plus(self, o: F8) -> F8 {
        F8(unsafe { _mm256_add_ps(self.0, o.0) })
    }
    /// [`F4::shift_in_zero`] per half.
    #[inline(always)]
    pub fn shift_in_zero(self) -> F8 {
        F8(unsafe { _mm256_castsi256_ps(_mm256_slli_si256(_mm256_castps_si256(self.0), 4)) })
    }
    /// [`F4::shift_out_zero`] per half.
    #[inline(always)]
    pub fn shift_out_zero(self) -> F8 {
        F8(unsafe { _mm256_castsi256_ps(_mm256_srli_si256(_mm256_castps_si256(self.0), 4)) })
    }
    #[inline(always)]
    pub fn gt_mask(self, o: F8) -> F8 {
        F8(unsafe { _mm256_cmp_ps(self.0, o.0, _CMP_GT_OS) })
    }
    #[inline(always)]
    pub fn or(self, o: F8) -> F8 {
        F8(unsafe { _mm256_or_ps(self.0, o.0) })
    }
    #[inline(always)]
    pub fn and(self, o: F8) -> F8 {
        F8(unsafe { _mm256_and_ps(self.0, o.0) })
    }
    /// The lanes' sign bits: bits 0-3 for half A, 4-7 for half B.
    #[inline(always)]
    pub fn movemask(self) -> i32 {
        unsafe { _mm256_movemask_ps(self.0) }
    }
    /// Are all eight lanes +0 (all bits clear)?
    #[inline(always)]
    pub fn is_zero(self) -> bool {
        unsafe {
            let v = _mm256_castps_si256(self.0);
            _mm256_testz_si256(v, v) != 0
        }
    }
    /// All-ones lanes in the halves whose flag is set, zero in the others.
    #[inline(always)]
    pub fn halves_mask(a: bool, b: bool) -> F8 {
        let m = |f: bool| if f { -1 } else { 0 };
        F8(unsafe {
            _mm256_castsi256_ps(_mm256_set_m128i(_mm_set1_epi32(m(b)), _mm_set1_epi32(m(a))))
        })
    }
    /// [`F4::hsum`] of each half.
    #[inline(always)]
    pub fn hsum2(self) -> (f32, f32) {
        unsafe {
            let v = _mm256_add_ps(self.0, _mm256_shuffle_ps(self.0, self.0, 0b00_11_10_01));
            let v = _mm256_add_ps(v, _mm256_shuffle_ps(v, v, 0b01_00_11_10));
            (
                _mm256_cvtss_f32(v),
                _mm_cvtss_f32(_mm256_extractf128_ps(v, 1)),
            )
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[target_feature(enable = "avx2")]
    fn halves_match_f4() {
        let a = F4::from_array([1.0, 2e-30, 3.0, f32::INFINITY]);
        let b = F4::from_array([5.0, 6.0, 7e-20, 8.0]);
        let c = F4::from_array([0.5, 1e-10, 0.0, 0.0]);
        let d = F4::from_array([1e-30, 2.0, 1e-20, 0.25]);
        let (x, y) = (F8::join(a, b), F8::join(c, d));
        let bits = |v: F4| v.to_array().map(f32::to_bits);
        let p = x.mul_ftz_nn(y);
        assert_eq!(bits(p.lo()), bits(a.mul_ftz_nn(c)));
        assert_eq!(bits(p.hi()), bits(b.mul_ftz_nn(d)));
        assert_eq!(bits(x.shift_in_zero().lo()), bits(a.shift_in_zero()));
        assert_eq!(bits(x.shift_in_zero().hi()), bits(b.shift_in_zero()));
        assert_eq!(bits(x.shift_out_zero().lo()), bits(a.shift_out_zero()));
        assert_eq!(bits(x.shift_out_zero().hi()), bits(b.shift_out_zero()));
        let s = x.plus(y);
        assert_eq!(bits(s.lo()), bits(a.plus(c)));
        assert_eq!(bits(s.hi()), bits(b.plus(d)));
        let (ha, hb) = F8::join(b, d).hsum2();
        assert_eq!(
            (ha.to_bits(), hb.to_bits()),
            (b.hsum().to_bits(), d.hsum().to_bits())
        );
        let t = F4::from_array([0.1, 0.2, 0.3, 0.4]);
        assert_eq!(bits(F8::both(&t).lo()), bits(t));
        assert_eq!(bits(F8::both(&t).hi()), bits(t));
        let s2 = F8::splat2(1.5, 2.5);
        assert_eq!(bits(s2.lo()), bits(F4::splat(1.5)));
        assert_eq!(bits(s2.hi()), bits(F4::splat(2.5)));
        let m = F8::join(F4::splat(2.0), F4::splat(1.0)).gt_mask(F8::splat2(1.0, 1.0));
        assert_eq!(m.movemask(), 0x0f);
        assert_eq!(F8::halves_mask(false, true).movemask(), 0xf0);
        assert!(F8::zero().is_zero() && F8::halves_mask(false, false).is_zero());
        assert!(!F8::halves_mask(false, true).is_zero());
        assert!(!F8::splat2(0.0, -0.0).is_zero() && !F8::splat2(1e-45, 0.0).is_zero());
        assert_eq!(
            F8::halves_mask(true, true).and(m).or(F8::zero()).movemask(),
            0x0f
        );
    }

    #[test]
    fn f8_halves() {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 is present
            unsafe { halves_match_f4() }
        }
    }
}
