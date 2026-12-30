//! HMMER's floating-point environment.
//!
//! HMMER 3.4's `impl_Init()` switches on flush-to-zero (FTZ) and denormals-are-zero (DAZ) before
//! anything else runs, so every float and double operation in the reference treats subnormal
//! numbers as zero, both as results and as inputs. Rust can't change MXCSR safely, so mmhm
//! applies the same rule explicitly wherever a value could become subnormal: [`ftz`] and
//! [`ftz64`] flush a result, and [`expf`], [`logf`] and [`log`] are the C library's functions
//! with their input and result flushed.
//!
//! ```
//! use mmhm::float::{ftz, prob_from_neglog};
//!
//! assert_eq!(ftz(1e-40), 0.0); // subnormal in single precision
//! assert_eq!(ftz(1.5), 1.5);
//! // a model file's `90.0` is exp(-90), subnormal as a float: HMMER reads it as 0
//! assert_eq!(prob_from_neglog(90.0), 0.0);
//! ```

use std::hint::black_box;

/// A single-precision result as HMMER sees it under FTZ: subnormals become (signed) zero.
#[inline(always)]
pub fn ftz(x: f32) -> f32 {
    if x.abs() < f32::MIN_POSITIVE {
        0.0f32.copysign(x)
    } else {
        x
    }
}

/// A double-precision result as HMMER sees it under FTZ.
#[inline(always)]
pub fn ftz64(x: f64) -> f64 {
    if x.abs() < f64::MIN_POSITIVE {
        0.0f64.copysign(x)
    } else {
        x
    }
}

/// The C library's `expf`, as HMMER calls it: input and result flushed, and never
/// constant-folded (LLVM folds through the host's double-precision `exp`, which can round
/// differently from glibc's `expf`).
#[inline]
pub fn expf(x: f32) -> f32 {
    ftz(black_box(ftz(x)).exp())
}

/// The C library's `logf` (see [`expf`]).
#[inline]
pub fn logf(x: f32) -> f32 {
    ftz(black_box(ftz(x)).ln())
}

/// The C library's double `log` (see [`expf`]).
#[inline]
pub fn log(x: f64) -> f64 {
    ftz64(black_box(ftz64(x)).ln())
}

/// A double rounded to float on store, as `cvtsd2ss` does under FTZ.
#[inline(always)]
pub fn to_f32(x: f64) -> f32 {
    ftz(x as f32)
}

/// `float x = log((double) y)`, the commonest conversion in HMMER's configuration code.
#[inline]
pub fn logf_via_double(y: f32) -> f32 {
    to_f32(log(ftz(y) as f64))
}

/// `-eslCONST_LOG2` stored as a float.
pub const NEG_LN2_F32: f32 = -std::f64::consts::LN_2 as f32;

/// `expf(-1.0 * atof(tok))`, the conversion of a model file's negative log probability: the
/// text is read as a double, negated, rounded to float, then passed to the C library's `expf`.
#[inline]
pub fn prob_from_neglog(v: f64) -> f32 {
    ftz(ftz(-v as f32).exp())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flushes_subnormals_only() {
        assert_eq!(ftz(1e-40), 0.0);
        assert!(ftz(-1e-40).is_sign_negative());
        assert_eq!(ftz(f32::MIN_POSITIVE), f32::MIN_POSITIVE);
        assert_eq!(ftz(1.5), 1.5);
        assert!(ftz(f32::NAN).is_nan());
        assert_eq!(ftz64(1e-310), 0.0);
        assert_eq!(ftz64(1e-300), 1e-300);
    }

    #[test]
    fn neglog_probabilities() {
        assert_eq!(prob_from_neglog(0.0), 1.0);
        assert_eq!(prob_from_neglog(f64::INFINITY), 0.0);
        // exp(-90) is subnormal in single precision, so HMMER reads it as zero
        assert_eq!(prob_from_neglog(90.0), 0.0);
        assert!(prob_from_neglog(87.0) > 0.0);
    }

    #[test]
    fn libm_wrappers() {
        assert_eq!(NEG_LN2_F32.to_bits(), 0xbf317218);
        assert_eq!(expf(NEG_LN2_F32), 0.5);
        assert_eq!(expf(-100.0), 0.0); // subnormal result flushed
        assert_eq!(log(0.0), f64::NEG_INFINITY);
        assert_eq!(logf_via_double(1e-40), f32::NEG_INFINITY); // DAZ on the input
        assert_eq!(to_f32(1e-40), 0.0);
    }
}
