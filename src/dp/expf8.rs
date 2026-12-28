//! `esl_sse_expf` on eight values at once with AVX2: [`sse_expf4`]'s operations in the same
//! order with the same constants (no fused multiply-adds), flushing only where a subnormal can
//! change the result, so every lane is bit for bit what [`sse_expf4`] gives (checked on every
//! float).
//!
//! [`sse_expf4`]: crate::oprofile::sse_expf4

use std::arch::x86_64::*;

/// Proof that AVX2 is available, so [`Expf8::run`] can be called.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Expf8(());

impl Expf8 {
    /// `Some` if this CPU has AVX2.
    pub(crate) fn new() -> Option<Expf8> {
        is_x86_feature_detected!("avx2").then_some(Expf8(()))
    }

    /// [`sse_expf4`](crate::oprofile::sse_expf4) of `x[..4]` and of `x[4..]`.
    #[cfg(test)]
    pub(crate) fn run(self, x: [f32; 8]) -> [f32; 8] {
        // SAFETY: an Expf8 exists only where AVX2 was detected
        unsafe { expf8(x) }
    }

    /// The striped Forward match odds from scores by node: `rfv[(x * nq + q) * 4 + z]` is
    /// `sse_expf4`'s lane z of the scores of code x at nodes `q + 1 + z * nq` (`sc[node * kp +
    /// x]`), for every q < nq and x < kp. `sc` holds `4 * nq + 1` nodes; `rfv` is `kp * nq * 4`.
    pub(crate) fn striped(self, sc: &[f32], nq: usize, kp: usize, rfv: &mut [f32]) {
        assert!(sc.len() >= (4 * nq + 1) * kp && rfv.len() >= kp * nq * 4);
        // SAFETY: AVX2 was detected; the bounds are checked above
        unsafe { striped(sc, nq, kp, rfv) }
    }
}

/// [`Expf8::striped`]: four codes of a q at a time (4 nodes x 4 codes loaded and transposed into
/// four quads, as two vectors whose expf chains interleave), the last codes a quad at a time.
#[target_feature(enable = "avx2")]
unsafe fn striped(sc: &[f32], nq: usize, kp: usize, rfv: &mut [f32]) {
    unsafe {
        let (src, dst) = (sc.as_ptr(), rfv.as_mut_ptr());
        for q in 0..nq {
            let row = |z: usize| src.add((q + 1 + z * nq) * kp);
            let mut x = 0;
            while x + 4 <= kp {
                let mut r0 = _mm_loadu_ps(row(0).add(x));
                let mut r1 = _mm_loadu_ps(row(1).add(x));
                let mut r2 = _mm_loadu_ps(row(2).add(x));
                let mut r3 = _mm_loadu_ps(row(3).add(x));
                _MM_TRANSPOSE4_PS(&mut r0, &mut r1, &mut r2, &mut r3);
                // (r0 is code x at the four nodes, r1 code x + 1, ...)
                let a = expf8v(_mm256_set_m128(r1, r0));
                let b = expf8v(_mm256_set_m128(r3, r2));
                let out = |c: usize| dst.add(((x + c) * nq + q) * 4);
                _mm_storeu_ps(out(0), _mm256_castps256_ps128(a));
                _mm_storeu_ps(out(1), _mm256_extractf128_ps::<1>(a));
                _mm_storeu_ps(out(2), _mm256_castps256_ps128(b));
                _mm_storeu_ps(out(3), _mm256_extractf128_ps::<1>(b));
                x += 4;
            }
            while x < kp {
                let v = _mm_set_ps(
                    *row(3).add(x),
                    *row(2).add(x),
                    *row(1).add(x),
                    *row(0).add(x),
                );
                let e = expf8v(_mm256_set_m128(v, v));
                _mm_storeu_ps(dst.add((x * nq + q) * 4), _mm256_castps256_ps128(e));
                x += 1;
            }
        }
    }
}

/// `r` with subnormals flushed to zero of the same sign.
#[inline(always)]
unsafe fn ftz(r: __m256) -> __m256 {
    unsafe {
        let abs = _mm256_castsi256_ps(_mm256_set1_epi32(0x7fff_ffff));
        let tiny =
            _mm256_cmp_ps::<_CMP_LT_OQ>(_mm256_and_ps(r, abs), _mm256_set1_ps(f32::MIN_POSITIVE));
        _mm256_andnot_ps(_mm256_and_ps(tiny, abs), r)
    }
}

#[cfg(test)]
#[target_feature(enable = "avx2")]
unsafe fn expf8(x: [f32; 8]) -> [f32; 8] {
    unsafe {
        let y = expf8v(_mm256_loadu_ps(x.as_ptr()));
        let mut out = [0.0f32; 8];
        _mm256_storeu_ps(out.as_mut_ptr(), y);
        out
    }
}

/// `esl_sse_expf`'s steps on eight lanes. HMMER runs them under FTZ/DAZ; here only the input
/// and the last product are flushed, because no other step can be subnormal, or matter if it is
/// (`expf8_all_inputs` checks every float):
/// - `x * log2(e)` is 0 or at least 1.7e-38 once `x` is flushed; `fx + 0.5`, `tmp - one` and
///   their products with C0 and C1 are 0 or multiples of at least 2^-25 (`fx` is a whole number
///   after the floor), as are `x - tmp` and `x - z`.
/// - In the polynomial every partial value is near its constant (at least 1.9e-4), so a
///   subnormal product `y * x` adds nothing to it; `x * x` and `y * z` are subnormal only when
///   `|x|` is below 1.1e-19, and then `y + x` absorbs them (`x` is at least 3.7e-23, or `x * x`
///   underflows to 0); `y + x` and `y + 1` aren't small.
/// - 2^k is built with no mantissa bits, so it is never subnormal; `y * 2^k` can be (`x` near
///   -87.3) and is flushed.
///
/// No fused multiply-adds: each product is rounded before the sum, as in SSE.
#[allow(clippy::excessive_precision)] // the constants as Easel writes them
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn expf8v(x: __m256) -> __m256 {
    unsafe {
        const P: [f32; 6] = [
            1.9875691500E-4,
            1.3981999507E-3,
            8.3334519073E-3,
            4.1665795894E-2,
            1.6666665459E-1,
            5.0000001201E-1,
        ];
        let s = _mm256_set1_ps;
        let x = ftz(x);
        // (ordered comparisons, as SSE's cmpgt/cmple: false for NaN)
        let maxmask = _mm256_cmp_ps::<_CMP_GT_OQ>(x, s(88.3762626647949));
        let minmask = _mm256_cmp_ps::<_CMP_LE_OQ>(x, s(-88.3762626647949));
        let mut fx = _mm256_mul_ps(x, s(std::f64::consts::LOG2_E as f32));
        fx = _mm256_add_ps(fx, s(0.5));
        // floorf
        let tmp = _mm256_cvtepi32_ps(_mm256_cvttps_epi32(fx));
        let one = _mm256_and_ps(_mm256_cmp_ps::<_CMP_GT_OQ>(tmp, fx), s(1.0));
        fx = _mm256_sub_ps(tmp, one);
        let k = _mm256_cvttps_epi32(fx);
        // polynomial for e^f, f in [-0.5, 0.5]
        let tmp = _mm256_mul_ps(fx, s(0.693359375));
        let z = _mm256_mul_ps(fx, s(-2.12194440e-4));
        let mut x = _mm256_sub_ps(x, tmp);
        x = _mm256_sub_ps(x, z);
        let z = _mm256_mul_ps(x, x);
        let mut y = s(P[0]);
        for &p in &P[1..] {
            y = _mm256_mul_ps(y, x);
            y = _mm256_add_ps(y, s(p));
        }
        y = _mm256_mul_ps(y, z);
        y = _mm256_add_ps(y, x);
        y = _mm256_add_ps(y, s(1.0));
        // 2^k built by hand
        let pow2k = _mm256_castsi256_ps(_mm256_slli_epi32::<23>(_mm256_add_epi32(
            k,
            _mm256_set1_epi32(127),
        )));
        y = ftz(_mm256_mul_ps(y, pow2k));
        y = _mm256_or_ps(
            _mm256_andnot_ps(maxmask, y),
            _mm256_and_ps(maxmask, s(f32::INFINITY)),
        );
        _mm256_andnot_ps(minmask, y)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::testrand::Rand;
    use crate::oprofile::sse_expf4;

    /// Every lane is `sse_expf4`'s bits: special values, the clamps and the flush boundaries,
    /// arguments whose reduced form is tiny, and a million random floats of every exponent.
    #[test]
    #[allow(clippy::excessive_precision)] // the clamps as Easel writes them
    fn expf8_matches_expf4_bit_for_bit() {
        let Some(e8) = Expf8::new() else {
            eprintln!("no AVX2: skipped");
            return;
        };
        let ln2 = std::f32::consts::LN_2;
        let mut xs: Vec<f32> = vec![
            0.0,
            -0.0,
            1.0,
            -1.0,
            f32::INFINITY,
            f32::NEG_INFINITY,
            f32::NAN,
            -f32::NAN,
            f32::MIN_POSITIVE,
            -f32::MIN_POSITIVE,
            f32::from_bits(1),
            f32::from_bits(0x8000_0001),
            f32::from_bits(0x007f_ffff),
            88.3762626647949,
            88.38,
            -88.3762626647949,
            -88.37,
            -87.0,
            -87.4,
            -103.0,
            f32::MAX,
            f32::MIN,
        ];
        for k in -130..130 {
            let c = k as f32 * ln2;
            for d in [-2, -1, 0, 1, 2] {
                xs.push(f32::from_bits((c.to_bits() as i32 + d) as u32));
            }
            xs.push(c + 1e-20);
            xs.push(c - 1e-30);
        }
        let mut rng = Rand(0xe8f8);
        for _ in 0..1_000_000 {
            xs.push(f32::from_bits(rng.next() as u32));
        }
        for _ in 0..200_000 {
            xs.push((rng.next() >> 40) as f32 / (1u64 << 24) as f32 * 200.0 - 100.0);
        }
        let bits = |v: &[f32]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        for (n, c) in xs.chunks(8).enumerate() {
            let mut x = [0.0f32; 8];
            x[..c.len()].copy_from_slice(c);
            let got = e8.run(x);
            let lo = sse_expf4(x[..4].try_into().unwrap());
            let hi = sse_expf4(x[4..].try_into().unwrap());
            assert_eq!(bits(&got[..4]), bits(&lo), "chunk {n}: {x:?}");
            assert_eq!(bits(&got[4..]), bits(&hi), "chunk {n}: {x:?}");
        }
    }

    /// Every float (2^32 bit patterns, on all threads): `cargo test --release -- --ignored
    /// expf8_all_inputs`.
    #[test]
    #[ignore]
    fn expf8_all_inputs() {
        let Some(e8) = Expf8::new() else {
            eprintln!("no AVX2: skipped");
            return;
        };
        let parts = 64u64;
        let bad = std::sync::atomic::AtomicU64::new(0);
        std::thread::scope(|sc| {
            let threads = std::thread::available_parallelism().map_or(4, |n| n.get()) as u64;
            for t in 0..threads {
                let bad = &bad;
                sc.spawn(move || {
                    for part in (t..parts).step_by(threads as usize) {
                        let (lo, hi) = (part << 26, (part + 1) << 26);
                        for b in (lo..hi).step_by(8) {
                            let x =
                                [0, 1, 2, 3, 4, 5, 6, 7].map(|z| f32::from_bits((b + z) as u32));
                            let got = e8.run(x);
                            let want = [
                                sse_expf4(x[..4].try_into().unwrap()),
                                sse_expf4(x[4..].try_into().unwrap()),
                            ]
                            .concat();
                            for z in 0..8 {
                                if got[z].to_bits() != want[z].to_bits() {
                                    bad.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                    eprintln!(
                                        "{:08x}: {:08x} != {:08x}",
                                        x[z].to_bits(),
                                        got[z].to_bits(),
                                        want[z].to_bits()
                                    );
                                }
                            }
                        }
                    }
                });
            }
        });
        assert_eq!(bad.into_inner(), 0);
    }
}
