//! 128-bit vectors for the portable striped filters ([`super::striped16`], the 16-lane scan in
//! [`super::ssvlt`]): 16 bytes ([`V16`]) or 8 words ([`W8`]), on SSE2 on x86_64 and NEON on
//! aarch64, which those architectures always have, and as plain arrays elsewhere.
//!
//! The compiler vectorizes loops over 16 bytes reliably, but not the 8-word Viterbi kernels:
//! it split them into 4- and 2-lane pieces joined by lane moves on both architectures. Each
//! operation here is one instruction (two or three for the shifts and horizontal maxima), and
//! every lane is computed exactly as the scalar code computes it, so results don't depend on
//! which version runs.

#[cfg(target_arch = "x86_64")]
mod imp {
    use std::arch::x86_64::*;

    // SAFETY (every `unsafe` block in this module): these are SSE2 intrinsics, and SSE2 is part
    // of the x86_64 baseline, so every x86_64 CPU has them; none of them touches memory.

    /// 16 bytes.
    #[derive(Clone, Copy)]
    #[repr(transparent)]
    pub struct V16(__m128i);

    /// 8 words.
    #[derive(Clone, Copy)]
    #[repr(transparent)]
    pub struct W8(__m128i);

    impl V16 {
        #[inline(always)]
        pub fn splat(b: u8) -> V16 {
            V16(unsafe { _mm_set1_epi8(b as i8) })
        }
        #[inline(always)]
        pub fn from_array(a: [u8; 16]) -> V16 {
            // SAFETY: both are 16 bytes of plain data
            V16(unsafe { std::mem::transmute::<[u8; 16], __m128i>(a) })
        }
        #[inline(always)]
        pub fn to_array(self) -> [u8; 16] {
            // SAFETY: both are 16 bytes of plain data
            unsafe { std::mem::transmute::<__m128i, [u8; 16]>(self.0) }
        }
        /// Signed saturating subtraction.
        #[inline(always)]
        pub fn subs_i8(self, o: V16) -> V16 {
            V16(unsafe { _mm_subs_epi8(self.0, o.0) })
        }
        /// Unsigned saturating subtraction.
        #[inline(always)]
        pub fn subs(self, o: V16) -> V16 {
            V16(unsafe { _mm_subs_epu8(self.0, o.0) })
        }
        /// Unsigned saturating addition.
        #[inline(always)]
        pub fn adds(self, o: V16) -> V16 {
            V16(unsafe { _mm_adds_epu8(self.0, o.0) })
        }
        /// Unsigned maximum.
        #[inline(always)]
        pub fn max(self, o: V16) -> V16 {
            V16(unsafe { _mm_max_epu8(self.0, o.0) })
        }
        /// Every byte up one lane, `fill` into lane 0.
        #[inline(always)]
        pub fn shl1(self, fill: u8) -> V16 {
            V16(unsafe {
                _mm_or_si128(_mm_slli_si128::<1>(self.0), _mm_cvtsi32_si128(fill as i32))
            })
        }
        /// The largest byte.
        #[inline(always)]
        pub fn hmax(self) -> u8 {
            unsafe {
                let m = _mm_max_epu8(self.0, _mm_srli_si128::<8>(self.0));
                let m = _mm_max_epu8(m, _mm_srli_si128::<4>(m));
                let m = _mm_max_epu8(m, _mm_srli_si128::<2>(m));
                let m = _mm_max_epu8(m, _mm_srli_si128::<1>(m));
                _mm_cvtsi128_si32(m) as u8
            }
        }
    }

    impl W8 {
        #[inline(always)]
        pub fn splat(w: i16) -> W8 {
            W8(unsafe { _mm_set1_epi16(w) })
        }
        #[inline(always)]
        pub fn from_array(a: [i16; 8]) -> W8 {
            // SAFETY: both are 16 bytes of plain data
            W8(unsafe { std::mem::transmute::<[i16; 8], __m128i>(a) })
        }
        #[inline(always)]
        pub fn to_array(self) -> [i16; 8] {
            // SAFETY: both are 16 bytes of plain data
            unsafe { std::mem::transmute::<__m128i, [i16; 8]>(self.0) }
        }
        /// Signed saturating addition.
        #[inline(always)]
        pub fn adds(self, o: W8) -> W8 {
            W8(unsafe { _mm_adds_epi16(self.0, o.0) })
        }
        /// Signed maximum.
        #[inline(always)]
        pub fn max(self, o: W8) -> W8 {
            W8(unsafe { _mm_max_epi16(self.0, o.0) })
        }
        /// Every word up one lane, -32768 into lane 0.
        #[inline(always)]
        pub fn shl1_neg(self) -> W8 {
            W8(unsafe {
                _mm_or_si128(
                    _mm_slli_si128::<2>(self.0),
                    _mm_setr_epi16(-32768, 0, 0, 0, 0, 0, 0, 0),
                )
            })
        }
        /// The largest word.
        #[inline(always)]
        pub fn hmax(self) -> i16 {
            unsafe {
                let m = _mm_max_epi16(self.0, _mm_srli_si128::<8>(self.0));
                let m = _mm_max_epi16(m, _mm_srli_si128::<4>(m));
                let m = _mm_max_epi16(m, _mm_srli_si128::<2>(m));
                _mm_cvtsi128_si32(m) as i16
            }
        }
        /// Is any lane of `self` greater than the same lane of `o`?
        #[inline(always)]
        pub fn any_gt(self, o: W8) -> bool {
            unsafe { _mm_movemask_epi8(_mm_cmpgt_epi16(self.0, o.0)) != 0 }
        }
    }
}

#[cfg(target_arch = "aarch64")]
mod imp {
    use std::arch::aarch64::*;

    // SAFETY (every `unsafe` block in this module): these are NEON intrinsics, and NEON is
    // mandatory on aarch64, so every aarch64 CPU has them; none of them touches memory.

    /// 16 bytes.
    #[derive(Clone, Copy)]
    #[repr(transparent)]
    pub struct V16(uint8x16_t);

    /// 8 words.
    #[derive(Clone, Copy)]
    #[repr(transparent)]
    pub struct W8(int16x8_t);

    impl V16 {
        #[inline(always)]
        pub fn splat(b: u8) -> V16 {
            V16(unsafe { vdupq_n_u8(b) })
        }
        #[inline(always)]
        pub fn from_array(a: [u8; 16]) -> V16 {
            // SAFETY: both are 16 bytes of plain data
            V16(unsafe { std::mem::transmute::<[u8; 16], uint8x16_t>(a) })
        }
        #[inline(always)]
        pub fn to_array(self) -> [u8; 16] {
            // SAFETY: both are 16 bytes of plain data
            unsafe { std::mem::transmute::<uint8x16_t, [u8; 16]>(self.0) }
        }
        /// Signed saturating subtraction.
        #[inline(always)]
        pub fn subs_i8(self, o: V16) -> V16 {
            V16(unsafe {
                vreinterpretq_u8_s8(vqsubq_s8(
                    vreinterpretq_s8_u8(self.0),
                    vreinterpretq_s8_u8(o.0),
                ))
            })
        }
        /// Unsigned saturating subtraction.
        #[inline(always)]
        pub fn subs(self, o: V16) -> V16 {
            V16(unsafe { vqsubq_u8(self.0, o.0) })
        }
        /// Unsigned saturating addition.
        #[inline(always)]
        pub fn adds(self, o: V16) -> V16 {
            V16(unsafe { vqaddq_u8(self.0, o.0) })
        }
        /// Unsigned maximum.
        #[inline(always)]
        pub fn max(self, o: V16) -> V16 {
            V16(unsafe { vmaxq_u8(self.0, o.0) })
        }
        /// Every byte up one lane, `fill` into lane 0.
        #[inline(always)]
        pub fn shl1(self, fill: u8) -> V16 {
            // EXT takes bytes 15.. of the first operand, then 0..15 of the second
            V16(unsafe { vextq_u8::<15>(vdupq_n_u8(fill), self.0) })
        }
        /// The largest byte.
        #[inline(always)]
        pub fn hmax(self) -> u8 {
            unsafe { vmaxvq_u8(self.0) }
        }
    }

    impl W8 {
        #[inline(always)]
        pub fn splat(w: i16) -> W8 {
            W8(unsafe { vdupq_n_s16(w) })
        }
        #[inline(always)]
        pub fn from_array(a: [i16; 8]) -> W8 {
            // SAFETY: both are 16 bytes of plain data
            W8(unsafe { std::mem::transmute::<[i16; 8], int16x8_t>(a) })
        }
        #[inline(always)]
        pub fn to_array(self) -> [i16; 8] {
            // SAFETY: both are 16 bytes of plain data
            unsafe { std::mem::transmute::<int16x8_t, [i16; 8]>(self.0) }
        }
        /// Signed saturating addition.
        #[inline(always)]
        pub fn adds(self, o: W8) -> W8 {
            W8(unsafe { vqaddq_s16(self.0, o.0) })
        }
        /// Signed maximum.
        #[inline(always)]
        pub fn max(self, o: W8) -> W8 {
            W8(unsafe { vmaxq_s16(self.0, o.0) })
        }
        /// Every word up one lane, -32768 into lane 0.
        #[inline(always)]
        pub fn shl1_neg(self) -> W8 {
            W8(unsafe { vextq_s16::<7>(vdupq_n_s16(-32768), self.0) })
        }
        /// The largest word.
        #[inline(always)]
        pub fn hmax(self) -> i16 {
            unsafe { vmaxvq_s16(self.0) }
        }
        /// Is any lane of `self` greater than the same lane of `o`?
        #[inline(always)]
        pub fn any_gt(self, o: W8) -> bool {
            unsafe { vmaxvq_u16(vcgtq_s16(self.0, o.0)) != 0 }
        }
    }
}

#[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
mod imp {
    /// 16 bytes.
    #[derive(Clone, Copy)]
    #[repr(C, align(16))]
    pub struct V16([u8; 16]);

    /// 8 words.
    #[derive(Clone, Copy)]
    #[repr(C, align(16))]
    pub struct W8([i16; 8]);

    impl V16 {
        #[inline(always)]
        fn zip(self, o: V16, f: impl Fn(u8, u8) -> u8) -> V16 {
            V16(std::array::from_fn(|z| f(self.0[z], o.0[z])))
        }
        #[inline(always)]
        pub fn splat(b: u8) -> V16 {
            V16([b; 16])
        }
        #[inline(always)]
        pub fn from_array(a: [u8; 16]) -> V16 {
            V16(a)
        }
        #[inline(always)]
        pub fn to_array(self) -> [u8; 16] {
            self.0
        }
        #[inline(always)]
        pub fn subs_i8(self, o: V16) -> V16 {
            self.zip(o, |a, b| (a as i8).saturating_sub(b as i8) as u8)
        }
        #[inline(always)]
        pub fn subs(self, o: V16) -> V16 {
            self.zip(o, u8::saturating_sub)
        }
        #[inline(always)]
        pub fn adds(self, o: V16) -> V16 {
            self.zip(o, u8::saturating_add)
        }
        #[inline(always)]
        pub fn max(self, o: V16) -> V16 {
            self.zip(o, |a, b| a.max(b))
        }
        #[inline(always)]
        pub fn shl1(self, fill: u8) -> V16 {
            V16(std::array::from_fn(|z| {
                if z == 0 { fill } else { self.0[z - 1] }
            }))
        }
        #[inline(always)]
        pub fn hmax(self) -> u8 {
            self.0.iter().fold(0, |a, &b| a.max(b))
        }
    }

    impl W8 {
        #[inline(always)]
        fn zip(self, o: W8, f: impl Fn(i16, i16) -> i16) -> W8 {
            W8(std::array::from_fn(|z| f(self.0[z], o.0[z])))
        }
        #[inline(always)]
        pub fn splat(w: i16) -> W8 {
            W8([w; 8])
        }
        #[inline(always)]
        pub fn from_array(a: [i16; 8]) -> W8 {
            W8(a)
        }
        #[inline(always)]
        pub fn to_array(self) -> [i16; 8] {
            self.0
        }
        #[inline(always)]
        pub fn adds(self, o: W8) -> W8 {
            self.zip(o, i16::saturating_add)
        }
        #[inline(always)]
        pub fn max(self, o: W8) -> W8 {
            self.zip(o, |a, b| a.max(b))
        }
        #[inline(always)]
        pub fn shl1_neg(self) -> W8 {
            W8(std::array::from_fn(|z| {
                if z == 0 { -32768 } else { self.0[z - 1] }
            }))
        }
        #[inline(always)]
        pub fn hmax(self) -> i16 {
            self.0.iter().fold(i16::MIN, |a, &b| a.max(b))
        }
        #[inline(always)]
        pub fn any_gt(self, o: W8) -> bool {
            (0..8).any(|z| self.0[z] > o.0[z])
        }
    }
}

pub use imp::{V16, W8};

impl std::fmt::Debug for V16 {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "V16({:?})", self.to_array())
    }
}

impl std::fmt::Debug for W8 {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "W8({:?})", self.to_array())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::testrand::Rand;

    /// Every operation against its lane-by-lane definition, on random vectors with the edge
    /// values (0, 1, 127, 128, 255; -32768, -1, 0, 32767) planted often.
    #[test]
    fn vector_ops_match_lanes() {
        let mut rng = Rand(0x5eed_0f00_7ec1_6001);
        let edge8 = [0u8, 1, 127, 128, 129, 254, 255];
        let edge16 = [i16::MIN, i16::MIN + 1, -1, 0, 1, i16::MAX - 1, i16::MAX];
        let mut b = || -> [u8; 16] {
            std::array::from_fn(|_| {
                if rng.below(3) == 0 {
                    edge8[rng.below(edge8.len())]
                } else {
                    rng.next() as u8
                }
            })
        };
        for _ in 0..2000 {
            let (x, y) = (b(), b());
            let (v, w) = (V16::from_array(x), V16::from_array(y));
            let lanes =
                |f: &dyn Fn(u8, u8) -> u8| -> [u8; 16] { std::array::from_fn(|z| f(x[z], y[z])) };
            assert_eq!(v.to_array(), x);
            assert_eq!(
                v.subs_i8(w).to_array(),
                lanes(&|a, b| (a as i8).saturating_sub(b as i8) as u8)
            );
            assert_eq!(v.subs(w).to_array(), lanes(&|a, b| a.saturating_sub(b)));
            assert_eq!(v.adds(w).to_array(), lanes(&|a, b| a.saturating_add(b)));
            assert_eq!(v.max(w).to_array(), lanes(&|a, b| a.max(b)));
            let fill = y[3];
            let sh: [u8; 16] = std::array::from_fn(|z| if z == 0 { fill } else { x[z - 1] });
            assert_eq!(v.shl1(fill).to_array(), sh);
            assert_eq!(v.hmax(), *x.iter().max().unwrap());
            assert_eq!(V16::splat(fill).to_array(), [fill; 16]);
        }
        let mut rng = Rand(0x5eed_0f00_7ec1_6002);
        let mut h = || -> [i16; 8] {
            std::array::from_fn(|_| {
                if rng.below(3) == 0 {
                    edge16[rng.below(edge16.len())]
                } else {
                    rng.next() as i16
                }
            })
        };
        for _ in 0..2000 {
            let (x, y) = (h(), h());
            let (v, w) = (W8::from_array(x), W8::from_array(y));
            let lanes = |f: &dyn Fn(i16, i16) -> i16| -> [i16; 8] {
                std::array::from_fn(|z| f(x[z], y[z]))
            };
            assert_eq!(v.to_array(), x);
            assert_eq!(v.adds(w).to_array(), lanes(&|a, b| a.saturating_add(b)));
            assert_eq!(v.max(w).to_array(), lanes(&|a, b| a.max(b)));
            let sh: [i16; 8] = std::array::from_fn(|z| if z == 0 { i16::MIN } else { x[z - 1] });
            assert_eq!(v.shl1_neg().to_array(), sh);
            assert_eq!(v.hmax(), *x.iter().max().unwrap());
            assert_eq!(v.any_gt(w), (0..8).any(|z| x[z] > y[z]));
            assert_eq!(W8::splat(y[0]).to_array(), [y[0]; 8]);
            // any_gt must see each lane alone
            for z in 0..8 {
                let mut a = y;
                a[z] = a[z].saturating_add(1);
                assert_eq!(W8::from_array(a).any_gt(w), a[z] > y[z], "lane {z}");
            }
        }
    }
}
