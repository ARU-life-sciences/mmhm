//! The striped profile (`P7_OPROFILE`, `impl_sse/p7_oprofile.c`): a [`Profile`]'s scores rounded
//! and laid out for the vector filters.
//!
//! Three score systems, each in HMMER's SSE striping (node `k = q + 1 + z * Q` sits in vector
//! `q`, lane `z`; `Q = max(2, ceil(M / lanes))`):
//! - MSV/SSV: unsigned bytes in third-bits, biased so every match score is a nonnegative cost
//!   (16 lanes);
//! - Viterbi filter: signed 16-bit words in 1/500 bits (8 lanes);
//! - Forward/Backward: single-precision probabilities (odds ratios), 4 lanes.
//!
//! The integer filters give the same answer at any vector width, so wider kernels can re-stripe
//! the byte and word scores; the float layout must stay 4-wide to reproduce HMMER's sums.
//!
//! An [`OProfile`] is made from a configured [`Profile`] by [`OProfile::convert`], and is what
//! the filters ([`crate::dp::Filters`]) and Forward/Backward ([`crate::dp::fwdback`]) read.
//! [`nqb`], [`nqw`] and [`nqf`] give the number of vectors `Q` per row of each layout; [`ots`]
//! and [`oxs`] index the striped transitions and special states.

use crate::alphabet::Alphabet;
use crate::dp::f4::F4;
use crate::float::{expf, ftz, logf};
use crate::profile::{Mode, Profile, length_probs, ts, xs};

/// Extra SSV vectors past `Q`, wrapping around (`p7O_EXTRA_SB`).
pub const EXTRA_SB: usize = 17;

/// Indices of a striped transition block (`p7o_tsc_e`): the order of the seven per-segment
/// vectors of [`OProfile::twv`] and [`OProfile::tfv`], and of the arguments to
/// [`OProfile::tw`]. `BM`, `MM`, `IM` and `DM` are transitions into a node; `MD`, `MI`, `II`
/// and `DD` transitions out of it.
pub mod ots {
    /// B to M_k (`p7O_BM`).
    pub const BM: usize = 0;
    /// M_k-1 to M_k (`p7O_MM`).
    pub const MM: usize = 1;
    /// I_k-1 to M_k (`p7O_IM`).
    pub const IM: usize = 2;
    /// D_k-1 to M_k (`p7O_DM`).
    pub const DM: usize = 3;
    /// M_k to D_k+1 (`p7O_MD`).
    pub const MD: usize = 4;
    /// M_k to I_k (`p7O_MI`).
    pub const MI: usize = 5;
    /// I_k to I_k (`p7O_II`).
    pub const II: usize = 6;
    /// D_k to D_k+1 (`p7O_DD`); stored after the other seven, in a block of its own.
    pub const DD: usize = 7;
}

/// Second index of [`OProfile::xw`] and [`OProfile::xf`] (`p7o_xtransitions_e`): note the order
/// is the reverse of the generic profile's ([`crate::profile::xs`]).
pub mod oxs {
    /// The move onward out of the special state (`p7O_MOVE`).
    pub const MOVE: usize = 0;
    /// The special state's self-loop (`p7O_LOOP`).
    pub const LOOP: usize = 1;
}

/// Vectors per row for 16 byte lanes (`p7O_NQB`): `max(2, ceil(M / 16))`, the MSV layout.
pub fn nqb(m: usize) -> usize {
    2.max((m.max(1) - 1) / 16 + 1)
}
/// Vectors per row for 8 word lanes (`p7O_NQW`): `max(2, ceil(M / 8))`, the Viterbi layout.
pub fn nqw(m: usize) -> usize {
    2.max((m.max(1) - 1) / 8 + 1)
}
/// Vectors per row for 4 float lanes (`p7O_NQF`): `max(2, ceil(M / 4))`, the Forward/Backward
/// layout.
pub fn nqf(m: usize) -> usize {
    2.max((m.max(1) - 1) / 4 + 1)
}

/// A profile striped for the vector filters and Forward/Backward (HMMER's `P7_OPROFILE`),
/// made from a configured [`Profile`] by [`OProfile::convert`].
///
/// It holds three copies of the profile's scores: MSV/SSV bytes (`*_b` fields, `rbv`,
/// `sbv`), Viterbi words (`*_w` fields, `rwv`, `twv`, `xw`) and Forward/Backward
/// probabilities (`rfv`, `tfv`, `xf`). Striped arrays are indexed `[x][q][lane]`, node
/// `k = q + 1 + lane * Q` (see the [module docs](crate::oprofile)); slots past node M hold
/// the layout's "impossible" value. Like the profile, it is configured for one target length
/// at a time ([`OProfile::reconfig_length`]).
///
/// # Examples
///
/// ```
/// use mmhm::{Bg, HmmReader, Mode, OProfile, Profile};
///
/// # let path = "tests/data/models/globins4.hmm";
/// let hmm = HmmReader::open(path)?.read()?.unwrap();
/// let bg = Bg::new(hmm.alphabet);
/// let gm = Profile::config(&hmm, &bg, 100, Mode::Local);
/// let mut om = OProfile::convert(&gm);
/// assert_eq!((om.m, om.l), (149, 100));
/// assert_eq!(om.rfv.len(), om.abc.kp() * mmhm::oprofile::nqf(149) * 4);
/// om.reconfig_length(400); // for a 400-residue target
/// assert_eq!(om.l, 400);
/// # Ok::<(), mmhm::Error>(())
/// ```
#[derive(Clone, Debug)]
pub struct OProfile {
    /// The alphabet.
    pub abc: Alphabet,
    /// Number of match states (model length).
    pub m: usize,
    /// The alignment mode copied from the profile; HMMER's filters assume a local mode.
    pub mode: Mode,
    /// The target length the length-dependent scores are configured for.
    pub l: usize,
    /// Expected uses of J: 1 for multihit, 0 for unihit.
    pub nj: f32,
    /// Upper bound on the length of a hit (the model's `MAXL`), copied from the profile.
    pub max_length: Option<usize>,

    // MSV / SSV
    /// Match costs `[x][q][16]`, biased: 255 = impossible.
    pub rbv: Vec<u8>,
    /// SSV match scores `[x][q][16]` for q < Q + EXTRA_SB, as signed bytes (`rbv - bias`).
    pub sbv: Vec<u8>,
    /// Constant B to M_k cost, the scaled log of 2/(M(M+1)).
    pub tbm_b: u8,
    /// Constant E to C cost, the scaled log of 0.5.
    pub tec_b: u8,
    /// N, C and J move cost, the scaled log of 3/(L+3); set by
    /// [`OProfile::reconfig_msv_length`].
    pub tjb_b: u8,
    /// Byte score units per nat: 3 / ln 2, so bytes are in third-bits.
    pub scale_b: f32,
    /// Offset of the byte scores: 190.
    pub base_b: u8,
    /// Bias added to the match costs to make them all nonnegative.
    pub bias_b: u8,

    // Viterbi filter
    /// Match scores `[x][q][8]`.
    pub rwv: Vec<i16>,
    /// Transition scores: for each q, the seven vectors BM MM IM DM MD MI II; then Q DD vectors.
    pub twv: Vec<i16>,
    /// Special-state scores `[E, N, J, C][MOVE, LOOP]` ([`crate::profile::xs`], [`oxs`]).
    pub xw: [[i16; 2]; 4],
    /// Word score units per nat: 500 / ln 2, so words are in 1/500 bits.
    pub scale_w: f32,
    /// Offset of the word scores: 12000.
    pub base_w: i16,
    /// The bound that decides when the Viterbi filter evaluates D to D paths (Farrar's lazy F).
    pub ddbound_w: i16,
    /// Precision lost on the N, C and J loops by rounding; 0, as HMMER leaves it.
    pub ncj_roundoff: f32,

    // Forward / Backward
    /// Match odds ratios `[x][q][4]`.
    pub rfv: Vec<f32>,
    /// Transition probabilities, laid out as `twv`.
    pub tfv: Vec<f32>,
    /// Special-state transition probabilities `[E, N, J, C][MOVE, LOOP]`.
    pub xf: [[f32; 2]; 4],
    // copies of rfv and tfv as the kernels' 4-lane vectors (crate::dp::f4::F4), for
    // src/dp, src/domaindef, src/align and src/press; not API
    #[doc(hidden)]
    /// `rfv` as vectors: Q per residue code.
    pub rf4: Vec<F4>,
    #[doc(hidden)]
    /// `tfv` as vectors: 7 per segment (`ots` order), then the Q DD vectors.
    pub tf4: Vec<F4>,
    /// What lets Forward and Backward skip the flush (`crate::dp::fwdback::FbBounds`: the
    /// smallest transitions and odds, and where the zeros are), worked out from `tf4` and `rf4`
    /// when first needed. Only [`OProfile::set_rfv`] changes them after that, and it clears this.
    pub(crate) fb: std::sync::OnceLock<crate::dp::fwdback::FbBounds>,
}

fn to_f4(v: &[f32]) -> Vec<F4> {
    v.as_chunks::<4>()
        .0
        .iter()
        .map(|c| F4::from_array(*c))
        .collect()
}

/// `biased_byteify`: a score as a biased, saturated byte cost.
fn biased_byteify(scale_b: f32, bias_b: u8, sc: f32) -> u8 {
    let c = -ftz(scale_b * sc).round();
    if c > (255 - bias_b as i32) as f32 {
        255
    } else {
        // C: (uint8_t) sc + bias, stored as uint8_t
        (cvtt(c) as u8 as i32 + bias_b as i32) as u8
    }
}

/// `unbiased_byteify`.
fn unbiased_byteify(scale_b: f32, sc: f32) -> u8 {
    let c = -ftz(scale_b * sc).round();
    if c as f64 > 255.0 { 255 } else { cvtt(c) as u8 }
}

/// `wordify`: a score as a saturated 16-bit integer.
fn wordify(scale_w: f32, sc: f32) -> i16 {
    let c = ftz(scale_w * sc).round();
    if c as f64 >= 32767.0 {
        32767
    } else if c as f64 <= -32768.0 {
        -32768
    } else {
        cvtt(c) as i16
    }
}

/// `cvttss2si`: truncate toward zero; NaN and out-of-range give `i32::MIN`.
#[inline(always)]
fn cvtt(f: f32) -> i32 {
    if f.is_nan() || f >= 2147483648.0 || f < -2147483648.0 {
        i32::MIN
    } else {
        f as i32
    }
}

/// One lane of `esl_sse_expf`, Easel's Cephes-style vector `expf` (not the C library's), with
/// HMMER's FTZ/DAZ applied to every operation.
#[allow(clippy::excessive_precision)] // the constants as Easel writes them
pub fn sse_expf(x: f32) -> f32 {
    const P: [f32; 6] = [
        1.9875691500E-4,
        1.3981999507E-3,
        8.3334519073E-3,
        4.1665795894E-2,
        1.6666665459E-1,
        5.0000001201E-1,
    ];
    const C0: f32 = 0.693359375;
    const C1: f32 = -2.12194440e-4;
    const MAXLOGF: f32 = 88.3762626647949;
    const MINLOGF: f32 = -88.3762626647949;
    const LOG2R: f32 = std::f64::consts::LOG2_E as f32;

    let x = ftz(x);
    let maxmask = x > MAXLOGF;
    let minmask = x <= MINLOGF;
    let mut fx = ftz(x * LOG2R);
    fx = ftz(fx + 0.5);
    // floorf
    let k = cvtt(fx);
    let tmp = k as f32;
    let one = if tmp > fx { 1.0 } else { 0.0 };
    fx = ftz(tmp - one);
    let k = cvtt(fx);
    // polynomial for e^f, f in [-0.5, 0.5]
    let tmp = ftz(fx * C0);
    let z = ftz(fx * C1);
    let mut x = ftz(x - tmp);
    x = ftz(x - z);
    let z = ftz(x * x);
    let mut y = P[0];
    for &p in &P[1..] {
        y = ftz(y * x);
        y = ftz(y + p);
    }
    y = ftz(y * z);
    y = ftz(y + x);
    y = ftz(y + 1.0);
    // 2^k built by hand
    let pow2k = f32::from_bits((k.wrapping_add(127) as u32) << 23);
    y = ftz(y * ftz(pow2k));
    if maxmask {
        y = f32::INFINITY;
    }
    if minmask {
        y = 0.0;
    }
    y
}

/// [`sse_expf`] on four values at once, as `esl_sse_expf` computes them (same operations, each
/// flushed as under FTZ/DAZ), so every lane is bit for bit the scalar result.
pub fn sse_expf4(x: [f32; 4]) -> [f32; 4] {
    #[cfg(x86simd)]
    // SAFETY: SSE2 is part of the x86_64 baseline.
    unsafe {
        expf4::sse_expf4(x)
    }
    #[cfg(all(not(x86simd), target_arch = "aarch64"))]
    {
        expf4_neon::sse_expf4(x)
    }
    #[cfg(not(any(x86simd, target_arch = "aarch64")))]
    x.map(sse_expf)
}

/// [`sse_expf`] of every value, in place, four at a time ([`sse_expf4`]).
pub fn sse_expf_all(v: &mut [f32]) {
    let (quads, rest) = v.as_chunks_mut::<4>();
    for w in quads {
        *w = sse_expf4(*w);
    }
    for x in rest {
        *x = sse_expf(*x);
    }
}

#[cfg(x86simd)]
mod expf4 {
    use std::arch::x86_64::*;

    /// `r` with subnormals flushed to zero of the same sign.
    #[inline(always)]
    unsafe fn ftz(r: __m128) -> __m128 {
        unsafe {
            let abs = _mm_castsi128_ps(_mm_set1_epi32(0x7fff_ffff));
            let tiny = _mm_cmplt_ps(_mm_and_ps(r, abs), _mm_set1_ps(f32::MIN_POSITIVE));
            _mm_andnot_ps(_mm_and_ps(tiny, abs), r)
        }
    }

    /// [`super::sse_expf4`] with SSE2 intrinsics.
    ///
    /// # Safety
    ///
    /// The CPU must have SSE2, which every x86_64 CPU has.
    #[allow(clippy::excessive_precision)] // the constants as Easel writes them
    pub unsafe fn sse_expf4(x: [f32; 4]) -> [f32; 4] {
        unsafe {
            const P: [f32; 6] = [
                1.9875691500E-4,
                1.3981999507E-3,
                8.3334519073E-3,
                4.1665795894E-2,
                1.6666665459E-1,
                5.0000001201E-1,
            ];
            let s = _mm_set1_ps;
            let x = ftz(_mm_loadu_ps(x.as_ptr()));
            let maxmask = _mm_cmpgt_ps(x, s(88.3762626647949));
            let minmask = _mm_cmple_ps(x, s(-88.3762626647949));
            let mut fx = ftz(_mm_mul_ps(x, s(std::f64::consts::LOG2_E as f32)));
            fx = ftz(_mm_add_ps(fx, s(0.5)));
            // floorf
            let tmp = _mm_cvtepi32_ps(_mm_cvttps_epi32(fx));
            let one = _mm_and_ps(_mm_cmpgt_ps(tmp, fx), s(1.0));
            fx = ftz(_mm_sub_ps(tmp, one));
            let k = _mm_cvttps_epi32(fx);
            // polynomial for e^f, f in [-0.5, 0.5]
            let tmp = ftz(_mm_mul_ps(fx, s(0.693359375)));
            let z = ftz(_mm_mul_ps(fx, s(-2.12194440e-4)));
            let mut x = ftz(_mm_sub_ps(x, tmp));
            x = ftz(_mm_sub_ps(x, z));
            let z = ftz(_mm_mul_ps(x, x));
            let mut y = s(P[0]);
            for &p in &P[1..] {
                y = ftz(_mm_mul_ps(y, x));
                y = ftz(_mm_add_ps(y, s(p)));
            }
            y = ftz(_mm_mul_ps(y, z));
            y = ftz(_mm_add_ps(y, x));
            y = ftz(_mm_add_ps(y, s(1.0)));
            // 2^k built by hand
            let pow2k =
                _mm_castsi128_ps(_mm_slli_epi32::<23>(_mm_add_epi32(k, _mm_set1_epi32(127))));
            y = ftz(_mm_mul_ps(y, ftz(pow2k)));
            y = _mm_or_ps(
                _mm_andnot_ps(maxmask, y),
                _mm_and_ps(maxmask, s(f32::INFINITY)),
            );
            y = _mm_andnot_ps(minmask, y);
            let mut out = [0.0f32; 4];
            _mm_storeu_ps(out.as_mut_ptr(), y);
            out
        }
    }
}

/// `esl_sse_expf` on NEON: the SSE version's operations one for one, with SSE's results where
/// the instructions differ (`cvttps2dq` gives `i32::MIN` for NaN and out-of-range values where
/// NEON's conversion saturates).
#[cfg(all(not(x86simd), target_arch = "aarch64"))]
mod expf4_neon {
    use std::arch::aarch64::*;

    // SAFETY (every `unsafe` block below): NEON is mandatory on aarch64, these intrinsics
    // don't touch memory, and the transmutes are between 16-byte plain-data types.

    #[inline(always)]
    fn bits(v: float32x4_t) -> uint32x4_t {
        unsafe { vreinterpretq_u32_f32(v) }
    }

    /// `r` with subnormals flushed to zero of the same sign.
    #[inline(always)]
    fn ftz(r: float32x4_t) -> float32x4_t {
        unsafe {
            let tiny = vcltq_f32(vabsq_f32(r), vdupq_n_f32(f32::MIN_POSITIVE));
            let mag = vandq_u32(tiny, vdupq_n_u32(0x7fff_ffff));
            vreinterpretq_f32_u32(vbicq_u32(bits(r), mag))
        }
    }

    /// `_mm_cvttps_epi32`: truncation, `i32::MIN` for NaN and values out of range.
    #[inline(always)]
    fn cvtt(f: float32x4_t) -> int32x4_t {
        unsafe {
            let ok = vcltq_f32(vabsq_f32(f), vdupq_n_f32(2147483648.0));
            vbslq_s32(ok, vcvtq_s32_f32(f), vdupq_n_s32(i32::MIN))
        }
    }

    /// [`super::sse_expf4`] with NEON intrinsics.
    #[allow(clippy::excessive_precision)] // the constants as Easel writes them
    pub fn sse_expf4(x: [f32; 4]) -> [f32; 4] {
        const P: [f32; 6] = [
            1.9875691500E-4,
            1.3981999507E-3,
            8.3334519073E-3,
            4.1665795894E-2,
            1.6666665459E-1,
            5.0000001201E-1,
        ];
        unsafe {
            let s = |v: f32| vdupq_n_f32(v);
            let x = ftz(std::mem::transmute::<[f32; 4], float32x4_t>(x));
            let maxmask = vcgtq_f32(x, s(88.3762626647949));
            let minmask = vcleq_f32(x, s(-88.3762626647949));
            let mut fx = ftz(vmulq_f32(x, s(std::f64::consts::LOG2_E as f32)));
            fx = ftz(vaddq_f32(fx, s(0.5)));
            // floorf
            let tmp = vcvtq_f32_s32(cvtt(fx));
            let one = vandq_u32(vcgtq_f32(tmp, fx), bits(s(1.0)));
            fx = ftz(vsubq_f32(tmp, vreinterpretq_f32_u32(one)));
            let k = cvtt(fx);
            // polynomial for e^f, f in [-0.5, 0.5]
            let tmp = ftz(vmulq_f32(fx, s(0.693359375)));
            let z = ftz(vmulq_f32(fx, s(-2.12194440e-4)));
            let mut x = ftz(vsubq_f32(x, tmp));
            x = ftz(vsubq_f32(x, z));
            let z = ftz(vmulq_f32(x, x));
            let mut y = s(P[0]);
            for &p in &P[1..] {
                y = ftz(vmulq_f32(y, x));
                y = ftz(vaddq_f32(y, s(p)));
            }
            y = ftz(vmulq_f32(y, z));
            y = ftz(vaddq_f32(y, x));
            y = ftz(vaddq_f32(y, s(1.0)));
            // 2^k built by hand
            let pow2k = vreinterpretq_f32_s32(vshlq_n_s32::<23>(vaddq_s32(k, vdupq_n_s32(127))));
            y = ftz(vmulq_f32(y, ftz(pow2k)));
            y = vbslq_f32(maxmask, s(f32::INFINITY), y);
            y = vreinterpretq_f32_u32(vbicq_u32(bits(y), minmask));
            std::mem::transmute::<float32x4_t, [f32; 4]>(y)
        }
    }
}

impl OProfile {
    /// `p7_oprofile_Convert`: the striped profile of `gm`, with its mode, target length and
    /// scores. Costs time and memory in proportion to M times Kp.
    pub fn convert(gm: &Profile) -> OProfile {
        let m = gm.m;
        let abc = gm.abc;
        let (k, kp) = (abc.k(), abc.kp());

        // ---- MSV: 1/3-bit units, base offset 190 (mf_conversion) ----
        let nq = nqb(m);
        let mut max = 0.0f32;
        for x in 0..k {
            let row = &gm.rsc[x * (m + 1) * 2..(x + 1) * (m + 1) * 2];
            let mut best = row[0];
            for &v in &row[1..] {
                if v > best {
                    best = v;
                }
            }
            max = if max > best { max } else { best };
        }
        let scale_b = (3.0 / std::f64::consts::LN_2) as f32;
        let base_b = 190u8;
        let bias_b = unbiased_byteify(scale_b, -max);
        let mut rbv = vec![0u8; kp * nq * 16];
        for x in 0..kp {
            for q in 0..nq {
                for z in 0..16 {
                    let kk = q + 1 + z * nq;
                    rbv[(x * nq + q) * 16 + z] = if kk <= m {
                        biased_byteify(scale_b, bias_b, gm.msc(kk, x))
                    } else {
                        255
                    };
                }
            }
        }
        let tbm_b = unbiased_byteify(
            scale_b,
            logf(ftz(2.0 / ftz(m as i32 as f32 * (m as i32 + 1) as f32))),
        );
        let tec_b = unbiased_byteify(scale_b, logf(0.5));
        let tjb_b = unbiased_byteify(scale_b, logf(ftz(3.0 / (gm.l as i32 + 3) as f32)));

        // sf_conversion: ((127 + bias) -sat rbv) ^ 127, which as signed bytes is rbv - bias
        let nsb = nq + EXTRA_SB;
        let mut sbv = vec![0u8; kp * nsb * 16];
        let top = (bias_b as u32 + 127) as u8;
        for x in 0..kp {
            for q in 0..nsb {
                for z in 0..16 {
                    let r = rbv[(x * nq + q % nq) * 16 + z];
                    sbv[(x * nsb + q) * 16 + z] = top.saturating_sub(r) ^ 127;
                }
            }
        }

        // ---- Viterbi filter: 1/500-bit units, base offset 12000 (vf_conversion) ----
        let nq = nqw(m);
        let scale_w = (500.0 / std::f64::consts::LN_2) as f32;
        let w = |sc: f32| wordify(scale_w, sc);
        let mut rwv = vec![0i16; kp * nq * 8];
        for x in 0..kp {
            for q in 0..nq {
                for z in 0..8 {
                    let kk = q + 1 + z * nq;
                    rwv[(x * nq + q) * 8 + z] = if kk <= m { w(gm.msc(kk, x)) } else { -32768 };
                }
            }
        }
        // the seven per-q transitions in p7o order: (profile index, k offset, cap)
        const TRANS: [(usize, usize, i16); 7] = [
            (ts::BM, 1, 0),
            (ts::MM, 1, 0),
            (ts::IM, 1, 0),
            (ts::DM, 1, 0),
            (ts::MD, 0, 0),
            (ts::MI, 0, 0),
            (ts::II, 0, -1), // an II cost of 0 is not allowed
        ];
        let mut twv = vec![0i16; 8 * nq * 8];
        let mut j = 0;
        for q in 0..nq {
            let kk = q + 1;
            for &(tg, off, cap) in &TRANS {
                let kb = kk - off;
                for z in 0..8 {
                    let i = kb + z * nq;
                    let val = if i < m { w(gm.tsc[i][tg]) } else { -32768 };
                    twv[j * 8 + z] = val.min(cap);
                }
                j += 1;
            }
        }
        for q in 0..nq {
            let kk = q + 1;
            for z in 0..8 {
                let i = kk + z * nq;
                twv[j * 8 + z] = if i < m { w(gm.tsc[i][ts::DD]) } else { -32768 };
            }
            j += 1;
        }
        // specials; N, C and J loops are 0 under the -3 nat approximation
        let mut xw = [[0i16; 2]; 4];
        xw[xs::E][oxs::LOOP] = w(gm.xsc[xs::E][xs::LOOP]);
        xw[xs::E][oxs::MOVE] = w(gm.xsc[xs::E][xs::MOVE]);
        xw[xs::N][oxs::MOVE] = w(gm.xsc[xs::N][xs::MOVE]);
        xw[xs::C][oxs::MOVE] = w(gm.xsc[xs::C][xs::MOVE]);
        xw[xs::J][oxs::MOVE] = w(gm.xsc[xs::J][xs::MOVE]);
        // bound for lazy-F DD evaluation; the int result is stored in an int16 (wrapping)
        let mut ddbound_w: i16 = -32768;
        for kk in 2..m.saturating_sub(1) {
            let ddtmp = w(gm.tsc[kk][ts::DD]) as i32 + w(gm.tsc[kk + 1][ts::DM]) as i32
                - w(gm.tsc[kk + 1][ts::BM]) as i32;
            ddbound_w = (ddbound_w as i32).max(ddtmp) as i16;
        }

        // ---- Forward/Backward: probabilities (fb_conversion) ----
        let nq = nqf(m);
        let mut rfv = vec![0f32; kp * nq * 4];
        for x in 0..kp {
            for q in 0..nq {
                for z in 0..4 {
                    let kk = q + 1 + z * nq;
                    let sc = if kk <= m {
                        gm.msc(kk, x)
                    } else {
                        f32::NEG_INFINITY
                    };
                    rfv[(x * nq + q) * 4 + z] = sc;
                }
            }
        }
        let mut tfv = vec![0f32; 8 * nq * 4];
        let mut j = 0;
        for q in 0..nq {
            let kk = q + 1;
            for &(tg, off, _) in &TRANS {
                let kb = kk - off;
                for z in 0..4 {
                    let i = kb + z * nq;
                    let sc = if i < m {
                        gm.tsc[i][tg]
                    } else {
                        f32::NEG_INFINITY
                    };
                    tfv[j * 4 + z] = sc;
                }
                j += 1;
            }
        }
        for q in 0..nq {
            let kk = q + 1;
            for z in 0..4 {
                let i = kk + z * nq;
                let sc = if i < m {
                    gm.tsc[i][ts::DD]
                } else {
                    f32::NEG_INFINITY
                };
                tfv[j * 4 + z] = sc;
            }
            j += 1;
        }
        sse_expf_all(&mut rfv);
        sse_expf_all(&mut tfv);
        let mut xf = [[0f32; 2]; 4];
        for s in 0..4 {
            xf[s][oxs::LOOP] = expf(gm.xsc[s][xs::LOOP]);
            xf[s][oxs::MOVE] = expf(gm.xsc[s][xs::MOVE]);
        }

        OProfile {
            abc,
            m,
            mode: gm.mode,
            l: gm.l,
            nj: gm.nj,
            max_length: gm.max_length,
            rbv,
            sbv,
            tbm_b,
            tec_b,
            tjb_b,
            scale_b,
            base_b,
            bias_b,
            rwv,
            twv,
            xw,
            scale_w,
            base_w: 12000,
            ddbound_w,
            ncj_roundoff: 0.0,
            rf4: to_f4(&rfv),
            tf4: to_f4(&tfv),
            fb: Default::default(),
            rfv,
            tfv,
            xf,
        }
    }

    /// Replace the Forward match odds (`rfv`, striped) and everything built from them; nhmmer
    /// reparameterises them for each hit's composition (`p7_oprofile_UpdateFwdEmissionScores`).
    ///
    /// # Panics
    ///
    /// If `rfv.len()` differs from `self.rfv.len()`.
    pub fn set_rfv(&mut self, rfv: &[f32]) {
        self.rfv.copy_from_slice(rfv);
        for (v, c) in self.rf4.iter_mut().zip(rfv.as_chunks::<4>().0) {
            *v = F4::from_array(*c);
        }
        self.fb = Default::default();
    }

    /// MSV match cost of code `x` at node `k` (1..=M), read from the striped layout.
    ///
    /// # Panics
    ///
    /// If `k` is 0, or `k` or `x` is past the end of the layout.
    #[inline]
    pub fn rb(&self, k: usize, x: usize) -> u8 {
        let nq = nqb(self.m);
        let (q, z) = ((k - 1) % nq, (k - 1) / nq);
        self.rbv[(x * nq + q) * 16 + z]
    }

    /// SSV match score byte of code `x` at node `k` (1..=M).
    ///
    /// # Panics
    ///
    /// If `k` is 0, or `k` or `x` is past the end of the layout.
    #[inline]
    pub fn sb(&self, k: usize, x: usize) -> u8 {
        let nq = nqb(self.m);
        let (q, z) = ((k - 1) % nq, (k - 1) / nq);
        self.sbv[(x * (nq + EXTRA_SB) + q) * 16 + z]
    }

    /// Viterbi match score of code `x` at node `k` (1..=M).
    ///
    /// # Panics
    ///
    /// If `k` is 0, or `k` or `x` is past the end of the layout.
    #[inline]
    pub fn rw(&self, k: usize, x: usize) -> i16 {
        let nq = nqw(self.m);
        let (q, z) = ((k - 1) % nq, (k - 1) / nq);
        self.rwv[(x * nq + q) * 8 + z]
    }

    /// Viterbi transition score `t` ([`ots`]) of the striped slot for node `k` (1..=M): `BM`,
    /// `MM`, `IM` and `DM` are the transitions into node k, `MD`, `MI`, `II` and `DD` those out
    /// of it; -32768 where the transition doesn't exist.
    ///
    /// # Panics
    ///
    /// If `k` is 0, `k` is past the end of the layout, or `t > 7`.
    #[inline]
    pub fn tw(&self, k: usize, t: usize) -> i16 {
        let nq = nqw(self.m);
        let (q, z) = ((k - 1) % nq, (k - 1) / nq);
        if t == ots::DD {
            self.twv[(7 * nq + q) * 8 + z]
        } else {
            self.twv[(q * 7 + t) * 8 + z]
        }
    }

    /// `p7_oprofile_ReconfigLength`: MSV's NCJ move cost and the other filters' N, C, J
    /// transitions, for a target of length `l`.
    pub fn reconfig_length(&mut self, l: usize) {
        self.reconfig_msv_length(l);
        self.reconfig_rest_length(l);
    }

    /// `p7_oprofile_ReconfigMSVLength`: MSV's N, C and J move cost ([`OProfile::tjb_b`]) for a
    /// target of length `l`.
    pub fn reconfig_msv_length(&mut self, l: usize) {
        self.tjb_b = unbiased_byteify(self.scale_b, logf(ftz(3.0 / (l as i32 + 3) as f32)));
    }

    /// `p7_oprofile_ReconfigRestLength`: the Viterbi and Forward/Backward N, C and J
    /// transitions for a target of length `l`, which [`OProfile::l`] then records.
    pub fn reconfig_rest_length(&mut self, l: usize) {
        let (pmove, ploop) = length_probs(self.nj, l);
        let mv = wordify(self.scale_w, logf(pmove));
        for s in [xs::N, xs::C, xs::J] {
            self.xf[s] = [pmove, ploop];
            self.xw[s][oxs::MOVE] = mv;
        }
        self.l = l;
    }

    /// `p7_oprofile_ReconfigMultihit`: switch to multihit (E to J allowed, `nj` = 1) and
    /// reconfigure for target length `l`.
    pub fn reconfig_multihit(&mut self, l: usize) {
        self.xf[xs::E] = [0.5, 0.5];
        self.nj = 1.0;
        let v = wordify(self.scale_w, crate::float::NEG_LN2_F32);
        self.xw[xs::E] = [v, v];
        self.reconfig_length(l);
    }

    /// `p7_oprofile_ReconfigUnihit`: switch to unihit (no E to J, `nj` = 0) and reconfigure
    /// for target length `l`. HMMER's domain definition processes each domain this way.
    pub fn reconfig_unihit(&mut self, l: usize) {
        self.xf[xs::E] = [1.0, 0.0];
        self.nj = 0.0;
        self.xw[xs::E] = [0, -32768];
        self.reconfig_length(l);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sse_expf_edges() {
        assert_eq!(sse_expf(f32::NEG_INFINITY), 0.0);
        assert_eq!(sse_expf(0.0), 1.0);
        assert_eq!(sse_expf(100.0), f32::INFINITY);
        assert_eq!(sse_expf(-88.0), 0.0); // 2^-127 * y is subnormal: flushed
        let rel = (sse_expf(-1.0) - (-1.0f32).exp()).abs() / (-1.0f32).exp();
        assert!(rel < 1e-6);
    }

    /// All 2^32 inputs (a few minutes): `cargo test --release --lib -- --ignored expf4_all`.
    #[test]
    #[ignore]
    fn sse_expf4_all_inputs() {
        for hi in 0..=u32::MAX >> 2 {
            let x = [0, 1, 2, 3].map(|z| f32::from_bits(hi << 2 | z));
            let got = sse_expf4(x);
            for z in 0..4 {
                assert_eq!(
                    got[z].to_bits(),
                    sse_expf(x[z]).to_bits(),
                    "{:08x}",
                    x[z].to_bits()
                );
            }
        }
    }

    #[test]
    fn sse_expf4_is_sse_expf_in_every_lane() {
        // every 251st bit pattern (all signs, exponents, NaNs, subnormals), then [-100, 100]
        // finely and the edges
        let mut v: Vec<f32> = (0..=u32::MAX).step_by(251).map(f32::from_bits).collect();
        v.extend((-1_000_000..=1_000_000).map(|i| i as f32 * 1e-4));
        v.extend([
            0.0,
            -0.0,
            f32::INFINITY,
            f32::NEG_INFINITY,
            f32::NAN,
            88.376_26,
            -88.376_26,
            f32::MIN_POSITIVE,
            -f32::MIN_POSITIVE,
            f32::MAX,
            f32::MIN,
        ]);
        for c in v.chunks(4) {
            let mut x = [0.0f32; 4];
            x[..c.len()].copy_from_slice(c);
            let got = sse_expf4(x);
            for z in 0..4 {
                let want = sse_expf(x[z]);
                assert_eq!(
                    got[z].to_bits(),
                    want.to_bits(),
                    "expf({:e}) [{:08x}]",
                    x[z],
                    x[z].to_bits()
                );
            }
        }
    }

    #[test]
    fn byteify_and_wordify() {
        let scale_b = (3.0 / std::f64::consts::LN_2) as f32;
        assert_eq!(unbiased_byteify(scale_b, 0.5f32.ln()), 3);
        assert_eq!(unbiased_byteify(scale_b, f32::NEG_INFINITY), 255);
        assert_eq!(biased_byteify(scale_b, 17, f32::NEG_INFINITY), 255);
        assert_eq!(biased_byteify(scale_b, 17, 0.0), 17);
        let scale_w = (500.0 / std::f64::consts::LN_2) as f32;
        assert_eq!(wordify(scale_w, f32::NEG_INFINITY), -32768);
        assert_eq!(wordify(scale_w, 1e9), 32767);
        assert_eq!(wordify(scale_w, -std::f32::consts::LN_2), -500);
    }

    #[test]
    fn stripe_counts() {
        assert_eq!((nqb(1), nqw(1), nqf(1)), (2, 2, 2));
        assert_eq!((nqb(149), nqw(149), nqf(149)), (10, 19, 38));
    }
}
