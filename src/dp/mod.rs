//! Dynamic programming: the filters and the alignment algorithms.
//!
//! Each algorithm has a plain node-order version (`*_scalar`), written to be read against
//! HMMER's C and used as the oracle in tests, and vector versions that must agree with it.
//! The integer filters (SSV, MSV, Viterbi) give the same scores at any vector width, because
//! every DP cell is computed by the same saturating operations whatever the layout; only the
//! float algorithms are tied to HMMER's 4-lane order.

#[cfg(x86simd)]
pub mod avx2;
#[cfg(x86simd)]
pub mod avx512;
pub mod decoding;
#[cfg(x86simd)]
pub(crate) mod expf8;
pub mod f4;
#[cfg(x86simd)]
pub(crate) mod f8;
pub mod fwdback;
#[cfg(test)]
pub(crate) mod fwdback_ref;
#[cfg(test)]
mod fwdback_tests;
#[cfg(x86simd)]
pub(crate) mod fwdpair;
pub mod longtarget;
pub mod msv;
pub mod null2;
pub mod optacc;
pub mod ssvlt;
pub mod stotrace;
pub mod striped16;
#[cfg(test)]
pub(crate) mod testrand;
pub mod vec16;
pub mod vit;

/// Result of a score filter, as HMMER's status code and score.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum FilterScore {
    /// `eslOK`: a score in nats.
    Score(f32),
    /// `eslERANGE`: the limited-precision score overflowed; the target passes (score +inf).
    Overflow,
    /// `eslENORESULT` (SSV only): the shortcut can't decide; run the full MSV filter.
    Undecided,
}

impl FilterScore {
    /// HMMER's status code (`eslOK`, `eslERANGE`, `eslENORESULT`).
    pub fn status(self) -> i32 {
        match self {
            FilterScore::Score(_) => 0,
            FilterScore::Overflow => 16,
            FilterScore::Undecided => 19,
        }
    }

    /// The score HMMER reports: +inf on overflow, `None` when undecided.
    pub fn score(self) -> Option<f32> {
        match self {
            FilterScore::Score(s) => Some(s),
            FilterScore::Overflow => Some(f32::INFINITY),
            FilterScore::Undecided => None,
        }
    }
}

/// The MSV and Viterbi filters at the widest vector width this CPU has, with their scratch
/// space: AVX2 where available, else striped 16 bytes wide in portable code ([`striped16`]:
/// NEON on Apple silicon, SSE2 on older x86), or node order if `MMHM_SCALAR` is set; SSV on
/// AVX-512BW if asked for with `MMHM_AVX512` (see [`avx512`] for why not by default).
#[derive(Clone)]
pub struct Filters {
    #[cfg(x86simd)]
    avx2: Option<(avx2::Avx2Profile, Vec<avx2::V32>)>,
    #[cfg(x86simd)]
    avx512: Option<avx512::Avx512Ssv>,
    p16: Option<P16>,
}

/// The portable striped filters' scores and scratch.
#[derive(Clone)]
struct P16 {
    bytes: striped16::Profile16,
    words: striped16::VitProfile8,
    msv_dp: Vec<striped16::V16>,
    vit_dp: Vec<striped16::W8>,
}

impl P16 {
    fn new(om: &crate::OProfile) -> P16 {
        P16 {
            bytes: striped16::Profile16::new(om),
            words: striped16::VitProfile8::new(om),
            msv_dp: Vec::new(),
            vit_dp: Vec::new(),
        }
    }
}

impl Filters {
    /// Builds the vectors for `om`. They don't depend on the target length, so `om` can be
    /// reconfigured for each target afterwards.
    pub fn new(om: &crate::OProfile) -> Filters {
        let scalar = std::env::var_os("MMHM_SCALAR").is_some();
        #[cfg(x86simd)]
        {
            let on = avx2::available() && !scalar;
            Filters {
                avx2: on.then(|| (avx2::Avx2Profile::new(om), Vec::new())),
                avx512: (on && avx512::wanted()).then(|| avx512::Avx512Ssv::new(om)),
                p16: (!on && !scalar).then(|| P16::new(om)),
            }
        }
        #[cfg(not(x86simd))]
        {
            Filters {
                p16: (!scalar).then(|| P16::new(om)),
            }
        }
    }

    /// [`new`](Self::new), with SSV on AVX-512BW whatever `MMHM_AVX512` says (for tests).
    /// Panics unless the CPU has AVX2 and AVX-512BW.
    #[cfg(x86simd)]
    pub fn with_avx512_ssv(om: &crate::OProfile) -> Filters {
        assert!(avx2::available() && avx512::available());
        Filters {
            avx2: Some((avx2::Avx2Profile::new(om), Vec::new())),
            avx512: Some(avx512::Avx512Ssv::new(om)),
            p16: None,
        }
    }

    /// Whether the filters run on vectors of their own (built by [`new`](Self::new)), so that
    /// the profile's byte and word scores (`rbv`, `sbv`, `rwv`, `twv`) are no longer read.
    pub fn vectorized(&self) -> bool {
        #[cfg(x86simd)]
        if self.avx2.is_some() {
            return true;
        }
        self.p16.is_some()
    }

    /// `p7_MSVFilter` (SSV first, then MSV if SSV can't decide).
    pub fn msv(&mut self, om: &crate::OProfile, dsq: &[u8]) -> FilterScore {
        #[cfg(x86simd)]
        if let Some((p, dp)) = &mut self.avx2 {
            if let Some(p5) = &self.avx512 {
                return match avx512::ssv_filter(om, p5, dsq) {
                    FilterScore::Undecided => avx2::msv_full(om, p, dsq, dp),
                    r => r,
                };
            }
            return avx2::msv_filter(om, p, dsq, dp);
        }
        if let Some(p) = &mut self.p16 {
            return striped16::msv_filter(om, &p.bytes, dsq, &mut p.msv_dp);
        }
        msv::msv_filter_scalar(om, dsq)
    }

    /// `p7_ViterbiFilter`.
    pub fn vit(&mut self, om: &crate::OProfile, dsq: &[u8]) -> FilterScore {
        #[cfg(x86simd)]
        if let Some((p, dp)) = &mut self.avx2 {
            return avx2::vit_filter(om, p, dsq, dp);
        }
        if let Some(p) = &mut self.p16 {
            return striped16::vit_filter(om, &p.words, dsq, &mut p.vit_dp);
        }
        vit::vit_filter_scalar(om, dsq)
    }
}
