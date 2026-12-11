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
pub mod f4;
#[cfg(x86simd)]
pub(crate) mod f8;
pub mod fwdback;
#[cfg(x86simd)]
pub(crate) mod fwdpair;
pub mod longtarget;
pub mod msv;
pub mod null2;
pub mod optacc;
pub mod ssvlt;
pub mod stotrace;
#[cfg(test)]
pub(crate) mod testrand;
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
/// space: AVX2 where available (unless `MMHM_SCALAR` is set), else node order (MSV on
/// [`msv::NodeRows`], which the compiler vectorizes, unless `MMHM_SCALAR` is set); SSV on
/// AVX-512BW if asked for with `MMHM_AVX512` (see [`avx512`] for why not by default).
#[derive(Clone)]
pub struct Filters {
    #[cfg(x86simd)]
    avx2: Option<(avx2::Avx2Profile, Vec<avx2::V32>)>,
    #[cfg(x86simd)]
    avx512: Option<avx512::Avx512Ssv>,
    rows: Option<msv::NodeRows>,
    /// The Viterbi rows, built on first use when `rows` is (few targets reach Viterbi).
    vit_rows: Option<(vit::VitRows, vit::VitDp)>,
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
                rows: (!on && !scalar).then(|| msv::NodeRows::new(om)),
                vit_rows: None,
            }
        }
        #[cfg(not(x86simd))]
        {
            Filters {
                rows: (!scalar).then(|| msv::NodeRows::new(om)),
                vit_rows: None,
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
            rows: None,
            vit_rows: None,
        }
    }

    /// Whether the filters run on vectors of their own (built by [`new`](Self::new)), so that
    /// the profile's byte and word scores (`rbv`, `sbv`, `rwv`, `twv`) are no longer read.
    pub fn vectorized(&self) -> bool {
        #[cfg(x86simd)]
        {
            self.avx2.is_some()
        }
        #[cfg(not(x86simd))]
        {
            false
        }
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
        if let Some(r) = &mut self.rows {
            return msv::msv_filter_rows(om, r, dsq);
        }
        msv::msv_filter_scalar(om, dsq)
    }

    /// `p7_ViterbiFilter`.
    pub fn vit(&mut self, om: &crate::OProfile, dsq: &[u8]) -> FilterScore {
        #[cfg(x86simd)]
        if let Some((p, dp)) = &mut self.avx2 {
            return avx2::vit_filter(om, p, dsq, dp);
        }
        if self.rows.is_some() {
            let (r, d) = self
                .vit_rows
                .get_or_insert_with(|| (vit::VitRows::new(om), vit::VitDp::default()));
            return vit::vit_filter_rows(om, r, d, dsq);
        }
        vit::vit_filter_scalar(om, dsq)
    }
}
