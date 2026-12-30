//! Dynamic programming: the filters and the alignment algorithms.
//!
//! Each algorithm has a plain node-order version (`*_scalar`), written to be read against
//! HMMER's C and used as the oracle in tests, and vector versions that must agree with it.
//! The integer filters (SSV, MSV, Viterbi) give the same scores at any vector width, because
//! every DP cell is computed by the same saturating operations whatever the layout; only the
//! float algorithms are tied to HMMER's 4-lane order.
//!
//! The parts for library users, all on an [`crate::OProfile`] and an unpadded digital
//! sequence ([`crate::seqfile::Seq::dsq`]):
//! - [`Filters`]: the MSV and Viterbi filters on the widest vectors the CPU has, scores in nats
//!   ([`FilterScore`]);
//! - [`fwdback`]: Forward and Backward ([`fwdback::forward`], [`fwdback::backward`]) and their
//!   matrix [`fwdback::FMatrix`];
//! - [`decoding`]: posterior decoding of a Forward and Backward pair;
//! - [`optacc`]: the optimal accuracy alignment from the posteriors, as a [`crate::trace::Trace`];
//! - [`stotrace`]: a sampled traceback; [`null2`]: the null2 bias correction.
//!
//! The other modules are the vector kernels and nhmmer's long-target filters, public for the
//! crate's own pipelines, tests and benchmarks; they are hidden from the documentation.
//!
//! Scoring one sequence with Forward, as hmmsearch does before its null2 correction:
//!
//! ```
//! use mmhm::dp::fwdback::{FMatrix, forward};
//! use mmhm::{Bg, HmmReader, Mode, OProfile, Profile, seqfile};
//!
//! # let (hmm_path, fasta) = ("tests/data/models/globins4.hmm", "tests/data/seqs/globins45.fa");
//! let hmm = HmmReader::open(hmm_path)?.read()?.expect("a model");
//! let seq = &seqfile::read_fasta(fasta, hmm.alphabet)?[0]; // MYG_ESCGI
//! let mut bg = Bg::new(hmm.alphabet);
//! let gm = Profile::config(&hmm, &bg, 100, Mode::Local);
//! let mut om = OProfile::convert(&gm);
//! let l = seq.dsq.len();
//! bg.set_length(l);
//! om.reconfig_length(l);
//! let fwd = forward(&om, &seq.dsq, &mut FMatrix::new(), false).expect("in range");
//! let bits = (fwd - bg.null_one(l)) / std::f32::consts::LN_2;
//! // hmmsearch's table: score 215.6 plus bias 2.9 for MYG_ESCGI
//! assert!((bits - 218.5).abs() < 0.1);
//! # Ok::<(), mmhm::Error>(())
//! ```

// the vector filters and their layouts: public for src/pipeline/longtarget.rs, tests/ and
// examples/bench_filters.rs; use Filters
#[cfg(x86simd)]
#[doc(hidden)]
pub mod avx2;
// SSV on AVX-512BW: public for tests/filters_avx2.rs; use Filters
#[cfg(x86simd)]
#[doc(hidden)]
pub mod avx512;
pub mod decoding;
#[cfg(x86simd)]
pub(crate) mod expf8;
// the 4-lane float vector of the Forward/Backward kernels: public for src/align,
// src/domaindef, src/pipeline, src/press and OProfile's hidden fields; not API
#[doc(hidden)]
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
// nhmmer's long-target filters and windows: public for src/pipeline/longtarget.rs,
// src/cm/p7filter.rs and tests/longtarget_vector.rs; filter-stage plumbing, not API
#[doc(hidden)]
pub mod longtarget;
// node-order MSV/SSV, the oracle for the vector filters (tests/filters_avx2.rs,
// examples/bench_filters.rs) and Filters' fallback; use Filters
#[doc(hidden)]
pub mod msv;
pub mod null2;
pub mod optacc;
// nhmmer's SSV scan, vectorised: public for src/pipeline/longtarget.rs, src/cm/p7filter.rs
// and tests/longtarget_vector.rs; not API
#[doc(hidden)]
pub mod ssvlt;
pub mod stotrace;
// the portable 16-byte filters: public for src/pipeline/longtarget.rs and
// tests/longtarget_vector.rs; use Filters
#[doc(hidden)]
pub mod striped16;
#[cfg(test)]
pub(crate) mod testrand;
// 128-bit vectors for striped16 and ssvlt; not API
#[doc(hidden)]
pub mod vec16;
// node-order Viterbi filter, the oracle for the vector filters (tests/filters_avx2.rs,
// examples/bench_filters.rs) and Filters' fallback; use Filters
#[doc(hidden)]
pub mod vit;

/// Result of a score filter, as HMMER's status code and score.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum FilterScore {
    /// `eslOK`: a score in nats (subtract the null1 score and divide by ln 2 for bits).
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
/// space: AVX2 where available, else striped 16 bytes wide in portable code (NEON on Apple
/// silicon, SSE2 on older x86), or node order if `MMHM_SCALAR` is set; SSV on AVX-512BW if
/// asked for with `MMHM_AVX512`. Every choice gives the same scores.
///
/// One `Filters` serves one model: build it once, then run it on any number of targets, with
/// the [`crate::OProfile`] reconfigured for each target's length. Its methods take `&mut self`
/// for the scratch space, so each thread needs its own (clone it).
///
/// # Examples
///
/// ```
/// use mmhm::dp::{FilterScore, Filters};
/// use mmhm::{Bg, HmmReader, Mode, OProfile, Profile, seqfile};
///
/// # let (hmm_path, fasta) = ("tests/data/models/globins4.hmm", "tests/data/seqs/globins45.fa");
/// let hmm = HmmReader::open(hmm_path)?.read()?.unwrap();
/// let seqs = seqfile::read_fasta(fasta, hmm.alphabet)?;
/// let mut bg = Bg::new(hmm.alphabet);
/// let mut om = OProfile::convert(&Profile::config(&hmm, &bg, 100, Mode::Local));
/// let mut filters = Filters::new(&om);
/// for seq in &seqs {
///     let l = seq.dsq.len();
///     bg.set_length(l);
///     om.reconfig_length(l);
///     let msv = filters.msv(&om, &seq.dsq).score().unwrap();
///     let bits = (msv - bg.null_one(l)) / std::f32::consts::LN_2;
///     assert!(bits > 20.0, "{}: every globin passes MSV", seq.name);
///     let vit = filters.vit(&om, &seq.dsq);
///     assert!(matches!(vit, FilterScore::Score(_) | FilterScore::Overflow));
/// }
/// # Ok::<(), mmhm::Error>(())
/// ```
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

    // public for tests/filters_avx2.rs, not API
    #[doc(hidden)]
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

    /// `p7_MSVFilter` (SSV first, then MSV if SSV can't decide): the MSV score of `dsq`
    /// (digital, unpadded) in nats, never [`FilterScore::Undecided`]. `om` must be in a local
    /// mode and configured for `dsq`'s length.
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

    /// `p7_ViterbiFilter`: the Viterbi filter score of `dsq` (digital, unpadded) in nats, never
    /// [`FilterScore::Undecided`]. `om` must be in a local mode and configured for `dsq`'s
    /// length.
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
