//! Dynamic programming: the filters and the alignment algorithms.
//!
//! Each algorithm has a plain node-order version (`*_scalar`), written to be read against
//! HMMER's C and used as the oracle in tests, and vector versions that must agree with it.
//! The integer filters (SSV, MSV, Viterbi) give the same scores at any vector width, because
//! every DP cell is computed by the same saturating operations whatever the layout; only the
//! float algorithms are tied to HMMER's 4-lane order.

#[cfg(target_arch = "x86_64")]
pub mod avx2;
pub mod decoding;
pub mod f4;
pub mod fwdback;
pub mod msv;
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
