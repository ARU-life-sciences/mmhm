//! The score distributions' tails, as Easel computes them (`esl_gumbel.c`, `esl_exponential.c`):
//! MSV and Viterbi scores follow a Gumbel, Forward scores an exponential tail. Doubles
//! throughout; `exp` is glibc's, as in the C, and its subnormal results are flushed to zero,
//! as under HMMER's FTZ.
//!
//! The parameters come from a model's `STATS LOCAL` lines ([`crate::hmm::EvParams`]), and the
//! score is in bits. HMMER turns a Forward bit score into a log P-value with [`exp_logsurv`]
//! and an E-value with [`evalue`]:
//!
//! ```
//! use mmhm::evd::{evalue, exp_logsurv};
//!
//! // 30 bits against globins4's Forward tail (tau -4.1637, lambda 0.70957), 45 targets
//! let lnp = exp_logsurv(30.0, -4.1637, 0.70957);
//! assert!((lnp - -24.2415).abs() < 1e-3);
//! let e = evalue(lnp, 45.0);
//! assert!(e > 1e-10 && e < 1e-8);
//! ```

use crate::float::{ftz64, log};

/// `exp(x)` as HMMER gets it: glibc's, flushed to zero when subnormal.
#[inline]
pub fn exp(x: f64) -> f64 {
    ftz64(x.exp())
}

/// An E-value as HMMER computes it from a log P-value: `exp(lnP) * Z`, flushed to zero when
/// subnormal (HMMER prints `0` for these, not `1.9e-320`).
#[inline]
pub fn evalue(lnp: f64, z: f64) -> f64 {
    ftz64(exp(lnp) * z)
}

/// `eslSMALLX1`: below this, 1 - e^-x is taken as x.
const SMALLX1: f64 = 5e-9;

/// `esl_gumbel_surv`: P(S > x) for a Gumbel with location `mu`, scale `lambda`.
pub fn gumbel_surv(x: f64, mu: f64, lambda: f64) -> f64 {
    let y = lambda * (x - mu);
    let ey = -exp(-y);
    if ey.abs() < SMALLX1 {
        -ey
    } else {
        1.0 - exp(ey)
    }
}

/// `esl_gumbel_invsurv`: the score x at which P(S > x) = `p` (nhmmer's long-target filters
/// turn their P-value thresholds into scores with it). For p < 5e-9, `log(-log(1-p))` is
/// taken as `(p^p - 1) / p`, as Easel does.
pub fn gumbel_invsurv(p: f64, mu: f64, lambda: f64) -> f64 {
    let log_part = if p < SMALLX1 {
        (ftz64(std::hint::black_box(p).powf(p)) - 1.0) / p
    } else {
        log(-log(1.0 - p))
    };
    ftz64(mu - ftz64(log_part / lambda))
}

/// `esl_exp_surv`: P(S > x) for an exponential tail starting at `mu`.
pub fn exp_surv(x: f64, mu: f64, lambda: f64) -> f64 {
    if x < mu {
        return 1.0;
    }
    exp(-lambda * (x - mu))
}

/// `esl_exp_logsurv`: log P(S > x) for an exponential tail starting at `mu`.
pub fn exp_logsurv(x: f64, mu: f64, lambda: f64) -> f64 {
    if x < mu {
        return 0.0;
    }
    -lambda * (x - mu)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tails() {
        assert_eq!(gumbel_surv(f64::INFINITY, -9.0, 0.7), 0.0);
        assert_eq!(gumbel_surv(f64::NEG_INFINITY, -9.0, 0.7), 1.0);
        assert_eq!(exp_surv(-5.0, -4.0, 0.7), 1.0);
        assert_eq!(exp_logsurv(-5.0, -4.0, 0.7), 0.0);
        assert_eq!(exp_logsurv(6.0, -4.0, 0.5), -5.0);
        // the small-x branch: -ey, not 1 - exp(ey)
        let p = gumbel_surv(40.0, 0.0, 0.7);
        assert_eq!(p, (-28.0f64).exp());
        // subnormal E-values are zero, as under FTZ (seen with TE models: 1.9e-320 vs 0)
        assert_eq!(evalue(-736.0, 200.0), 0.0);
        assert!(evalue(-700.0, 200.0) > 0.0);
    }
}
