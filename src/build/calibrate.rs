//! E-value calibration (`evalues.c`): lambda from the model's mean relative entropy, the
//! MSV and Viterbi Gumbel locations and the Forward exponential tail, each fitted to the
//! scores of random sequences drawn from the background with Easel's generator, reseeded for
//! every model as hmmbuild does, so that the results are reproducible and HMMER's.
//!
//! [`calibrate`] is `p7_Calibrate`; [`Builder::build`](super::Builder::build) calls it for
//! every model. It is public for callers who change a model's parameters and need new
//! E-value parameters ([`crate::hmm::EvParams`]), as the `STATS LOCAL` lines of a `.hmm`
//! file hold them.

use super::model::mean_match_relative_entropy;
use super::vec::{exp, log};
use crate::bg::Bg;
use crate::dp::fwdback::{FMatrix, FwdJob, forward_batch};
use crate::dp::{FilterScore, Filters};
use crate::hmm::{EvParams, Hmm};
use crate::oprofile::OProfile;
use crate::profile::{Mode, Profile};
use crate::rng::Rng;

// eslCONST_LOG2 and eslCONST_PI: the same doubles as std's
const LOG2: f64 = std::f64::consts::LN_2;
const PI: f64 = std::f64::consts::PI;

/// The calibration settings: hmmbuild's `--EmL` to `--Eft`. [`Default`] gives HMMER's.
///
/// The cost of [`calibrate`] is about `emn * eml` residues through the MSV filter,
/// `evn * evl` through Viterbi and `efn * efl` through Forward.
#[derive(Clone, Copy, Debug)]
pub struct CalOpts {
    /// `--EmL`: the length of the random sequences for the MSV Gumbel location fit. Default
    /// 200.
    pub eml: usize,
    /// `--EmN`: the number of random sequences for the MSV Gumbel location fit. Default 200.
    pub emn: usize,
    /// `--EvL`: the length of the random sequences for the Viterbi Gumbel location fit.
    /// Default 200.
    pub evl: usize,
    /// `--EvN`: the number of random sequences for the Viterbi Gumbel location fit. Default
    /// 200.
    pub evn: usize,
    /// `--EfL`: the length of the random sequences for the Forward exponential tail fit.
    /// Default 100.
    pub efl: usize,
    /// `--EfN`: the number of random sequences for the Forward exponential tail fit. Default
    /// 200.
    pub efn: usize,
    /// `--Eft`: the tail mass (between 0 and 1) the Forward exponential tail is fitted to.
    /// Default 0.04.
    pub eft: f64,
}

impl Default for CalOpts {
    fn default() -> Self {
        CalOpts {
            eml: 200,
            emn: 200,
            evl: 200,
            evn: 200,
            efl: 100,
            efn: 200,
            eft: 0.04,
        }
    }
}

/// `esl_rnd_FChoose` over fixed probabilities, with the thresholds `sum / norm` computed
/// once (the same doubles Easel computes on every call).
struct Chooser {
    thresh: Vec<f64>,
}

impl Chooser {
    fn new(p: &[f32]) -> Chooser {
        let mut norm = 0.0f64;
        for &x in p {
            norm += x as f64;
        }
        let mut sum = 0.0f64;
        let thresh = p
            .iter()
            .map(|&x| {
                sum += x as f64;
                sum / norm
            })
            .collect();
        Chooser { thresh }
    }

    /// `esl_rsq_xfIID`: `l` residues (no sentinels).
    fn iid(&self, r: &mut Rng, l: usize, dsq: &mut Vec<u8>) {
        dsq.clear();
        for _ in 0..l {
            let roll = r.random();
            let x = self
                .thresh
                .iter()
                .position(|&t| roll < t)
                .expect("esl_rnd_FChoose: probabilities don't sum to one");
            dsq.push(x as u8);
        }
    }
}

/// `esl_gumbel_FitCompleteLoc`: the maximum likelihood location for a known lambda.
fn gumbel_fit_loc(x: &[f64], lambda: f64) -> f64 {
    let mut esum = 0.0;
    for &xi in x {
        esum += exp(-lambda * xi);
    }
    -log(esum / x.len() as f64) / lambda
}

/// `lawless416`: the ML equation for lambda and its derivative.
fn lawless416(x: &[f64], lambda: f64) -> (f64, f64) {
    let (mut esum, mut xesum, mut xxesum, mut xsum) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for &xi in x {
        xsum += xi;
        xesum += xi * exp(-lambda * xi);
        xxesum += xi * xi * exp(-lambda * xi);
        esum += exp(-lambda * xi);
    }
    let n = x.len() as f64;
    let f = (1.0 / lambda) - (xsum / n) + (xesum / esum);
    let df = ((xesum / esum) * (xesum / esum)) - (xxesum / esum) - (1.0 / (lambda * lambda));
    (f, df)
}

/// `esl_gumbel_FitComplete`: maximum likelihood mu and lambda.
fn gumbel_fit(x: &[f64]) -> Option<(f64, f64)> {
    let n = x.len();
    if n <= 1 {
        return None;
    }
    // esl_stats_DMean's variance
    let (mut sum, mut sqsum) = (0.0f64, 0.0f64);
    for &xi in x {
        sum += xi;
        sqsum += xi * xi;
    }
    let nf = n as f64;
    let variance = ((sqsum - sum * sum / nf) / (nf - 1.0)).abs();
    let tol = 1e-5;
    let mut lambda = PI / (6.0 * variance).sqrt();
    let mut i = 0;
    while i < 100 {
        let (fx, dfx) = lawless416(x, lambda);
        if fx.abs() < tol {
            break;
        }
        lambda -= fx / dfx;
        if lambda <= 0.0 {
            lambda = 0.001;
        }
        i += 1;
    }
    if i == 100 {
        let mut left = 0.0f64;
        let mut right = PI / (6.0 * variance).sqrt();
        let (mut fx, _) = lawless416(x, lambda);
        while fx > 0.0 {
            right *= 2.0;
            if right > 1000.0 {
                return None;
            }
            fx = lawless416(x, right).0;
        }
        let mut mid = 0.0;
        let mut j = 0;
        while j < 100 {
            mid = (left + right) / 2.0;
            let (fx, _) = lawless416(x, mid);
            if fx.abs() < tol {
                break;
            }
            if fx > 0.0 {
                left = mid;
            } else {
                right = mid;
            }
            j += 1;
        }
        if j == 100 {
            return None;
        }
        lambda = mid;
    }
    let mut esum = 0.0;
    for &xi in x {
        esum += exp(-lambda * xi);
    }
    let mu = -log(esum / nf) / lambda;
    Some((mu, lambda))
}

/// The random number generator a builder carries (`bld->r`), reseeded before each model
/// unless the seed is 0.
pub struct CalRng {
    rng: Rng,
    reseed: bool,
}

impl CalRng {
    /// `esl_randomness_CreateFast(seed)`; seed 0 picks an arbitrary seed and turns reseeding
    /// off, as in HMMER.
    pub fn new(seed: u32) -> CalRng {
        if seed == 0 {
            let t = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_or(1, |d| d.as_nanos() as u64);
            let s = ((t ^ (t >> 32) ^ std::process::id() as u64) as u32).max(1);
            CalRng {
                rng: Rng::new(s),
                reseed: false,
            }
        } else {
            CalRng {
                rng: Rng::new(seed),
                reseed: true,
            }
        }
    }
}

/// How many of p7_Tau's samples go through Forward together.
const TAU_BATCH: usize = 32;

/// `p7_Calibrate`: the model's E-value parameters. `bg` is the worker's null model (its
/// length is changed).
///
/// The three lambdas are the same value, `log(2) + 1.44 / (M H)` for a model of `M` match
/// states whose mean match relative entropy is `H` bits. The locations (`msv_mu`, `vit_mu`)
/// and `fwd_tau` are fitted to the scores of random sequences drawn from `bg`'s residue
/// frequencies with `cr`, which is first reseeded unless it was made with seed 0. The model
/// is configured in local multihit mode, as for hmmsearch. The work runs on the calling
/// thread; its size is set by `o` ([`CalOpts`]).
///
/// # Errors
///
/// HMMER's "failed to determine msv mu", "failed to determine vit mu" or "failed to
/// determine fwd tau" when a fit has one sample or fewer (`o.emn`, `o.evn` or `o.efn` below
/// 2), a Forward score is out of range, or the Gumbel fit for tau does not converge.
///
/// # Panics
///
/// If `bg`'s residue frequencies are all zero or hold a NaN.
///
/// # Examples
///
/// ```
/// use mmhm::build::calibrate::{CalOpts, CalRng, calibrate};
/// use mmhm::{Bg, HmmReader};
///
/// # let path = "tests/data/fetch/mixed_abc.hmm";
/// let text = std::fs::read(path).unwrap();
/// let hmm = HmmReader::new(&text[..]).read().unwrap().unwrap();
/// let mut bg = Bg::new(hmm.alphabet);
/// let ev = calibrate(&hmm, &mut bg, &mut CalRng::new(42), &CalOpts::default()).unwrap();
/// assert_eq!((ev.msv_lambda, ev.vit_lambda), (ev.fwd_lambda, ev.fwd_lambda));
/// assert!(ev.msv_mu < 0.0 && ev.fwd_tau < 0.0);
/// ```
pub fn calibrate(hmm: &Hmm, bg: &mut Bg, cr: &mut CalRng, o: &CalOpts) -> Result<EvParams, String> {
    if cr.reseed {
        cr.rng.reinit();
    }
    let r = &mut cr.rng;
    let gm = Profile::config(hmm, bg, o.evl, Mode::Local);
    let mut om = OProfile::convert(&gm);
    let mut filters = Filters::new(&om);
    let chooser = Chooser::new(&bg.f);
    let mut dsq = Vec::with_capacity(o.eml.max(o.evl).max(o.efl));

    // p7_Lambda
    let h = mean_match_relative_entropy(hmm, bg);
    let lambda = LOG2 + 1.44 / (hmm.m as f64 * h);

    // p7_MSVMu
    let maxsc = (255 - om.base_b as i32) as f32 / om.scale_b;
    om.reconfig_length(o.eml);
    bg.set_length(o.eml);
    let mut xv = Vec::with_capacity(o.emn.max(o.evn).max(o.efn));
    for _ in 0..o.emn {
        chooser.iid(r, o.eml, &mut dsq);
        let nullsc = bg.null_one(o.eml);
        let sc = match filters.msv(&om, &dsq) {
            FilterScore::Score(s) => s,
            FilterScore::Overflow => maxsc,
            FilterScore::Undecided => unreachable!("the MSV filter always decides"),
        };
        xv.push((sc - nullsc) as f64 / LOG2);
    }
    if xv.len() <= 1 {
        return Err("failed to determine msv mu".into());
    }
    let mmu = gumbel_fit_loc(&xv, lambda);

    // p7_ViterbiMu
    let maxsc = ((32767.0 - om.base_w as f64) / om.scale_w as f64) as f32;
    om.reconfig_length(o.evl);
    bg.set_length(o.evl);
    xv.clear();
    for _ in 0..o.evn {
        chooser.iid(r, o.evl, &mut dsq);
        let nullsc = bg.null_one(o.evl);
        let sc = match filters.vit(&om, &dsq) {
            FilterScore::Score(s) => s,
            FilterScore::Overflow => maxsc,
            FilterScore::Undecided => unreachable!("the Viterbi filter always decides"),
        };
        xv.push((sc - nullsc) as f64 / LOG2);
    }
    if xv.len() <= 1 {
        return Err("failed to determine vit mu".into());
    }
    let vmu = gumbel_fit_loc(&xv, lambda);

    // p7_Tau: the samples drawn in HMMER's order, then scored TAU_BATCH at a time
    // (`forward_batch` gives each the bits `forward` does)
    om.reconfig_length(o.efl);
    bg.set_length(o.efl);
    xv.clear();
    let mut mxs: Vec<FMatrix> = (0..TAU_BATCH.min(o.efn))
        .map(|_| FMatrix::default())
        .collect();
    let mut seqs: Vec<Vec<u8>> = vec![Vec::with_capacity(o.efl); mxs.len()];
    let mut left = o.efn;
    while left > 0 {
        let n = left.min(TAU_BATCH);
        left -= n;
        for s in &mut seqs[..n] {
            chooser.iid(r, o.efl, s);
        }
        let mut jobs: Vec<FwdJob> = seqs[..n]
            .iter()
            .zip(mxs.iter_mut())
            .map(|(s, mx)| FwdJob {
                dsq: s,
                xf: om.xf,
                rf: None,
                mx,
                sc: Ok(0.0),
            })
            .collect();
        forward_batch(&om, &mut jobs, false);
        for j in &jobs {
            let fsc = j.sc.map_err(|_| "failed to determine fwd tau")?;
            let nullsc = bg.null_one(o.efl);
            xv.push((fsc - nullsc) as f64 / LOG2);
        }
    }
    let (gmu, glam) = gumbel_fit(&xv).ok_or("failed to determine fwd tau")?;
    let tailp = o.eft;
    // esl_gumbel_invcdf(1 - tailp, gmu, glam) + log(tailp) / lambda
    let tau = (gmu - (log(-log(1.0 - tailp)) / glam)) + (log(tailp) / lambda);

    let lam = lambda as f32;
    Ok(EvParams {
        msv_mu: mmu as f32,
        msv_lambda: lam,
        vit_mu: vmu as f32,
        vit_lambda: lam,
        fwd_tau: tau as f32,
        fwd_lambda: lam,
    })
}
