//! The search pipeline (`p7_pipeline.c`): reporting and inclusion thresholds, the filter
//! P-value cutoffs, and the per-query workspace that [`search`] runs each target through.

pub mod longtarget;
pub mod ltstream;
mod matpool;
pub mod nhmmscan;
pub mod scan;
pub mod search;

use crate::hmm::Hmm;

/// Which of a model's Pfam cutoffs set every threshold (`--cut_ga`, `--cut_nc`, `--cut_tc`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cutoff {
    Ga,
    Nc,
    Tc,
}

/// A threshold: by E-value, or by bit score (`-T` and friends).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Thresh {
    E(f64),
    T(f64),
}

/// hmmsearch's options that change results. The defaults are HMMER's.
#[derive(Clone, Debug)]
pub struct Options {
    /// Report sequences (`-E` / `-T`).
    pub rep: Thresh,
    /// Report domains (`--domE` / `--domT`).
    pub domrep: Thresh,
    /// Include sequences (`--incE` / `--incT`).
    pub inc: Thresh,
    /// Include domains (`--incdomE` / `--incdomT`).
    pub incdom: Thresh,
    /// `--cut_ga` / `--cut_nc` / `--cut_tc`: take every threshold from the model.
    pub cutoff: Option<Cutoff>,
    /// `-Z`: the number of comparisons for E-values (default: the number of targets).
    pub z: Option<f64>,
    /// `--domZ`: the number of significant targets for domain E-values (default: the number
    /// of reported targets).
    pub dom_z: Option<f64>,
    /// `--max`: no filters (F1 = F2 = F3 = 1, no bias filter).
    pub max: bool,
    /// `--F1`, `--F2`, `--F3` (each capped at 1.0, as HMMER does). `None` = default.
    pub f1: Option<f64>,
    pub f2: Option<f64>,
    pub f3: Option<f64>,
    /// `--nobias`: no composition bias filter.
    pub nobias: bool,
    /// `--nonull2`: no null2 score correction.
    pub nonull2: bool,
    /// `--seed`: the RNG seed of domain definition; 0 = one arbitrary seed, never reset.
    pub seed: u32,
}

impl Default for Options {
    fn default() -> Options {
        Options {
            rep: Thresh::E(10.0),
            domrep: Thresh::E(10.0),
            inc: Thresh::E(0.01),
            incdom: Thresh::E(0.01),
            cutoff: None,
            z: None,
            dom_z: None,
            max: false,
            f1: None,
            f2: None,
            f3: None,
            nobias: false,
            nonull2: false,
            seed: 42,
        }
    }
}

/// The thresholds and filter settings of one query, after `p7_pipeline_Create` and
/// `p7_pli_NewModelThresholds` (`P7_PIPELINE`'s threshold fields).
#[derive(Clone, Debug)]
pub struct Thresholds {
    pub rep: Thresh,
    pub domrep: Thresh,
    pub inc: Thresh,
    pub incdom: Thresh,
    /// The model's cutoffs set the flags as hits are found, not after all targets.
    pub use_bit_cutoffs: bool,
    pub f1: f64,
    pub f2: f64,
    pub f3: f64,
    pub do_biasfilter: bool,
    pub do_null2: bool,
    /// `-Z` / `--domZ` when given; otherwise set from the targets.
    pub z: Option<f64>,
    pub dom_z: Option<f64>,
}

impl Thresholds {
    /// `p7_pipeline_Create` then `p7_pli_NewModelThresholds` for `hmm`. Fails, as hmmsearch
    /// does, when a cutoff option asks for cutoffs the model doesn't have.
    pub fn new(o: &Options, hmm: &Hmm) -> crate::Result<Thresholds> {
        let (mut rep, mut domrep, mut inc, mut incdom) = (o.rep, o.domrep, o.inc, o.incdom);
        if let Some(c) = o.cutoff {
            let (cut, what) = match c {
                Cutoff::Ga => (hmm.cutoffs.ga, "GA"),
                Cutoff::Nc => (hmm.cutoffs.nc, "NC"),
                Cutoff::Tc => (hmm.cutoffs.tc, "TC"),
            };
            let Some((t1, t2)) = cut else {
                return Err(crate::Error::Input(format!(
                    "{what} bit thresholds unavailable on model {}",
                    hmm.name
                )));
            };
            rep = Thresh::T(t1 as f64);
            inc = Thresh::T(t1 as f64);
            domrep = Thresh::T(t2 as f64);
            incdom = Thresh::T(t2 as f64);
        }
        let cap = |f: Option<f64>, d: f64| f.map_or(d, |v| v.min(1.0));
        let (mut f1, mut f2, mut f3) = (cap(o.f1, 0.02), cap(o.f2, 1e-3), cap(o.f3, 1e-5));
        let mut do_biasfilter = true;
        if o.max {
            do_biasfilter = false;
            (f1, f2, f3) = (1.0, 1.0, 1.0);
        }
        if o.nobias {
            do_biasfilter = false;
        }
        Ok(Thresholds {
            rep,
            domrep,
            inc,
            incdom,
            use_bit_cutoffs: o.cutoff.is_some(),
            f1,
            f2,
            f3,
            do_biasfilter,
            do_null2: !o.nonull2,
            z: o.z,
            dom_z: o.dom_z,
        })
    }

    /// `p7_pli_TargetReportable` (protein: E-values scaled by `z`).
    pub fn target_reportable(&self, score: f32, lnp: f64, z: f64) -> bool {
        pass(self.rep, score, lnp, z)
    }

    /// `p7_pli_TargetIncludable`.
    pub fn target_includable(&self, score: f32, lnp: f64, z: f64) -> bool {
        pass(self.inc, score, lnp, z)
    }

    /// `p7_pli_DomainReportable`.
    pub fn domain_reportable(&self, score: f32, lnp: f64, dom_z: f64) -> bool {
        pass(self.domrep, score, lnp, dom_z)
    }

    /// `p7_pli_DomainIncludable`.
    pub fn domain_includable(&self, score: f32, lnp: f64, dom_z: f64) -> bool {
        pass(self.incdom, score, lnp, dom_z)
    }

    /// Sequence hits sort by -lnP when inclusion is by E-value, else by score.
    pub fn inc_by_e(&self) -> bool {
        matches!(self.inc, Thresh::E(_))
    }
}

fn pass(t: Thresh, score: f32, lnp: f64, z: f64) -> bool {
    match t {
        Thresh::E(e) => crate::evd::evalue(lnp, z) <= e,
        Thresh::T(t) => score as f64 >= t,
    }
}
