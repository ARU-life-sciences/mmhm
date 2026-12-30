//! The profile-HMM searches (HMMER's `p7_pipeline.c`): hmmsearch, hmmscan, nhmmer and
//! nhmmscan, with HMMER 3.4's filters, scores, E-values, thresholds and hit order.
//!
//! | HMMER program | Entry point | Options | Result |
//! |---|---|---|---|
//! | hmmsearch: one model against protein sequences | [`search::search`] | [`Options`] | [`search::QueryResult`] |
//! | hmmscan: protein sequences against a model database | [`scan::scan`], [`scan::ScanDb`] | [`Options`] | [`scan::Scanned`] |
//! | nhmmer: one DNA/RNA model against long sequences | [`longtarget::nhmmer`], [`ltstream::nhmmer_stream`] | [`longtarget::LongOptions`] | [`longtarget::LongResult`] |
//! | nhmmscan: DNA/RNA sequences against a model database | [`nhmmscan::nhmmscan`], [`nhmmscan::ScanDb`] | [`longtarget::LongOptions`] | [`nhmmscan::ScanResult`] |
//!
//! Every search runs on the current rayon thread pool and gives the hits that HMMER's serial
//! loop (`--cpu 0`) gives, in the same order, whatever the number of threads. Each hit is a
//! [`crate::tophits::Hit`] with its domains ([`crate::domaindef::Domain`]); [`crate::tblout`]
//! writes them as HMMER's `--tblout` and `--domtblout` tables.
//!
//! [`Options`] and [`longtarget::LongOptions`] hold the options that change results, with
//! HMMER's defaults. [`Thresholds`] holds one query's thresholds once a model's cutoffs are
//! applied.

pub mod longtarget;
pub mod ltstream;
mod matpool;
pub mod nhmmscan;
pub mod scan;
pub mod search;

use crate::hmm::Hmm;

/// Which of a model's Pfam bit-score cutoffs sets every threshold (`--cut_ga`, `--cut_nc`,
/// `--cut_tc`).
///
/// Each cutoff is a pair of bit scores on the model's `GA`, `NC` or `TC` line
/// ([`crate::hmm::Hmm::cutoffs`]): the first sets the sequence reporting and inclusion
/// thresholds, the second the domain ones ([`Thresholds::new`]). A model without the pair asked
/// for is an error, raised where HMMER raises it: hmmsearch and nhmmer when the search starts,
/// hmmscan and nhmmscan once a sequence passes that model's first filters.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cutoff {
    /// The gathering threshold (`GA`, `--cut_ga`).
    Ga,
    /// The noise cutoff (`NC`, `--cut_nc`).
    Nc,
    /// The trusted cutoff (`TC`, `--cut_tc`).
    Tc,
}

/// A reporting or inclusion threshold: by E-value or by bit score.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Thresh {
    /// Passes a hit whose E-value is at most this (`-E`, `--domE`, `--incE`, `--incdomE`).
    E(f64),
    /// Passes a hit whose bit score is at least this (`-T`, `--domT`, `--incT`, `--incdomT`).
    T(f64),
}

/// hmmsearch's and hmmscan's options that change results.
///
/// The defaults are HMMER 3.4's: report sequences and domains at E-value 10, include them at
/// E-value 0.01, filter P-values F1 = 0.02, F2 = 1e-3 and F3 = 1e-5, the bias filter and the
/// null2 correction on, and RNG seed 42. nhmmer and nhmmscan take
/// [`longtarget::LongOptions`] instead.
///
/// # Examples
///
/// ```
/// use mmhm::pipeline::{Options, Thresh};
///
/// // hmmsearch -E 1e-5 --incE 1e-10
/// let o = Options {
///     rep: Thresh::E(1e-5),
///     inc: Thresh::E(1e-10),
///     ..Options::default()
/// };
/// assert_eq!(o.domrep, Thresh::E(10.0));
/// assert_eq!(o.seed, 42);
/// ```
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
    /// `--F1`: the MSV filter's P-value threshold (`None`: 0.02). Values above 1.0 count as
    /// 1.0, as in HMMER.
    pub f1: Option<f64>,
    /// `--F2`: the Viterbi filter's P-value threshold (`None`: 1e-3), capped at 1.0.
    pub f2: Option<f64>,
    /// `--F3`: the Forward filter's P-value threshold (`None`: 1e-5), capped at 1.0.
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

/// The thresholds and filter settings of one query, as `p7_pipeline_Create` and
/// `p7_pli_NewModelThresholds` set them (`P7_PIPELINE`'s threshold fields).
///
/// [`Thresholds::new`] makes them from [`Options`] and the query model; nhmmer then sets its
/// own filter defaults (F2 = 3e-3, F3 = 3e-5). The searches use them to filter targets and to
/// flag hits reported and included ([`crate::tophits::TopHits::threshold`]).
#[derive(Clone, Debug)]
pub struct Thresholds {
    /// The sequence reporting threshold ([`Options::rep`], or the model cutoff's first score).
    pub rep: Thresh,
    /// The domain reporting threshold ([`Options::domrep`], or the cutoff's second score).
    pub domrep: Thresh,
    /// The sequence inclusion threshold ([`Options::inc`], or the cutoff's first score).
    pub inc: Thresh,
    /// The domain inclusion threshold ([`Options::incdom`], or the cutoff's second score).
    pub incdom: Thresh,
    /// Whether the thresholds come from a model cutoff (`--cut_*`, HMMER's `use_bit_cutoffs`):
    /// then each hit is flagged reported and included as it is found, not once every target
    /// has been seen.
    pub use_bit_cutoffs: bool,
    /// The MSV filter's P-value threshold (HMMER's `F1`; 1.0 with `--max`).
    pub f1: f64,
    /// The Viterbi filter's P-value threshold (`F2`; 1.0 with `--max`).
    pub f2: f64,
    /// The Forward filter's P-value threshold (`F3`; 1.0 with `--max`).
    pub f3: f64,
    /// Whether the composition bias filter runs (`do_biasfilter`; off with `--max` and
    /// `--nobias`).
    pub do_biasfilter: bool,
    /// Whether scores get the null2 bias correction (`do_null2`; off with `--nonull2`).
    pub do_null2: bool,
    /// `-Z`: the number of comparisons for sequence E-values, when given; otherwise the search
    /// sets it from the targets.
    pub z: Option<f64>,
    /// `--domZ`: the number of significant targets for domain E-values, when given; otherwise
    /// the number of reported targets.
    pub dom_z: Option<f64>,
}

impl Thresholds {
    /// The thresholds of query `hmm` under options `o` (`p7_pipeline_Create` then
    /// `p7_pli_NewModelThresholds`).
    ///
    /// With [`Options::cutoff`], every threshold is taken from the model's cutoff pair by bit
    /// score. The filter thresholds are hmmsearch's (F1 = 0.02, F2 = 1e-3, F3 = 1e-5 unless
    /// set), all 1.0 with `--max`.
    ///
    /// # Errors
    ///
    /// [`crate::Error::Input`] when `o.cutoff` asks for a cutoff the model doesn't have
    /// (`GA bit thresholds unavailable on model NAME`, as hmmsearch says).
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::HmmReader;
    /// use mmhm::pipeline::{Cutoff, Options, Thresh, Thresholds};
    ///
    /// # let path = "tests/data/models/fn3.hmm";
    /// let fn3 = HmmReader::open(path)?.read()?.unwrap();
    /// let o = Options { cutoff: Some(Cutoff::Ga), ..Options::default() };
    /// let th = Thresholds::new(&o, &fn3)?; // fn3's GA line is 8.00 7.20
    /// assert_eq!(th.rep, Thresh::T(8.0));
    /// assert!(th.use_bit_cutoffs);
    ///
    /// # let path = "tests/data/models/globins4.hmm";
    /// let globins = HmmReader::open(path)?.read()?.unwrap();
    /// assert!(Thresholds::new(&o, &globins).is_err()); // no GA line
    /// # Ok::<(), mmhm::Error>(())
    /// ```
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

    /// Whether a target with bit score `score` and natural-log P-value `lnp` passes the
    /// sequence reporting threshold, E-values being `exp(lnp) * z`
    /// (`p7_pli_TargetReportable`; nhmmer passes `z` = 1, its P-values being over the whole
    /// database already).
    pub fn target_reportable(&self, score: f32, lnp: f64, z: f64) -> bool {
        pass(self.rep, score, lnp, z)
    }

    /// Whether a target passes the sequence inclusion threshold, as
    /// [`target_reportable`](Self::target_reportable) (`p7_pli_TargetIncludable`).
    pub fn target_includable(&self, score: f32, lnp: f64, z: f64) -> bool {
        pass(self.inc, score, lnp, z)
    }

    /// Whether a domain with bit score `score` and natural-log P-value `lnp` passes the domain
    /// reporting threshold, E-values being `exp(lnp) * dom_z` (`p7_pli_DomainReportable`).
    pub fn domain_reportable(&self, score: f32, lnp: f64, dom_z: f64) -> bool {
        pass(self.domrep, score, lnp, dom_z)
    }

    /// Whether a domain passes the domain inclusion threshold, as
    /// [`domain_reportable`](Self::domain_reportable) (`p7_pli_DomainIncludable`).
    pub fn domain_includable(&self, score: f32, lnp: f64, dom_z: f64) -> bool {
        pass(self.incdom, score, lnp, dom_z)
    }

    /// Whether sequence inclusion is by E-value ([`Thresh::E`]): then hits sort by P-value,
    /// else by bit score (the sort key HMMER chooses with `inc_by_E`).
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
