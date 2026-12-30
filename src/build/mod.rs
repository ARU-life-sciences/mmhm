//! Profile HMM construction from multiple sequence alignments: HMMER 3.4's `hmmbuild`
//! (`p7_Builder`), giving the same models bit for bit.
//!
//! The steps, in the order hmmbuild runs them:
//!
//! - [`msa::MsaFile`] reads Stockholm, Pfam and aligned FASTA alignments as Easel does, with its
//!   format and alphabet guessing and its error messages, into digital [`msa::Msa`]s.
//! - [`Builder::build`] runs `p7_Builder` on one alignment: relative weights, fragment marking,
//!   the choice of match columns, counts, the effective sequence number, the prior, annotation
//!   and E-value calibration ([`calibrate`]). [`BuildOpts`] holds hmmbuild's options, with its
//!   defaults.
//! - [`write::hmm_ascii`] writes the model as HMMER3/f text, as hmmbuild saves it.
//!
//! [`model`], [`prior`] and [`calibrate`] hold the individual steps, for callers who need one of
//! them alone (for example position-based weights, [`model::pb_weights`]).
//!
//! A [`Builder`] is single-threaded; hmmbuild's parallelism is one builder per thread. The
//! models do not depend on the thread count or on the order in which they are built, because
//! the calibration's random number generator is reseeded for every model (unless the seed is
//! 0).
//!
//! # Example
//!
//! A model built from a small Stockholm alignment with hmmbuild's defaults, then written as
//! HMMER 3 text. The statistics are those `hmmbuild --dna` gives for the same alignment.
//!
//! ```
//! use mmhm::Alphabet;
//! use mmhm::build::msa::MsaFile;
//! use mmhm::build::write::hmm_ascii;
//! use mmhm::build::{BuildOpts, Builder};
//!
//! # fn main() -> Result<(), String> {
//! let sto = b"# STOCKHOLM 1.0
//! #=GF ID tiny
//! seq1 ACGTACGTACGTAC
//! seq2 ACGTTCGTACG-AC
//! seq3 ACGAACGTAC-TAC
//! seq4 ACGTACCTACGTAC
//! //
//! ";
//! let mut afp = MsaFile::from_bytes(sto.to_vec(), None, None, Some(Alphabet::Dna))
//!     .map_err(|e| e.to_string())?;
//! let mut msa = afp.read().map_err(|e| e.to_string())?.expect("one alignment");
//!
//! let mut builder = Builder::new(afp.abc, &BuildOpts::default());
//! let hmm = builder
//!     .build(&mut msa, "Wed Dec 30 12:00:00 2026")
//!     .map_err(|e| e.to_string())?;
//! assert_eq!((hmm.name.as_str(), hmm.m, hmm.max_length), ("tiny", 14, Some(75)));
//!
//! let text = hmm_ascii(&hmm)?;
//! assert!(text.starts_with("HMMER3/f [3.4 | Aug 2023]\nNAME  tiny\nLENG  14\nMAXL  75\n"));
//! assert!(text.contains("\nSTATS LOCAL MSV       -6.8516  0.79052\n"));
//! assert!(text.contains("\nSTATS LOCAL FORWARD   -2.5478  0.79052\n"));
//! let bytes: Vec<u8> = text.into_bytes(); // for std::fs::write or any io::Write
//! assert!(bytes.ends_with(b"//\n"));
//! # Ok(())
//! # }
//! ```

pub mod calibrate;
pub mod model;
pub mod msa;
pub mod prior;
mod vec;
pub mod write;

use crate::alphabet::Alphabet;
use crate::bg::Bg;
use crate::hmm::{Hmm, tr};
use calibrate::{CalOpts, CalRng};
pub use model::{Effn, Weighting};
use msa::{Msa, cut};
use prior::Prior;

/// How the match (consensus) columns are chosen: hmmbuild's `--fast` or `--hand`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Arch {
    /// `--fast` (the default, `p7_Fastmodelmaker`): a column is a match column when its
    /// weighted fraction of residues, among residues and gaps, is at least
    /// [`BuildOpts::symfrac`]. Missing data (`~`) does not count.
    Fast,
    /// `--hand` (`p7_Handmodelmaker`): the match columns are those the alignment's `#=GC RF`
    /// line marks with a character other than a gap (`.`, `-` or `_`).
    Hand,
}

/// Which prior the parameters are estimated with: hmmbuild's `--pnone`, `--plaplace` or the
/// default.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PriorChoice {
    /// The alphabet's default mixture Dirichlet prior ([`prior::Prior::default_for`]).
    Default,
    /// `--pnone`: no prior; the probabilities are the normalised counts.
    None,
    /// `--plaplace`: a Laplace prior, one pseudocount on every parameter
    /// ([`prior::Prior::laplace`]).
    Laplace,
}

/// hmmbuild's model construction settings; [`Default`] gives HMMER 3.4's defaults.
///
/// Each field names the hmmbuild option it stands for.
///
/// # Examples
///
/// ```
/// use mmhm::build::{Arch, BuildOpts, Weighting};
///
/// // hmmbuild --hand --wnone --seed 7
/// let opts = BuildOpts { arch: Arch::Hand, wgt: Weighting::None, seed: 7, ..BuildOpts::default() };
/// assert_eq!(opts.symfrac, 0.5);
/// ```
#[derive(Clone, Debug)]
pub struct BuildOpts {
    /// `--fast` or `--hand`: how the match columns are chosen. Default [`Arch::Fast`].
    pub arch: Arch,
    /// `--symfrac`: the weighted fraction of residues a column needs to be a match column under
    /// [`Arch::Fast`], from 0 to 1. Default 0.5.
    pub symfrac: f32,
    /// `--fragthresh`: a sequence with at most `fragthresh * alen` residues is a fragment, and
    /// its leading and trailing gaps become missing data. From 0 to 1; default 0.5.
    pub fragthresh: f32,
    /// `--wpb`, `--wnone` or `--wgiven`: the relative sequence weights. Default
    /// [`Weighting::Pb`].
    pub wgt: Weighting,
    /// `--eent`, `--enone` or `--eset`: the effective sequence number. Default
    /// [`Effn::Entropy`].
    pub effn: Effn,
    /// `--ere`: the relative entropy target for [`Effn::Entropy`], in bits per match position;
    /// `None` for 0.59 bits (protein) or 0.62 (DNA/RNA).
    pub ere: Option<f64>,
    /// `--esigma`: the sigma parameter of [`Effn::Entropy`], in bits. The target is at least
    /// `(esigma - log2(2 / (M (M + 1)))) / M` bits per position for a model of `M` match states,
    /// which raises it for short models. Default 45.0.
    pub esigma: f64,
    /// `--pnone` or `--plaplace`: the prior. Default [`PriorChoice::Default`].
    pub prior: PriorChoice,
    /// `--EmL` to `--Eft`: the E-value calibration settings.
    pub cal: CalOpts,
    /// `--seed`: the seed of the calibration's random number generator, which is reseeded for
    /// every model. 0 picks an arbitrary seed once and does not reseed, so the E-value
    /// parameters change from run to run. Default 42.
    pub seed: u32,
    /// `--maxinsertlen`: limits each insert state's I->I count to this many times its M->I
    /// count before parameter estimation, as if no insert were longer. 0 (the default) sets no
    /// limit.
    pub max_insert_len: u32,
    /// `--w_length`: the window length (`MAXL`) of a DNA or RNA model. `None`, or 0, computes it
    /// from [`BuildOpts::w_beta`]. Protein models have none.
    pub w_len: Option<usize>,
    /// `--w_beta`: the tail mass at which the window length of a DNA or RNA model is set
    /// ([`model::max_length`]); 0 sets it to 4 times the model length. Default 1e-7.
    pub w_beta: f64,
}

impl Default for BuildOpts {
    fn default() -> Self {
        BuildOpts {
            arch: Arch::Fast,
            symfrac: 0.5,
            fragthresh: 0.5,
            wgt: Weighting::Pb,
            effn: Effn::Entropy,
            ere: None,
            esigma: 45.0,
            prior: PriorChoice::Default,
            cal: CalOpts::default(),
            seed: 42,
            max_insert_len: 0,
            w_len: None,
            w_beta: 1e-7,
        }
    }
}

/// A model builder for one alphabet: HMMER's `P7_BUILDER`, with its settings, prior, null
/// model and random number generator.
///
/// A builder builds one model at a time ([`Builder::build`]); hmmbuild uses one per worker
/// thread. The random number generator is reseeded before each model (unless
/// [`BuildOpts::seed`] is 0), so a model does not depend on what the builder built before.
pub struct Builder {
    abc: Alphabet,
    opts: BuildOpts,
    prior: Option<Prior>,
    bg: Bg,
    rng: CalRng,
    re_target: f64,
}

/// Why a model could not be built: the message hmmbuild puts after `build failed: `, and
/// whether `p7_Fastmodelmaker` first printed `hmm construction error during trace counting` (it
/// does when no column is a match column under --fast).
///
/// Its [`Display`](std::fmt::Display) gives both lines, as hmmbuild prints them (without the
/// `build failed: ` prefix).
#[derive(Debug)]
pub struct BuildError {
    /// The reason, as hmmbuild prints it after `build failed: `.
    pub msg: String,
    /// Whether hmmbuild prints `hmm construction error during trace counting` on the line
    /// before (no column reached [`BuildOpts::symfrac`] under [`Arch::Fast`]).
    pub trace_counting: bool,
}

impl From<String> for BuildError {
    fn from(msg: String) -> Self {
        BuildError {
            msg,
            trace_counting: false,
        }
    }
}

impl std::fmt::Display for BuildError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.trace_counting {
            writeln!(f, "hmm construction error during trace counting")?;
        }
        write!(f, "{}", self.msg)
    }
}

impl std::error::Error for BuildError {}

/// `esl_strchop`: drops trailing whitespace.
fn chop(s: &str) -> String {
    s.trim_end_matches(|c: char| c.is_ascii_whitespace() || c == '\x0b')
        .to_string()
}

impl Builder {
    /// A builder for alignments in `abc` with the settings `opts`.
    ///
    /// The prior and the relative entropy target are chosen here, and the random number
    /// generator is seeded with [`BuildOpts::seed`].
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::Alphabet;
    /// use mmhm::build::{BuildOpts, Builder};
    ///
    /// let builder = Builder::new(Alphabet::Amino, &BuildOpts::default());
    /// assert_eq!(builder.bg().f.len(), 20);
    /// ```
    pub fn new(abc: Alphabet, opts: &BuildOpts) -> Builder {
        let prior = match opts.prior {
            PriorChoice::None => None,
            PriorChoice::Laplace => Some(Prior::laplace(abc)),
            PriorChoice::Default => Some(Prior::default_for(abc)),
        };
        let re_target = opts.ere.unwrap_or(match abc {
            Alphabet::Amino => 0.59,
            Alphabet::Dna | Alphabet::Rna => 0.62,
        });
        Builder {
            abc,
            opts: opts.clone(),
            prior,
            bg: Bg::new(abc),
            rng: CalRng::new(opts.seed),
            re_target,
        }
    }

    /// The null model, with the alphabet's background frequencies (`re/pos` in hmmbuild's
    /// table is measured against them).
    pub fn bg(&self) -> &Bg {
        &self.bg
    }

    /// The calibrated model for `msa`, as HMMER's `p7_Builder` makes it.
    ///
    /// The model takes its name, accession and description from `msa` (`#=GF ID`, `AC`, `DE`),
    /// with trailing white space removed, and its Pfam cutoffs from `#=GF GA`, `TC` and `NC`.
    /// `msa.name` should be set: hmmbuild names an unnamed alignment after its file, and an
    /// unnamed one here gives a model with an empty name. `ctime` is the text of the model's
    /// `DATE` line (hmmbuild writes C's `ctime()` format, e.g. `Wed Dec 30 12:00:00 2026`).
    ///
    /// `msa` is changed as HMMER changes it: its weights are set ([`BuildOpts::wgt`]), the
    /// leading and trailing gaps of fragments become missing data (`~`), and its RF line marks
    /// the match columns (`x`) and the insert columns (`.`).
    ///
    /// The model is calibrated ([`calibrate::calibrate`]), so it has E-value parameters
    /// ([`Hmm::evparams`]). Calibration dominates the cost for small models: with the default
    /// [`CalOpts`] it scores 200 random sequences of length 200 with the MSV filter, 200 with
    /// Viterbi and 200 of length 100 with Forward. A DNA or RNA model also gets its window
    /// length ([`Hmm::max_length`]). All on the calling thread.
    ///
    /// # Errors
    ///
    /// A [`BuildError`] with hmmbuild's message when:
    /// - the alignment has `#=GC MM` (model mask) annotation, which mmhm does not support;
    /// - a sequence has missing data (`~`) other than at its ends;
    /// - position-based weights are asked for more than 50,000 sequences (HMMER subsamples
    ///   them, which mmhm does not);
    /// - no column is a match column: under [`Arch::Fast`] none reaches
    ///   [`BuildOpts::symfrac`] ([`BuildError::trace_counting`] is set); under [`Arch::Hand`]
    ///   the alignment has no `#=GC RF` line, or the line marks no column;
    /// - entropy weighting or calibration fails to converge (HMMER's "internal failure in
    ///   entropy weighting algorithm", "failed to determine msv mu" and the like).
    ///
    /// # Panics
    ///
    /// In debug builds, if `msa.abc` is not the builder's alphabet. If `msa`'s public fields
    /// are inconsistent with each other (see [`Msa`]).
    ///
    /// # Examples
    ///
    /// `--hand`: the match columns are those the RF line marks; without an RF line the build
    /// fails as hmmbuild's does.
    ///
    /// ```
    /// use mmhm::Alphabet;
    /// use mmhm::build::msa::MsaFile;
    /// use mmhm::build::{Arch, BuildOpts, Builder};
    ///
    /// let sto = b"# STOCKHOLM 1.0
    /// #=GF ID tiny
    /// seq1    ACGTACGTACGTAC
    /// seq2    ACGTTCGTACG-AC
    /// #=GC RF xxxxxxx..xxxxx
    /// //
    /// ";
    /// let opts = BuildOpts { arch: Arch::Hand, ..BuildOpts::default() };
    /// let mut builder = Builder::new(Alphabet::Dna, &opts);
    ///
    /// let mut afp = MsaFile::from_bytes(sto.to_vec(), None, None, Some(Alphabet::Dna)).unwrap();
    /// let mut msa = afp.read().unwrap().unwrap();
    /// let hmm = builder.build(&mut msa, "Wed Dec 30 12:00:00 2026").unwrap();
    /// assert_eq!(hmm.m, 12);
    /// assert!(hmm.evparams.is_some());
    ///
    /// let afa = b">seq1\nACGTACGTACGTAC\n>seq2\nACGTTCGTACG-AC\n".to_vec();
    /// let mut afp = MsaFile::from_bytes(afa, None, None, Some(Alphabet::Dna)).unwrap();
    /// let mut msa = afp.read().unwrap().unwrap();
    /// msa.name = Some("tiny".to_string());
    /// let err = builder.build(&mut msa, "").unwrap_err();
    /// assert_eq!(err.msg, "Alignment tiny has no reference annotation line");
    /// ```
    pub fn build(&mut self, msa: &mut Msa, ctime: &str) -> Result<Hmm, BuildError> {
        let o = &self.opts;
        debug_assert_eq!(msa.abc, self.abc);
        if msa.mm.is_some() {
            return Err(format!(
                "alignment {} has #=GC MM (model mask) annotation, which mmhm does not support",
                msa.name.as_deref().unwrap_or("")
            )
            .into());
        }
        model::validate(msa)?;
        let checksum = msa.checksum();
        match o.wgt {
            Weighting::None => msa.wgt.iter_mut().for_each(|w| *w = 1.0),
            Weighting::Given => {}
            Weighting::Pb => model::pb_weights(msa, o.arch == Arch::Hand)?,
        }
        msa.mark_fragments_old(o.fragthresh as f64);
        let name = msa.name.clone().unwrap_or_default();
        let mut hmm = match o.arch {
            Arch::Fast => {
                let ma = model::fast_matassign(msa, o.symfrac);
                model::matassign2hmm(msa, &ma).ok_or_else(|| BuildError {
                    msg: format!(
                        "Alignment {name} has no consensus columns w/ > {}% residues - can't build a model.",
                        (100.0 * o.symfrac) as i32
                    ),
                    trace_counting: true,
                })?
            }
            Arch::Hand => {
                let ma = model::hand_matassign(msa)
                    .ok_or_else(|| format!("Alignment {name} has no reference annotation line"))?;
                model::matassign2hmm(msa, &ma).ok_or_else(|| {
                    format!(
                        "Alignment {name} has no annotated consensus columns - can't build a model."
                    )
                })?
            }
        };
        if o.max_insert_len > 0 {
            let mil = o.max_insert_len as f32;
            for i in 1..hmm.m {
                let cap = mil * hmm.t[i][tr::MI];
                // ESL_MIN(t[II], cap)
                let ii = hmm.t[i][tr::II];
                hmm.t[i][tr::II] = if ii < cap { ii } else { cap };
            }
        }
        model::effective_seqnumber(
            &mut hmm,
            &self.bg,
            self.prior.as_ref(),
            o.effn,
            self.re_target,
            o.esigma,
        )?;
        model::parameter_estimation(&mut hmm, self.prior.as_ref());

        // annotate
        hmm.name = chop(&name);
        hmm.acc = msa.acc.as_deref().map(chop);
        hmm.desc = msa.desc.as_deref().map(chop);
        hmm.ctime = Some(ctime.to_string());
        model::set_composition(&mut hmm);
        model::set_consensus(&mut hmm);
        let pair =
            |a: usize, b: usize| msa.cutoff[a].map(|x| (x, msa.cutoff[b].unwrap_or(-99999.0)));
        hmm.cutoffs.ga = pair(cut::GA1, cut::GA2);
        hmm.cutoffs.tc = pair(cut::TC1, cut::TC2);
        hmm.cutoffs.nc = pair(cut::NC1, cut::NC2);

        hmm.evparams = Some(calibrate::calibrate(
            &hmm,
            &mut self.bg,
            &mut self.rng,
            &o.cal,
        )?);

        if self.abc.is_nucleic() {
            hmm.max_length = Some(match o.w_len {
                Some(w) if w > 0 => w,
                _ if o.w_beta == 0.0 => hmm.m * 4,
                _ => model::max_length(&hmm, o.w_beta),
            });
        }
        hmm.checksum = Some(checksum);
        Ok(hmm)
    }

    /// The mean relative entropy of `hmm`'s match emissions to this builder's null model, in
    /// bits per position (`p7_MeanMatchRelativeEntropy`; the `re/pos` column of hmmbuild's
    /// table).
    pub fn mean_relative_entropy(&self, hmm: &Hmm) -> f64 {
        model::mean_match_relative_entropy(hmm, &self.bg)
    }
}
