//! Profile HMM construction from multiple sequence alignments: HMMER 3.4's `hmmbuild`
//! (`p7_Builder`), giving the same models bit for bit.
//!
//! [`msa`] reads Stockholm and aligned FASTA as Easel does; [`Builder::build`] runs
//! `p7_Builder`'s steps (weights, fragments, architecture, counts, effective sequence number,
//! priors, annotation, calibration); [`write::hmm_ascii`] writes the HMMER3/f text.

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

/// Model architecture (`--fast`, `--hand`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Arch {
    Fast,
    Hand,
}

/// Which prior (`--pnone`, `--plaplace`, else the alphabet's default).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PriorChoice {
    Default,
    None,
    Laplace,
}

/// hmmbuild's model construction settings, with HMMER's defaults.
#[derive(Clone, Debug)]
pub struct BuildOpts {
    pub arch: Arch,
    pub symfrac: f32,
    pub fragthresh: f32,
    pub wgt: Weighting,
    pub effn: Effn,
    /// `--ere`: the relative entropy target; else 0.59 bits (protein) or 0.62 (DNA/RNA).
    pub ere: Option<f64>,
    pub esigma: f64,
    pub prior: PriorChoice,
    pub cal: CalOpts,
    pub seed: u32,
    /// `--maxinsertlen` (0: none).
    pub max_insert_len: u32,
    /// `--w_length`.
    pub w_len: Option<usize>,
    /// `--w_beta`.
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

/// A model builder for one alphabet (`P7_BUILDER` with its own null model and random number
/// generator); one per worker thread.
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
#[derive(Debug)]
pub struct BuildError {
    pub msg: String,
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

/// `esl_strchop`: drops trailing whitespace.
fn chop(s: &str) -> String {
    s.trim_end_matches(|c: char| c.is_ascii_whitespace() || c == '\x0b')
        .to_string()
}

impl Builder {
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

    /// The null model (its background frequencies are what `re/pos` is measured against).
    pub fn bg(&self) -> &Bg {
        &self.bg
    }

    /// `p7_Builder`: the calibrated model for `msa`, which must be named. `msa` is changed as
    /// HMMER changes it (weights set, fragments marked, RF set to the match columns). `ctime`
    /// is the model's DATE.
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

    /// `p7_MeanMatchRelativeEntropy` of a built model against this builder's null model.
    pub fn mean_relative_entropy(&self, hmm: &Hmm) -> f64 {
        model::mean_match_relative_entropy(hmm, &self.bg)
    }
}
