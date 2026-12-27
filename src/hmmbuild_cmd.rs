//! `mmhm hmmbuild`: HMMER 3.4's hmmbuild, profile HMMs from multiple sequence alignments
//! (Stockholm or aligned FASTA), written as hmmbuild writes them: the model file byte for
//! byte (apart from each model's DATE line) and the summary (`-o`, else stdout) apart from
//! its CPU time line.

use std::io::Write;
use std::time::Instant;

use clap::Args;
use mmhm::Alphabet;
use mmhm::build::calibrate::CalOpts;
use mmhm::build::msa::{Format, Msa, MsaFile};
use mmhm::build::write::hmm_ascii;
use mmhm::build::{Arch, BuildOpts, Builder, Effn, PriorChoice, Weighting};
use mmhm::cfmt::{f, g};
use mmhm::cm::report::{cpu_time, process_cpu};
use mmhm::hmm::{Hmm, tr};
use mmio::log::{detail, step};
use rayon::prelude::*;

use super::{create, ctime_utc, plural, provenance, threads, write_provenance};

/// An option's value with the text it was given as: HMMER's summary names an option only when
/// that text differs from the option's default text (`esl_opt_IsUsed`), so `--seed 42` is not
/// named but `--seed 042` is.
#[derive(Clone, Debug)]
pub struct Raw<T> {
    pub v: T,
    pub raw: String,
}

fn raw<T>(s: &str, p: impl Fn(&str) -> Result<T, String>) -> Result<Raw<T>, String> {
    p(s).map(|v| Raw {
        v,
        raw: s.to_string(),
    })
}

/// Whether HMMER counts the option as used: given, with other text than the default's.
fn used<T>(o: &Option<Raw<T>>, default: Option<&str>) -> bool {
    o.as_ref().is_some_and(|r| Some(r.raw.as_str()) != default)
}

fn real(s: &str) -> Result<f64, String> {
    s.parse::<f64>().map_err(|e| e.to_string())
}

fn int(s: &str) -> Result<i64, String> {
    s.parse::<i64>().map_err(|e| e.to_string())
}

fn raw_unit(s: &str) -> Result<Raw<f64>, String> {
    raw(s, unit)
}
fn raw_pos_real(s: &str) -> Result<Raw<f64>, String> {
    raw(s, pos_real)
}
fn raw_open_unit(s: &str) -> Result<Raw<f64>, String> {
    raw(s, open_unit)
}
fn raw_popen(s: &str) -> Result<Raw<f64>, String> {
    raw(s, popen_range)
}
fn raw_pextend(s: &str) -> Result<Raw<f64>, String> {
    raw(s, pextend_range)
}
fn raw_pos_int(s: &str) -> Result<Raw<usize>, String> {
    raw(s, pos_int)
}
fn raw_insert_len(s: &str) -> Result<Raw<u32>, String> {
    raw(s, insert_len)
}
fn raw_real(s: &str) -> Result<Raw<f64>, String> {
    raw(s, real)
}
fn raw_int(s: &str) -> Result<Raw<i64>, String> {
    raw(s, int)
}
fn raw_cpu(s: &str) -> Result<Raw<usize>, String> {
    raw(s, |x| x.parse::<usize>().map_err(|e| e.to_string()))
}
fn raw_seed(s: &str) -> Result<Raw<u32>, String> {
    raw(s, |x| x.parse::<u32>().map_err(|e| e.to_string()))
}

fn unit(s: &str) -> Result<f64, String> {
    match s.parse::<f64>() {
        Ok(x) if (0.0..=1.0).contains(&x) => Ok(x),
        Ok(_) => Err("must be in 0..1".into()),
        Err(e) => Err(e.to_string()),
    }
}

fn pos_real(s: &str) -> Result<f64, String> {
    match s.parse::<f64>() {
        Ok(x) if x > 0.0 => Ok(x),
        Ok(_) => Err("must be > 0".into()),
        Err(e) => Err(e.to_string()),
    }
}

fn open_unit(s: &str) -> Result<f64, String> {
    match s.parse::<f64>() {
        Ok(x) if x > 0.0 && x < 1.0 => Ok(x),
        Ok(_) => Err("must be in (0, 1)".into()),
        Err(e) => Err(e.to_string()),
    }
}

fn popen_range(s: &str) -> Result<f64, String> {
    match s.parse::<f64>() {
        Ok(x) if (0.0..0.5).contains(&x) => Ok(x),
        Ok(_) => Err("must be in [0, 0.5)".into()),
        Err(e) => Err(e.to_string()),
    }
}

fn pextend_range(s: &str) -> Result<f64, String> {
    match s.parse::<f64>() {
        Ok(x) if (0.0..1.0).contains(&x) => Ok(x),
        Ok(_) => Err("must be in [0, 1)".into()),
        Err(e) => Err(e.to_string()),
    }
}

fn pos_int(s: &str) -> Result<usize, String> {
    match s.parse::<usize>() {
        Ok(x) if x > 0 => Ok(x),
        Ok(_) => Err("must be > 0".into()),
        Err(e) => Err(e.to_string()),
    }
}

fn insert_len(s: &str) -> Result<u32, String> {
    match s.parse::<u32>() {
        Ok(x) if x >= 5 => Ok(x),
        Ok(_) => Err("must be >= 5".into()),
        Err(e) => Err(e.to_string()),
    }
}

#[derive(Args)]
#[command(
    arg_required_else_help = true,
    before_help = concat!("# mmhm ", env!("CARGO_PKG_VERSION"), ", reimplementing HMMER 3.4 (Aug 2023)")
)]
pub struct HmmbuildArgs {
    /// Output profile HMM file (HMMER3/f)
    pub hmmfile: String,
    /// Input alignment(s): Stockholm or aligned FASTA (gzip, BGZF or zstd compressed too)
    pub msafile: String,

    /// Name the HMM (a single alignment only)
    #[arg(short = 'n', value_name = "NAME", help_heading = "Basic options")]
    pub name: Option<String>,
    /// Write the summary to FILE, not stdout
    #[arg(short = 'o', value_name = "FILE", help_heading = "Basic options")]
    pub output: Option<String>,
    /// Not supported (HMMER's resaved, annotated alignment)
    #[arg(
        short = 'O',
        value_name = "FILE",
        help_heading = "Basic options",
        hide = true
    )]
    pub postmsa: Option<String>,
    /// Don't write the provenance line (#mm {json}) at the top of the -o summary (also
    /// MM_NO_PROVENANCE=1); the model file never has one
    #[arg(long, help_heading = "Basic options")]
    pub no_provenance: bool,

    /// Input alignment is protein
    #[arg(long, help_heading = "Alphabet (else guessed)", conflicts_with_all = ["dna", "rna"])]
    pub amino: bool,
    /// Input alignment is DNA
    #[arg(long, help_heading = "Alphabet (else guessed)", conflicts_with = "rna")]
    pub dna: bool,
    /// Input alignment is RNA
    #[arg(long, help_heading = "Alphabet (else guessed)")]
    pub rna: bool,

    /// Match columns are those with at least symfrac residues [default]
    #[arg(long, help_heading = "Model construction", conflicts_with = "hand")]
    pub fast: bool,
    /// Match columns are those the RF line marks
    #[arg(long, help_heading = "Model construction")]
    pub hand: bool,
    /// Residue fraction for --fast construction [default: 0.5]
    #[arg(long, value_name = "X", help_heading = "Model construction", value_parser = raw_unit, conflicts_with = "hand")]
    pub symfrac: Option<Raw<f64>>,
    /// A sequence is a fragment if L <= x*alen [default: 0.5]
    #[arg(long, value_name = "X", help_heading = "Model construction", value_parser = raw_unit)]
    pub fragthresh: Option<Raw<f64>>,

    /// Henikoff position-based weights [default]
    #[arg(long, help_heading = "Relative weights", conflicts_with_all = ["wgsc", "wblosum", "wnone", "wgiven"])]
    pub wpb: bool,
    /// Not supported (Gerstein/Sonnhammer/Chothia tree weights)
    #[arg(long, help_heading = "Relative weights", conflicts_with_all = ["wblosum", "wnone", "wgiven"])]
    pub wgsc: bool,
    /// Not supported (Henikoff simple filter weights)
    #[arg(long, help_heading = "Relative weights", conflicts_with_all = ["wnone", "wgiven"])]
    pub wblosum: bool,
    /// No relative weighting: all 1
    #[arg(long, help_heading = "Relative weights", conflicts_with = "wgiven")]
    pub wnone: bool,
    /// Weights as given in the alignment (#=GS WT), else 1
    #[arg(long, help_heading = "Relative weights")]
    pub wgiven: bool,
    /// Not supported (identity cutoff for --wblosum)
    #[arg(long, value_name = "X", help_heading = "Relative weights", value_parser = raw_unit, requires = "wblosum")]
    pub wid: Option<Raw<f64>>,

    /// Entropy weighting [default]
    #[arg(long, help_heading = "Effective sequence number", conflicts_with_all = ["eclust", "enone", "eset", "eentexp"])]
    pub eent: bool,
    /// Not supported (number of single-linkage clusters)
    #[arg(long, help_heading = "Effective sequence number", conflicts_with_all = ["enone", "eset", "eentexp"])]
    pub eclust: bool,
    /// No effective sequence number weighting: use nseq
    #[arg(long, help_heading = "Effective sequence number", conflicts_with_all = ["eset", "eentexp"])]
    pub enone: bool,
    /// Set the effective sequence number of every model to X
    #[arg(long, value_name = "X", help_heading = "Effective sequence number", conflicts_with = "eentexp", value_parser = raw_real)]
    pub eset: Option<Raw<f64>>,
    /// Not supported (entropy weighting by exponent-based scaling)
    #[arg(long, help_heading = "Effective sequence number", hide = true)]
    pub eentexp: bool,
    /// Minimum relative entropy per position, bits [default: 0.59 protein, 0.62 DNA/RNA]
    #[arg(long, value_name = "X", help_heading = "Effective sequence number", value_parser = raw_pos_real)]
    pub ere: Option<Raw<f64>>,
    /// Sigma parameter of the entropy target [default: 45.0]
    #[arg(long, value_name = "X", help_heading = "Effective sequence number", value_parser = raw_pos_real)]
    pub esigma: Option<Raw<f64>>,
    /// Not supported (identity cutoff for --eclust)
    #[arg(long, value_name = "X", help_heading = "Effective sequence number", value_parser = raw_unit, requires = "eclust")]
    pub eid: Option<Raw<f64>>,

    /// No prior; parameters are frequencies
    #[arg(long, help_heading = "Prior", conflicts_with = "plaplace")]
    pub pnone: bool,
    /// A Laplace +1 prior
    #[arg(long, help_heading = "Prior")]
    pub plaplace: bool,

    /// Not supported (score matrix for one-sequence alignments)
    #[arg(long, help_heading = "Single sequences", hide = true)]
    pub singlemx: bool,
    /// Not supported (with --singlemx)
    #[arg(
        long,
        value_name = "S",
        help_heading = "Single sequences",
        hide = true,
        conflicts_with = "mxfile"
    )]
    pub mx: Option<String>,
    /// Not supported (with --singlemx)
    #[arg(
        long,
        value_name = "FILE",
        help_heading = "Single sequences",
        hide = true
    )]
    pub mxfile: Option<String>,
    /// Set every model's gap open probability (match to insert and to delete) after it is built
    #[arg(long, value_name = "X", help_heading = "Single sequences", value_parser = raw_popen)]
    pub popen: Option<Raw<f64>>,
    /// Set every model's gap extend probability after it is built
    #[arg(long, value_name = "X", help_heading = "Single sequences", value_parser = raw_pextend)]
    pub pextend: Option<Raw<f64>>,

    /// Length of sequences for the MSV Gumbel mu fit [default: 200]
    #[arg(long = "EmL", value_name = "N", help_heading = "Calibration", value_parser = raw_pos_int)]
    pub eml: Option<Raw<usize>>,
    /// Number of sequences for the MSV Gumbel mu fit [default: 200]
    #[arg(long = "EmN", value_name = "N", help_heading = "Calibration", value_parser = raw_pos_int)]
    pub emn: Option<Raw<usize>>,
    /// Length of sequences for the Viterbi Gumbel mu fit [default: 200]
    #[arg(long = "EvL", value_name = "N", help_heading = "Calibration", value_parser = raw_pos_int)]
    pub evl: Option<Raw<usize>>,
    /// Number of sequences for the Viterbi Gumbel mu fit [default: 200]
    #[arg(long = "EvN", value_name = "N", help_heading = "Calibration", value_parser = raw_pos_int)]
    pub evn: Option<Raw<usize>>,
    /// Length of sequences for the Forward exponential tail tau fit [default: 100]
    #[arg(long = "EfL", value_name = "N", help_heading = "Calibration", value_parser = raw_pos_int)]
    pub efl: Option<Raw<usize>>,
    /// Number of sequences for the Forward exponential tail tau fit [default: 200]
    #[arg(long = "EfN", value_name = "N", help_heading = "Calibration", value_parser = raw_pos_int)]
    pub efn: Option<Raw<usize>>,
    /// Tail mass for the Forward exponential tail tau fit [default: 0.04]
    #[arg(long = "Eft", value_name = "X", help_heading = "Calibration", value_parser = raw_open_unit)]
    pub eft: Option<Raw<f64>>,

    /// Worker threads; 0 runs on one [default: $LSB_DJOB_NUMPROC, else min(8, cores)]
    #[arg(long, value_name = "N", help_heading = "Other options", value_parser = raw_cpu)]
    pub cpu: Option<Raw<usize>>,
    /// Not supported (MPI)
    #[arg(long, help_heading = "Other options", hide = true)]
    pub mpi: bool,
    /// Not supported (a debugging aid)
    #[arg(long, help_heading = "Other options", hide = true)]
    pub stall: bool,
    /// Input alignment format: stockholm, pfam or afa (else guessed)
    #[arg(long, value_name = "S", help_heading = "Other options")]
    pub informat: Option<String>,
    /// Random number seed for calibration; 0 is a one-time arbitrary seed [default: 42]
    #[arg(long, value_name = "N", help_heading = "Other options", value_parser = raw_seed)]
    pub seed: Option<Raw<u32>>,
    /// Tail mass at which nhmmer's window length (MAXL) is set [default: 1e-7]
    #[arg(long = "w_beta", value_name = "X", help_heading = "Other options", value_parser = raw_real)]
    pub w_beta: Option<Raw<f64>>,
    /// Window length (MAXL) for DNA/RNA models
    #[arg(long = "w_length", value_name = "N", help_heading = "Other options", value_parser = raw_int)]
    pub w_length: Option<Raw<i64>>,
    /// Cap the expected insert length at N
    #[arg(long, value_name = "N", help_heading = "Other options", value_parser = raw_insert_len)]
    pub maxinsertlen: Option<Raw<u32>>,
}

impl HmmbuildArgs {
    fn refuse_unported(&self) -> Result<(), String> {
        let unported = [
            (self.postmsa.is_some(), "-O"),
            (self.wgsc, "--wgsc"),
            (self.wblosum, "--wblosum"),
            (self.eclust, "--eclust"),
            (self.eentexp, "--eentexp"),
            (self.singlemx, "--singlemx"),
            (self.mx.is_some(), "--mx"),
            (self.mxfile.is_some(), "--mxfile"),
            (self.mpi, "--mpi"),
            (self.stall, "--stall"),
        ];
        for (on, opt) in unported {
            if on {
                return Err(format!("hmmbuild option {opt} is not supported by mmhm"));
            }
        }
        Ok(())
    }

    fn build_opts(&self) -> BuildOpts {
        let d = BuildOpts::default();
        let c = CalOpts::default();
        let v = |o: &Option<Raw<usize>>, dflt: usize| o.as_ref().map_or(dflt, |r| r.v);
        BuildOpts {
            arch: if self.hand { Arch::Hand } else { Arch::Fast },
            symfrac: self.symfrac.as_ref().map_or(d.symfrac, |x| x.v as f32),
            fragthresh: self
                .fragthresh
                .as_ref()
                .map_or(d.fragthresh, |x| x.v as f32),
            wgt: if self.wnone {
                Weighting::None
            } else if self.wgiven {
                Weighting::Given
            } else {
                Weighting::Pb
            },
            effn: if self.enone {
                Effn::None
            } else if let Some(x) = &self.eset {
                Effn::Set(x.v)
            } else {
                Effn::Entropy
            },
            ere: self.ere.as_ref().map(|x| x.v),
            esigma: self.esigma.as_ref().map_or(d.esigma, |x| x.v),
            prior: if self.pnone {
                PriorChoice::None
            } else if self.plaplace {
                PriorChoice::Laplace
            } else {
                PriorChoice::Default
            },
            cal: CalOpts {
                eml: v(&self.eml, c.eml),
                emn: v(&self.emn, c.emn),
                evl: v(&self.evl, c.evl),
                evn: v(&self.evn, c.evn),
                efl: v(&self.efl, c.efl),
                efn: v(&self.efn, c.efn),
                eft: self.eft.as_ref().map_or(c.eft, |x| x.v),
            },
            seed: self.seed.as_ref().map_or(d.seed, |x| x.v),
            max_insert_len: self.maxinsertlen.as_ref().map_or(0, |x| x.v),
            w_len: self
                .w_length
                .as_ref()
                .filter(|w| w.v > 0)
                .map(|w| w.v as usize),
            w_beta: self.w_beta.as_ref().map_or(d.w_beta, |x| x.v),
        }
    }

    /// `output_header`: the banner and a line for each option HMMER counts as used
    /// (`esl_opt_IsUsed`): given with other text than its default's. `--fast`, `--wpb` and
    /// `--eent` are switches whose default is on, so they never count.
    fn header(&self, out: &mut String) {
        use std::fmt::Write as _;
        let dashes = "# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -";
        let _ = writeln!(
            out,
            "# hmmbuild :: profile HMM construction from multiple sequence alignments"
        );
        // lines 2-3 name mmhm and credit HMMER, as mmhm's other reports do
        let _ = writeln!(
            out,
            "# mmhm {}, reimplementing HMMER 3.4 (Aug 2023)",
            env!("CARGO_PKG_VERSION")
        );
        let _ = writeln!(
            out,
            "# HMMER: Copyright (C) 2023 Howard Hughes Medical Institute."
        );
        let _ = writeln!(
            out,
            "# Freely distributed under the BSD open source license."
        );
        let _ = writeln!(out, "{dashes}");
        let _ = writeln!(out, "# input alignment file:             {}", self.msafile);
        let _ = writeln!(out, "# output HMM file:                  {}", self.hmmfile);
        let mut line = |on: bool, text: &str, val: String| {
            if on {
                let _ = writeln!(out, "{text}{val}");
            }
        };
        let s = |v: &Option<String>| v.clone().unwrap_or_default();
        let ff =
            |v: &Option<Raw<f64>>, p: usize| v.as_ref().map_or(String::new(), |x| f(x.v, 0, p));
        let n = |v: &Option<Raw<usize>>| v.as_ref().map_or(String::new(), |x| x.v.to_string());
        let ni = |v: &Option<Raw<usize>>,
                  d: &str,
                  text: &str,
                  line: &mut dyn FnMut(bool, &str, String)| {
            line(used(v, Some(d)), text, n(v))
        };
        line(
            self.name.is_some(),
            "# name (the single) HMM:            ",
            s(&self.name),
        );
        line(
            self.output.is_some(),
            "# output directed to file:          ",
            s(&self.output),
        );
        line(
            self.amino,
            "# input alignment is asserted as:   protein",
            String::new(),
        );
        line(
            self.dna,
            "# input alignment is asserted as:   DNA",
            String::new(),
        );
        line(
            self.rna,
            "# input alignment is asserted as:   RNA",
            String::new(),
        );
        line(
            self.hand,
            "# model architecture construction:  hand-specified by RF annotation",
            String::new(),
        );
        line(
            used(&self.symfrac, Some("0.5")),
            "# sym fraction for model structure: ",
            ff(&self.symfrac, 3),
        );
        line(
            used(&self.fragthresh, Some("0.5")),
            "# seq called frag if L <= x*alen:   ",
            ff(&self.fragthresh, 3),
        );
        line(
            self.wnone,
            "# relative weighting scheme:        none",
            String::new(),
        );
        line(
            self.enone,
            "# effective seq number scheme:      none",
            String::new(),
        );
        line(
            used(&self.eset, None),
            "# effective seq number:             set to ",
            ff(&self.eset, 6),
        );
        line(
            used(&self.ere, None),
            "# minimum rel entropy target:       ",
            ff(&self.ere, 6) + " bits",
        );
        line(
            used(&self.esigma, Some("45.0")),
            "# entropy target sigma parameter:   ",
            ff(&self.esigma, 6) + " bits",
        );
        line(
            self.pnone,
            "# prior scheme:                     none",
            String::new(),
        );
        line(
            self.plaplace,
            "# prior scheme:                     Laplace +1",
            String::new(),
        );
        ni(
            &self.eml,
            "200",
            "# seq length for MSV Gumbel mu fit: ",
            &mut line,
        );
        ni(
            &self.emn,
            "200",
            "# seq number for MSV Gumbel mu fit: ",
            &mut line,
        );
        ni(
            &self.evl,
            "200",
            "# seq length for Vit Gumbel mu fit: ",
            &mut line,
        );
        ni(
            &self.evn,
            "200",
            "# seq number for Vit Gumbel mu fit: ",
            &mut line,
        );
        ni(
            &self.efl,
            "100",
            "# seq length for Fwd exp tau fit:   ",
            &mut line,
        );
        ni(
            &self.efn,
            "200",
            "# seq number for Fwd exp tau fit:   ",
            &mut line,
        );
        line(
            used(&self.eft, Some("0.04")),
            "# tail mass for Fwd exp tau fit:    ",
            ff(&self.eft, 6),
        );
        line(
            used(&self.popen, None),
            "# gap open probability:             ",
            ff(&self.popen, 6),
        );
        line(
            used(&self.pextend, None),
            "# gap extend probability:           ",
            ff(&self.pextend, 6),
        );
        line(
            used(&self.maxinsertlen, None),
            "# max insert length:                ",
            self.maxinsertlen
                .as_ref()
                .map_or(String::new(), |x| x.v.to_string()),
        );
        // HMMER's default is 2 threads (p7_NCPU)
        ni(
            &self.cpu,
            "2",
            "# number of worker threads:         ",
            &mut line,
        );
        if used(&self.seed, Some("42")) {
            match self.seed.as_ref().map(|x| x.v) {
                Some(0) => line(
                    true,
                    "# random number seed:               one-time arbitrary",
                    String::new(),
                ),
                Some(x) => line(true, "# random number seed set to:        ", x.to_string()),
                None => {}
            }
        }
        line(
            used(&self.w_beta, None),
            "# window length tail mass:          ",
            self.w_beta.as_ref().map_or(String::new(), |x| g(x.v, 0, 6)) + " bits",
        );
        line(
            used(&self.w_length, None),
            "# window length :                   ",
            self.w_length
                .as_ref()
                .map_or(String::new(), |x| x.v.to_string()),
        );
        let _ = writeln!(out, "{dashes}\n");
    }
}

/// `apply_fixed_gap_params`: `--popen` / `--pextend` overwrite a built model's transitions.
fn apply_fixed_gap_params(hmm: &mut Hmm, popen: Option<f64>, pextend: Option<f64>) {
    let m = hmm.m;
    for t in hmm.t.iter_mut() {
        if let Some(p) = popen {
            t[tr::MM] = (1.0 - 2.0 * p) as f32;
            t[tr::MI] = p as f32;
            t[tr::MD] = p as f32;
        }
        if let Some(e) = pextend {
            t[tr::IM] = (1.0 - e) as f32;
            t[tr::II] = e as f32;
            t[tr::DM] = (1.0 - e) as f32;
            t[tr::DD] = e as f32;
        }
    }
    if let Some(p) = popen {
        hmm.t[m][tr::MM] = (1.0 - p) as f32;
    }
    hmm.t[m][tr::MD] = 0.0;
    hmm.t[m][tr::DM] = 1.0;
    hmm.t[m][tr::DD] = 0.0;
}

/// One alignment's result: the model text and its summary line.
struct Built {
    text: String,
    line: String,
}

/// `set_msa_name`: the first alignment takes `-n`, else its own name, else the file name
/// without its suffix; later ones must be named, and `-n` is refused.
fn set_msa_name(
    msa: &mut Msa,
    nali: usize,
    name: Option<&str>,
    file: &str,
    nnamed: &mut usize,
) -> Result<(), String> {
    if nali == 1 {
        if let Some(n) = name {
            msa.name = Some(n.to_string());
        } else if msa.name.is_some() {
            *nnamed += 1;
        } else if file != "-" {
            let tail = file.rsplit('/').next().unwrap_or(file);
            let tail = tail.rfind('.').map_or(tail, |i| &tail[..i]);
            msa.name = Some(tail.to_string());
        } else {
            return Err(
                "Failed to set model name: msa has no name, no msa filename, and no -n".into(),
            );
        }
    } else {
        if name.is_some() {
            return Err("Oops. Wait. You can't use -n with an alignment database.".into());
        } else if msa.name.is_some() {
            *nnamed += 1;
        } else {
            return Err(format!(
                "Oops. Wait. I need name annotation on each alignment in a multi MSA file; failed on #{}",
                nali + 1
            ));
        }
        if *nnamed != nali {
            return Err("Oops. Wait. I need name annotation on each alignment in a multi MSA file; first MSA didn't have one".into());
        }
    }
    Ok(())
}

pub fn hmmbuild(a: &HmmbuildArgs) -> Result<(), String> {
    let start = Instant::now();
    a.refuse_unported()?;
    if a.hmmfile == "-" {
        return Err("Can't write <hmmfile_out> to stdout: don't use '-'".into());
    }
    if a.msafile == "-" && a.informat.is_none() {
        return Err("Must specify --informat to read <alifile> from stdin ('-')".into());
    }
    if let Some(b) = &a.w_beta
        && !(0.0..=1.0).contains(&b.v)
    {
        return Err("Invalid window-length beta value".into());
    }
    let fmt = match &a.informat {
        Some(s) => Some(
            Format::encode(s)
                .ok_or_else(|| format!("{s} is not a recognized input sequence file format"))?,
        ),
        None => None,
    };
    let abc = if a.amino {
        Some(Alphabet::Amino)
    } else if a.dna {
        Some(Alphabet::Dna)
    } else if a.rna {
        Some(Alphabet::Rna)
    } else {
        None
    };
    let nt = threads(a.cpu.as_ref().map(|c| c.v));
    rayon::ThreadPoolBuilder::new()
        .num_threads(nt)
        .build_global()
        .map_err(|e| e.to_string())?;

    let prov = provenance(a.no_provenance, false, &[&a.msafile]);
    let mut afp = MsaFile::open(&a.msafile, fmt, abc).map_err(|e| e.to_string())?;
    let abc = afp.abc;
    step!(
        "reading {} alignments in {} ({})",
        abc.name(),
        a.msafile,
        afp.format.name()
    );
    let mut hmmfp = create(&a.hmmfile, "HMM file")?;
    let out_path = a.output.as_deref().unwrap_or("-");
    let mut out = create(out_path, "-o output file")?;
    write_provenance(&prov, out_path, &mut out)?;

    let mut head = String::new();
    a.header(&mut head);
    // the table header (output_result with no alignment)
    let nucleic = abc.is_nucleic();
    if nucleic {
        head.push_str(
            "# idx name                  nseq  alen  mlen     W eff_nseq re/pos description\n",
        );
        head.push_str(
            "#---- -------------------- ----- ----- ----- ----- -------- ------ -----------\n",
        );
    } else {
        head.push_str("# idx name                  nseq  alen  mlen eff_nseq re/pos description\n");
        head.push_str("#---- -------------------- ----- ----- ----- -------- ------ -----------\n");
    }
    out.write_all(head.as_bytes()).map_err(|e| e.to_string())?;

    let opts = a.build_opts();
    let batch_size = (16 * nt).max(64);
    let mut nali = 0usize;
    let mut nnamed = 0usize;
    let mut nmodels = 0usize;
    loop {
        // read a batch, naming each alignment in order
        let mut batch: Vec<(usize, Msa)> = Vec::new();
        let mut read_err = None;
        while batch.len() < batch_size {
            match afp.read() {
                Ok(Some(mut msa)) => {
                    nali += 1;
                    if let Err(e) =
                        set_msa_name(&mut msa, nali, a.name.as_deref(), &a.msafile, &mut nnamed)
                    {
                        read_err = Some(e);
                        break;
                    }
                    batch.push((nali, msa));
                }
                Ok(None) => break,
                Err(e) => {
                    read_err = Some(e.to_string());
                    break;
                }
            }
        }
        // HMMER stops at a read (or naming) error before it writes the models still in its
        // work queue, so a batch with an error is not built
        if let Some(e) = read_err {
            hmmfp.flush().map_err(|e| e.to_string())?;
            out.flush().map_err(|e| e.to_string())?;
            return Err(e);
        }
        if batch.is_empty() {
            break;
        }
        let full = batch.len() == batch_size;
        let results: Vec<Result<Built, String>> = batch
            .into_par_iter()
            .map_init(
                || Builder::new(abc, &opts),
                |bld, (idx, mut msa)| build_one(bld, &mut msa, idx, a),
            )
            .collect();
        for r in results {
            let b = r?;
            hmmfp
                .write_all(b.text.as_bytes())
                .map_err(|e| e.to_string())?;
            out.write_all(b.line.as_bytes())
                .map_err(|e| e.to_string())?;
            nmodels += 1;
        }
        if !full {
            break;
        }
    }
    hmmfp.flush().map_err(|e| format!("HMM save failed: {e}"))?;
    let (user, sys) = process_cpu();
    let mut tail = String::from("\n");
    cpu_time(&mut tail, user, sys, start.elapsed().as_secs_f64());
    out.write_all(tail.as_bytes()).map_err(|e| e.to_string())?;
    out.flush().map_err(|e| e.to_string())?;
    detail!("{} written to {}", plural(nmodels, "model"), a.hmmfile);
    Ok(())
}

/// Builds and formats one alignment's model (`p7_Builder`, then `output_result`'s text).
fn build_one(
    bld: &mut Builder,
    msa: &mut Msa,
    idx: usize,
    a: &HmmbuildArgs,
) -> Result<Built, String> {
    let desc = msa.desc.clone();
    let mut hmm = bld.build(msa, &ctime_utc()).map_err(|e| {
        let note = if e.trace_counting {
            "hmm construction error during trace counting\n"
        } else {
            ""
        };
        format!("{note}build failed: {}", e.msg)
    })?;
    let (popen, pextend) = (
        a.popen.as_ref().map(|x| x.v),
        a.pextend.as_ref().map(|x| x.v),
    );
    if popen.is_some() || pextend.is_some() {
        apply_fixed_gap_params(&mut hmm, popen, pextend);
    }
    let entropy = bld.mean_relative_entropy(&hmm);
    let text = hmm_ascii(&hmm).map_err(|e| format!("HMM save failed: {e}"))?;
    let name = msa.name.as_deref().unwrap_or("");
    let eff = f(hmm.eff_nseq.unwrap_or(0.0) as f64, 8, 2);
    let re = f(entropy, 6, 3);
    let desc = desc.as_deref().unwrap_or("");
    let line = if hmm.alphabet.is_nucleic() {
        format!(
            "{idx:<5} {name:<20} {:5} {:5} {:5} {:5} {eff} {re} {desc}\n",
            msa.nseq(),
            msa.alen,
            hmm.m,
            hmm.max_length.unwrap_or(0)
        )
    } else {
        format!(
            "{idx:<5} {name:<20} {:5} {:5} {:5} {eff} {re} {desc}\n",
            msa.nseq(),
            msa.alen,
            hmm.m
        )
    };
    Ok(Built { text, line })
}
