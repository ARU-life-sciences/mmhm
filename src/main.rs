//! The mmhm command: HMMER's programs as subcommands, with HMMER's options.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::process::ExitCode;

use clap::{Args, CommandFactory, Parser, Subcommand};
use mmhm::pipeline::longtarget::{BLOCK_LENGTH, LongOptions, Strands};
use mmhm::pipeline::ltstream;
use mmhm::pipeline::nhmmscan::ScanDb as LongScanDb;
use mmhm::pipeline::scan::ScanDb;
use mmhm::pipeline::search::{QueryResult, search, search_serial};
use mmhm::pipeline::{Cutoff, Options, Thresh};
use mmhm::press::{self, LoadedFrom};
use mmhm::seqfile::{Event, FastaStream, Seq, decode_threads, open_input, read_fasta_from};
use mmhm::tblout::{self, Query};
use mmhm::{Alphabet, Hmm, HmmReader};
use mmio::log::{Progress, Unit, detail, fmt, step, warn};
use rayon::prelude::*;

mod cmscan_cmd;
mod cmsearch_cmd;
mod hmmalign_cmd;
mod hmmbuild_cmd;
mod hmmfetch_cmd;
use cmscan_cmd::CmscanArgs;
use cmsearch_cmd::CmsearchArgs;
use hmmalign_cmd::HmmalignArgs;
use hmmbuild_cmd::HmmbuildArgs;
use hmmfetch_cmd::HmmfetchArgs;

#[derive(Parser)]
#[command(
    name = "mmhm",
    version,
    about = "mmhm: profile HMM searches with HMMER 3.4's results",
    long_about = "mmhm: profile HMM searches with HMMER 3.4's results.\n\n\
        Each subcommand takes the HMMER program's options and writes its --tblout and \
        --domtblout byte for byte as HMMER 3.4 does (apart from the trailer's option, \
        directory and date lines). HMMER's long text report (-o) and alignments (-A) are \
        not written: -o gets a short per-query summary instead.\n\n\
        What it is doing goes to stderr: a start line, steps with the time taken, progress \
        through the sequence file, and a summary with CPU time and peak memory. -q leaves \
        only warnings and errors, -v adds details, and MM_LOG=quiet|verbose|debug sets the \
        level for a whole pipeline.",
    arg_required_else_help = true,
    max_term_width = 100
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
    #[command(flatten)]
    log: mmio::log::LogArgs,
}

#[derive(Subcommand)]
enum Cmd {
    /// Search protein profile(s) against a protein sequence database
    Hmmsearch(SearchArgs),
    /// Search DNA/RNA profile(s) against a DNA/RNA sequence database, both strands
    Nhmmer(NhmmerArgs),
    /// Search protein sequence(s) against a protein profile database
    Hmmscan(ScanArgs),
    /// Write a profile database's cache (DB.hmm.mmhm), which the scans read instead of the text
    Hmmpress(PressArgs),
    /// Search DNA/RNA sequence(s) against a DNA/RNA profile database, both strands
    Nhmmscan(NhmmscanArgs),
    /// Search RNA covariance model(s) (Infernal 1.1) against DNA/RNA sequences, both strands
    Cmsearch(CmsearchArgs),
    /// Search DNA/RNA sequence(s) against a database of RNA covariance models (Infernal 1.1)
    Cmscan(CmscanArgs),
    /// Align sequences to a profile HMM (HMMER's hmmalign)
    Hmmalign(HmmalignArgs),
    /// Build profile HMM(s) from multiple sequence alignment(s), as HMMER 3.4's hmmbuild
    Hmmbuild(Box<HmmbuildArgs>),
    /// Retrieve profile HMM(s) from a file by name or accession, or index it (HMMER 3.4's hmmfetch)
    Hmmfetch(HmmfetchArgs),
}

#[derive(Args)]
#[command(arg_required_else_help = true)]
struct PressArgs {
    /// Profile database, HMMER3 text format
    hmmfile: String,
    /// Overwrite an existing cache
    #[arg(short = 'f')]
    force: bool,
    /// Worker threads; 0 runs on one [default: $LSB_DJOB_NUMPROC, else min(8, cores)]
    #[arg(long, value_name = "N")]
    cpu: Option<usize>,
}

#[derive(Args)]
#[command(arg_required_else_help = true)]
struct NhmmerArgs {
    /// Query profile(s), HMMER3 text format (DNA or RNA)
    queryfile: String,
    /// Target sequences, FASTA
    seqfile: String,

    /// Write the per-query summary to FILE, not stdout
    #[arg(short = 'o', value_name = "FILE", help_heading = "Output")]
    output: Option<String>,
    /// Save a table of hits to FILE
    #[arg(long, value_name = "FILE", help_heading = "Output")]
    tblout: Option<String>,
    /// Don't write the provenance line (#mm {json}) at the top of output files (also
    /// MM_NO_PROVENANCE=1); use it for byte-for-byte comparisons with HMMER
    #[arg(long, help_heading = "Output")]
    no_provenance: bool,
    /// Fingerprint whole input files in the provenance line, not just their ends
    #[arg(long, help_heading = "Output")]
    provenance_full: bool,
    /// Not supported (HMMER's multiple alignment of hits)
    #[arg(short = 'A', value_name = "FILE", help_heading = "Output", hide = true)]
    ali: Option<String>,
    /// Not supported (HMMER's Dfam-format table)
    #[arg(long, value_name = "FILE", help_heading = "Output", hide = true)]
    dfamtblout: Option<String>,
    /// Not supported
    #[arg(long, value_name = "FILE", help_heading = "Output", hide = true)]
    aliscoresout: Option<String>,
    /// Not supported
    #[arg(long, value_name = "FILE", help_heading = "Output", hide = true)]
    hmmout: Option<String>,
    /// Accepted for HMMER compatibility; changes nothing (no text report is written)
    #[arg(long, help_heading = "Output")]
    acc: bool,
    /// Accepted for HMMER compatibility; changes nothing (no alignments are written)
    #[arg(long, help_heading = "Output")]
    noali: bool,
    /// Accepted for HMMER compatibility; changes nothing
    #[arg(long, help_heading = "Output", conflicts_with = "textw")]
    notextw: bool,
    /// Accepted for HMMER compatibility; changes nothing
    #[arg(long, value_name = "N", help_heading = "Output")]
    textw: Option<u32>,

    /// Report hits <= this E-value [default: 10.0]
    #[arg(short = 'E', value_name = "X", help_heading = "Reporting thresholds",
          value_parser = positive, conflicts_with_all = ["t", "cut_ga", "cut_nc", "cut_tc"])]
    e: Option<f64>,
    /// Report hits >= this score
    #[arg(short = 'T', value_name = "X", help_heading = "Reporting thresholds",
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    t: Option<f64>,
    /// Hits <= this E-value are significant [default: 0.01]
    #[arg(long = "incE", value_name = "X", help_heading = "Inclusion thresholds",
          value_parser = positive, conflicts_with_all = ["inc_t", "cut_ga", "cut_nc", "cut_tc"])]
    inc_e: Option<f64>,
    /// Hits >= this score are significant
    #[arg(long = "incT", value_name = "X", help_heading = "Inclusion thresholds",
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    inc_t: Option<f64>,

    /// Use each profile's GA gathering cutoffs for all thresholds
    #[arg(long = "cut_ga", help_heading = "Model cutoffs", conflicts_with_all = ["cut_nc", "cut_tc"])]
    cut_ga: bool,
    /// Use each profile's NC noise cutoffs for all thresholds
    #[arg(
        long = "cut_nc",
        help_heading = "Model cutoffs",
        conflicts_with = "cut_tc"
    )]
    cut_nc: bool,
    /// Use each profile's TC trusted cutoffs for all thresholds
    #[arg(long = "cut_tc", help_heading = "Model cutoffs")]
    cut_tc: bool,

    /// Turn the Viterbi, Forward and bias filters off (slower, more sensitive; SSV stays on)
    #[arg(long, help_heading = "Filters", conflicts_with_all = ["f1", "f2", "f3", "nobias"])]
    max: bool,
    /// SSV filter threshold: promote hits with P <= F1 [default: 0.02]
    #[arg(long = "F1", value_name = "X", help_heading = "Filters")]
    f1: Option<f64>,
    /// Viterbi filter threshold: promote hits with P <= F2 [default: 3e-3]
    #[arg(long = "F2", value_name = "X", help_heading = "Filters")]
    f2: Option<f64>,
    /// Forward filter threshold: promote hits with P <= F3 [default: 3e-5]
    #[arg(long = "F3", value_name = "X", help_heading = "Filters")]
    f3: Option<f64>,
    /// Turn off the composition bias filter
    #[arg(long, help_heading = "Filters")]
    nobias: bool,
    /// Window length for the SSV filter's bias correction
    #[arg(long = "B1", value_name = "N", default_value_t = 110, hide = true,
          conflicts_with_all = ["max", "nobias"])]
    b1: usize,
    /// Window length for the Viterbi filter's bias correction
    #[arg(long = "B2", value_name = "N", default_value_t = 240, hide = true,
          conflicts_with_all = ["max", "nobias"])]
    b2: usize,
    /// Window length for the Forward filter's bias correction
    #[arg(long = "B3", value_name = "N", default_value_t = 1000, hide = true,
          conflicts_with_all = ["max", "nobias"])]
    b3: usize,

    /// The query is DNA
    #[arg(long, help_heading = "Alphabet", conflicts_with = "rna")]
    dna: bool,
    /// The query is RNA
    #[arg(long, help_heading = "Alphabet")]
    rna: bool,

    /// Only search the top strand
    #[arg(long, help_heading = "Other", conflicts_with = "crick")]
    watson: bool,
    /// Only search the bottom strand
    #[arg(long, help_heading = "Other")]
    crick: bool,
    /// Turn off the biased-composition score corrections (null2)
    #[arg(long, help_heading = "Other")]
    nonull2: bool,
    /// Database size in Mb for E-values [default: the residues searched]
    #[arg(short = 'Z', value_name = "X", help_heading = "Other", value_parser = positive)]
    z: Option<f64>,
    /// Random number seed (0: one arbitrary seed, results not reproducible)
    #[arg(long, value_name = "N", default_value_t = 42, help_heading = "Other")]
    seed: u32,
    /// Tail mass at which the window length is set
    #[arg(long = "w_beta", value_name = "X", help_heading = "Other")]
    w_beta: Option<f64>,
    /// Window length: about the longest hit expected
    #[arg(long = "w_length", value_name = "N", help_heading = "Other")]
    w_length: Option<i64>,
    /// Length of the blocks targets are searched in
    #[arg(long = "block_length", value_name = "N", help_heading = "Other",
          value_parser = clap::value_parser!(u64).range(50000..))]
    block_length: Option<u64>,
    /// Target format: only fasta is read
    #[arg(long, value_name = "S", help_heading = "Other")]
    tformat: Option<String>,
    /// Worker threads; 0 runs on one [default: $LSB_DJOB_NUMPROC, else min(8, cores)].
    /// Each keeps its own matrices for domain definition, about 0.8 GB for a 6,500-node
    /// model; MMHM_MATRIX_SETS=K holds them to K full-length hits of the longest model (less
    /// memory, more time)
    #[arg(long, value_name = "N", help_heading = "Other")]
    cpu: Option<usize>,
}

#[derive(Args)]
#[command(arg_required_else_help = true)]
struct SearchArgs {
    /// Query profile(s), HMMER3 text format
    hmmfile: String,
    /// Target sequences, FASTA
    seqdb: String,

    /// Write the per-query summary to FILE, not stdout
    #[arg(short = 'o', value_name = "FILE", help_heading = "Output")]
    output: Option<String>,
    /// Save a table of per-sequence hits to FILE
    #[arg(long, value_name = "FILE", help_heading = "Output")]
    tblout: Option<String>,
    /// Save a table of per-domain hits to FILE
    #[arg(long, value_name = "FILE", help_heading = "Output")]
    domtblout: Option<String>,
    /// Don't write the provenance line (#mm {json}) at the top of output files (also
    /// MM_NO_PROVENANCE=1); use it for byte-for-byte comparisons with HMMER
    #[arg(long, help_heading = "Output")]
    no_provenance: bool,
    /// Fingerprint whole input files in the provenance line, not just their ends
    #[arg(long, help_heading = "Output")]
    provenance_full: bool,
    /// Not supported (HMMER's multiple alignment of hits)
    #[arg(short = 'A', value_name = "FILE", help_heading = "Output", hide = true)]
    ali: Option<String>,
    /// Not supported (HMMER's Pfam-format table)
    #[arg(long, value_name = "FILE", help_heading = "Output", hide = true)]
    pfamtblout: Option<String>,
    /// Accepted for HMMER compatibility; changes nothing (no text report is written)
    #[arg(long, help_heading = "Output")]
    acc: bool,
    /// Accepted for HMMER compatibility; changes nothing (no alignments are written)
    #[arg(long, help_heading = "Output")]
    noali: bool,
    /// Accepted for HMMER compatibility; changes nothing
    #[arg(long, help_heading = "Output", conflicts_with = "textw")]
    notextw: bool,
    /// Accepted for HMMER compatibility; changes nothing
    #[arg(long, value_name = "N", help_heading = "Output")]
    textw: Option<u32>,

    /// Report sequences <= this E-value [default: 10.0]
    #[arg(short = 'E', value_name = "X", help_heading = "Reporting thresholds",
          value_parser = positive, conflicts_with_all = ["t", "cut_ga", "cut_nc", "cut_tc"])]
    e: Option<f64>,
    /// Report sequences >= this score
    #[arg(short = 'T', value_name = "X", help_heading = "Reporting thresholds",
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    t: Option<f64>,
    /// Report domains <= this E-value [default: 10.0]
    #[arg(long = "domE", value_name = "X", help_heading = "Reporting thresholds",
          value_parser = positive, conflicts_with_all = ["dom_t", "cut_ga", "cut_nc", "cut_tc"])]
    dom_e: Option<f64>,
    /// Report domains >= this score
    #[arg(long = "domT", value_name = "X", help_heading = "Reporting thresholds",
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    dom_t: Option<f64>,

    /// Sequences <= this E-value are significant [default: 0.01]
    #[arg(long = "incE", value_name = "X", help_heading = "Inclusion thresholds",
          value_parser = positive, conflicts_with_all = ["inc_t", "cut_ga", "cut_nc", "cut_tc"])]
    inc_e: Option<f64>,
    /// Sequences >= this score are significant
    #[arg(long = "incT", value_name = "X", help_heading = "Inclusion thresholds",
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    inc_t: Option<f64>,
    /// Domains <= this E-value are significant [default: 0.01]
    #[arg(long = "incdomE", value_name = "X", help_heading = "Inclusion thresholds",
          value_parser = positive, conflicts_with_all = ["incdom_t", "cut_ga", "cut_nc", "cut_tc"])]
    incdom_e: Option<f64>,
    /// Domains >= this score are significant
    #[arg(long = "incdomT", value_name = "X", help_heading = "Inclusion thresholds",
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    incdom_t: Option<f64>,

    /// Use each profile's GA gathering cutoffs for all thresholds
    #[arg(long = "cut_ga", help_heading = "Model cutoffs", conflicts_with_all = ["cut_nc", "cut_tc"])]
    cut_ga: bool,
    /// Use each profile's NC noise cutoffs for all thresholds
    #[arg(
        long = "cut_nc",
        help_heading = "Model cutoffs",
        conflicts_with = "cut_tc"
    )]
    cut_nc: bool,
    /// Use each profile's TC trusted cutoffs for all thresholds
    #[arg(long = "cut_tc", help_heading = "Model cutoffs")]
    cut_tc: bool,

    /// Turn all heuristic filters off (slower, more sensitive)
    #[arg(long, help_heading = "Filters", conflicts_with_all = ["f1", "f2", "f3", "nobias"])]
    max: bool,
    /// MSV filter threshold: promote hits with P <= F1 [default: 0.02]
    #[arg(long = "F1", value_name = "X", help_heading = "Filters")]
    f1: Option<f64>,
    /// Viterbi filter threshold: promote hits with P <= F2 [default: 1e-3]
    #[arg(long = "F2", value_name = "X", help_heading = "Filters")]
    f2: Option<f64>,
    /// Forward filter threshold: promote hits with P <= F3 [default: 1e-5]
    #[arg(long = "F3", value_name = "X", help_heading = "Filters")]
    f3: Option<f64>,
    /// Turn off the composition bias filter
    #[arg(long, help_heading = "Filters")]
    nobias: bool,

    /// Turn off the biased-composition score corrections (null2)
    #[arg(long, help_heading = "Other")]
    nonull2: bool,
    /// Number of comparisons for E-values [default: the number of targets]
    #[arg(short = 'Z', value_name = "X", help_heading = "Other", value_parser = positive)]
    z: Option<f64>,
    /// Number of significant sequences for domain E-values [default: the number reported]
    #[arg(long = "domZ", value_name = "X", help_heading = "Other", value_parser = positive)]
    dom_z: Option<f64>,
    /// Random number seed (0: one arbitrary seed, results not reproducible)
    #[arg(long, value_name = "N", default_value_t = 42, help_heading = "Other")]
    seed: u32,
    /// Target format: only fasta is read
    #[arg(long, value_name = "S", help_heading = "Other")]
    tformat: Option<String>,
    /// Worker threads; 0 runs on one [default: $LSB_DJOB_NUMPROC, else min(8, cores)]
    #[arg(long, value_name = "N", help_heading = "Other")]
    cpu: Option<usize>,
}

#[derive(Args)]
#[command(arg_required_else_help = true)]
struct ScanArgs {
    /// Profile database, HMMER3 text format (read as it is: no hmmpress needed)
    hmmdb: String,
    /// Query sequences, FASTA
    seqfile: String,

    /// Write the per-query summary to FILE, not stdout
    #[arg(short = 'o', value_name = "FILE", help_heading = "Output")]
    output: Option<String>,
    /// Save a table of per-model hits to FILE
    #[arg(long, value_name = "FILE", help_heading = "Output")]
    tblout: Option<String>,
    /// Save a table of per-domain hits to FILE
    #[arg(long, value_name = "FILE", help_heading = "Output")]
    domtblout: Option<String>,
    /// Don't write the provenance line (#mm {json}) at the top of output files (also
    /// MM_NO_PROVENANCE=1); use it for byte-for-byte comparisons with HMMER
    #[arg(long, help_heading = "Output")]
    no_provenance: bool,
    /// Fingerprint whole input files in the provenance line, not just their ends
    #[arg(long, help_heading = "Output")]
    provenance_full: bool,
    /// Not supported (alignments of hits)
    #[arg(short = 'A', value_name = "FILE", help_heading = "Output", hide = true)]
    ali: Option<String>,
    /// Not supported (HMMER's Pfam-format table)
    #[arg(long, value_name = "FILE", help_heading = "Output", hide = true)]
    pfamtblout: Option<String>,
    /// Accepted for HMMER compatibility; changes nothing (no text report is written)
    #[arg(long, help_heading = "Output")]
    acc: bool,
    /// Accepted for HMMER compatibility; changes nothing (no alignments are written)
    #[arg(long, help_heading = "Output")]
    noali: bool,
    /// Accepted for HMMER compatibility; changes nothing
    #[arg(long, help_heading = "Output", conflicts_with = "textw")]
    notextw: bool,
    /// Accepted for HMMER compatibility; changes nothing
    #[arg(long, value_name = "N", help_heading = "Output")]
    textw: Option<u32>,

    /// Report models <= this E-value [default: 10.0]
    #[arg(short = 'E', value_name = "X", help_heading = "Reporting thresholds",
          value_parser = positive, conflicts_with_all = ["t", "cut_ga", "cut_nc", "cut_tc"])]
    e: Option<f64>,
    /// Report models >= this score
    #[arg(short = 'T', value_name = "X", help_heading = "Reporting thresholds",
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    t: Option<f64>,
    /// Report domains <= this E-value [default: 10.0]
    #[arg(long = "domE", value_name = "X", help_heading = "Reporting thresholds",
          value_parser = positive, conflicts_with_all = ["dom_t", "cut_ga", "cut_nc", "cut_tc"])]
    dom_e: Option<f64>,
    /// Report domains >= this score
    #[arg(long = "domT", value_name = "X", help_heading = "Reporting thresholds",
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    dom_t: Option<f64>,

    /// Models <= this E-value are significant [default: 0.01]
    #[arg(long = "incE", value_name = "X", help_heading = "Inclusion thresholds",
          value_parser = positive, conflicts_with_all = ["inc_t", "cut_ga", "cut_nc", "cut_tc"])]
    inc_e: Option<f64>,
    /// Models >= this score are significant
    #[arg(long = "incT", value_name = "X", help_heading = "Inclusion thresholds",
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    inc_t: Option<f64>,
    /// Domains <= this E-value are significant [default: 0.01]
    #[arg(long = "incdomE", value_name = "X", help_heading = "Inclusion thresholds",
          value_parser = positive, conflicts_with_all = ["incdom_t", "cut_ga", "cut_nc", "cut_tc"])]
    incdom_e: Option<f64>,
    /// Domains >= this score are significant
    #[arg(long = "incdomT", value_name = "X", help_heading = "Inclusion thresholds",
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    incdom_t: Option<f64>,

    /// Use each profile's GA gathering cutoffs for all thresholds
    #[arg(long = "cut_ga", help_heading = "Model cutoffs", conflicts_with_all = ["cut_nc", "cut_tc"])]
    cut_ga: bool,
    /// Use each profile's NC noise cutoffs for all thresholds
    #[arg(
        long = "cut_nc",
        help_heading = "Model cutoffs",
        conflicts_with = "cut_tc"
    )]
    cut_nc: bool,
    /// Use each profile's TC trusted cutoffs for all thresholds
    #[arg(long = "cut_tc", help_heading = "Model cutoffs")]
    cut_tc: bool,

    /// Turn all heuristic filters off (slower, more sensitive)
    #[arg(long, help_heading = "Filters", conflicts_with_all = ["f1", "f2", "f3", "nobias"])]
    max: bool,
    /// MSV filter threshold: promote hits with P <= F1 [default: 0.02]
    #[arg(long = "F1", value_name = "X", help_heading = "Filters")]
    f1: Option<f64>,
    /// Viterbi filter threshold: promote hits with P <= F2 [default: 1e-3]
    #[arg(long = "F2", value_name = "X", help_heading = "Filters")]
    f2: Option<f64>,
    /// Forward filter threshold: promote hits with P <= F3 [default: 1e-5]
    #[arg(long = "F3", value_name = "X", help_heading = "Filters")]
    f3: Option<f64>,
    /// Turn off the composition bias filter
    #[arg(long, help_heading = "Filters")]
    nobias: bool,

    /// Turn off the biased-composition score corrections (null2)
    #[arg(long, help_heading = "Other")]
    nonull2: bool,
    /// Number of comparisons for E-values [default: the number of models]
    #[arg(short = 'Z', value_name = "X", help_heading = "Other", value_parser = positive)]
    z: Option<f64>,
    /// Number of significant models for domain E-values [default: the number reported]
    #[arg(long = "domZ", value_name = "X", help_heading = "Other", value_parser = positive)]
    dom_z: Option<f64>,
    /// Random number seed (0: one arbitrary seed, results not reproducible)
    #[arg(long, value_name = "N", default_value_t = 42, help_heading = "Other")]
    seed: u32,
    /// Query format: only fasta is read
    #[arg(long, value_name = "S", help_heading = "Other")]
    qformat: Option<String>,
    /// Parse the database's text even if its cache (from mmhm hmmpress) is fresh
    #[arg(long = "no-cache", help_heading = "Other")]
    no_cache: bool,
    /// Worker threads; 0 runs on one [default: $LSB_DJOB_NUMPROC, else min(8, cores)]
    #[arg(long, value_name = "N", help_heading = "Other")]
    cpu: Option<usize>,
}

fn positive(s: &str) -> Result<f64, String> {
    match s.parse::<f64>() {
        Ok(x) if x > 0.0 => Ok(x),
        Ok(_) => Err("must be > 0".into()),
        Err(e) => Err(e.to_string()),
    }
}

impl SearchArgs {
    fn options(&self) -> Options {
        let pick = |e: Option<f64>, t: Option<f64>, d: f64| match (e, t) {
            (_, Some(t)) => Thresh::T(t),
            (Some(e), None) => Thresh::E(e),
            (None, None) => Thresh::E(d),
        };
        Options {
            rep: pick(self.e, self.t, 10.0),
            domrep: pick(self.dom_e, self.dom_t, 10.0),
            inc: pick(self.inc_e, self.inc_t, 0.01),
            incdom: pick(self.incdom_e, self.incdom_t, 0.01),
            cutoff: if self.cut_ga {
                Some(Cutoff::Ga)
            } else if self.cut_nc {
                Some(Cutoff::Nc)
            } else if self.cut_tc {
                Some(Cutoff::Tc)
            } else {
                None
            },
            z: self.z,
            dom_z: self.dom_z,
            max: self.max,
            f1: self.f1,
            f2: self.f2,
            f3: self.f3,
            nobias: self.nobias,
            nonull2: self.nonull2,
            seed: self.seed,
        }
    }
}

fn threads(cpu: Option<usize>) -> usize {
    match cpu {
        Some(0) => 1,
        Some(n) => n,
        None => std::env::var("LSB_DJOB_NUMPROC")
            .ok()
            .and_then(|v| v.trim().parse().ok())
            .filter(|&n: &usize| n > 0)
            .unwrap_or_else(|| {
                std::thread::available_parallelism()
                    .map_or(1, |n| n.get())
                    .min(8)
            }),
    }
}

/// The provenance record (mm-io), taken before any output is created, so the inputs'
/// fingerprints are of the files as they were read.
fn provenance(off: bool, full: bool, inputs: &[&str]) -> mmio::Provenance {
    mmio::provenance!()
        .args(command_line().into_iter().skip(1))
        .off(off)
        .full(full)
        .inputs(inputs)
}

/// Writes the provenance line as the first line of an output just created at `path` ("-" is
/// stdout), if it is a file and the record is on.
fn write_provenance(
    prov: &mmio::Provenance,
    path: &str,
    w: &mut BufWriter<Box<dyn Write>>,
) -> Result<(), String> {
    let p = (path != "-").then(|| std::path::Path::new(path));
    if prov.wanted(p) {
        prov.write_table(w)
            .map_err(|e| format!("write failed: {e}"))?;
    }
    Ok(())
}

fn create(path: &str, what: &str) -> Result<BufWriter<Box<dyn Write>>, String> {
    let w: Box<dyn Write> = if path == "-" {
        Box::new(io::stdout())
    } else {
        Box::new(
            File::create(path)
                .map_err(|e| format!("failed to open {what} {path} for writing: {e}"))?,
        )
    };
    Ok(BufWriter::new(w))
}

/// What the run log's start line names, from a subcommand's arguments.
struct RunInfo<'a> {
    command: &'static str,
    cpu: Option<usize>,
    inputs: Vec<&'a str>,
    no_provenance: bool,
    /// The per-query summary goes to stdout (no `-o`).
    to_stdout: bool,
}

impl Cmd {
    fn run_info(&self) -> RunInfo<'_> {
        let to_stdout = |o: &Option<String>| o.as_deref().is_none_or(|o| o == "-");
        match self {
            Cmd::Hmmsearch(a) => RunInfo {
                command: "hmmsearch",
                cpu: a.cpu,
                inputs: vec![&a.hmmfile, &a.seqdb],
                no_provenance: a.no_provenance,
                to_stdout: to_stdout(&a.output),
            },
            Cmd::Nhmmer(a) => RunInfo {
                command: "nhmmer",
                cpu: a.cpu,
                inputs: vec![&a.queryfile, &a.seqfile],
                no_provenance: a.no_provenance,
                to_stdout: to_stdout(&a.output),
            },
            Cmd::Hmmscan(a) => RunInfo {
                command: "hmmscan",
                cpu: a.cpu,
                inputs: vec![&a.hmmdb, &a.seqfile],
                no_provenance: a.no_provenance,
                to_stdout: to_stdout(&a.output),
            },
            Cmd::Nhmmscan(a) => RunInfo {
                command: "nhmmscan",
                cpu: a.cpu,
                inputs: vec![&a.hmmdb, &a.seqfile],
                no_provenance: a.no_provenance,
                to_stdout: to_stdout(&a.output),
            },
            Cmd::Cmsearch(a) => RunInfo {
                command: "cmsearch",
                cpu: a.cpu,
                inputs: vec![&a.cmfile, &a.seqfile],
                no_provenance: a.no_provenance,
                to_stdout: to_stdout(&a.output),
            },
            Cmd::Cmscan(a) => RunInfo {
                command: "cmscan",
                cpu: a.cpu,
                inputs: vec![&a.cmdb, &a.seqfile],
                no_provenance: a.no_provenance,
                to_stdout: to_stdout(&a.output),
            },
            Cmd::Hmmalign(a) => RunInfo {
                command: "hmmalign",
                cpu: a.cpu,
                inputs: vec![&a.hmmfile, &a.seqfile],
                no_provenance: a.no_provenance,
                to_stdout: to_stdout(&a.output),
            },
            Cmd::Hmmbuild(a) => RunInfo {
                command: "hmmbuild",
                cpu: a.cpu.as_ref().map(|c| c.v),
                inputs: vec![&a.msafile],
                no_provenance: a.no_provenance,
                to_stdout: to_stdout(&a.output),
            },
            Cmd::Hmmfetch(a) => RunInfo {
                command: "hmmfetch",
                cpu: None,
                inputs: vec![&a.hmmfile],
                no_provenance: true,
                to_stdout: !a.index && a.output.is_none() && !a.outkey,
            },
            Cmd::Hmmpress(a) => RunInfo {
                command: "hmmpress",
                cpu: a.cpu,
                inputs: vec![&a.hmmfile],
                no_provenance: false,
                to_stdout: true,
            },
        }
    }
}

/// The size of the sequence file `path` for its progress line, when it is plain text: the
/// count is of the text as read, so a compressed file (or stdin) has no total.
fn text_size(path: &str) -> Option<u64> {
    use mmft::io::input::{Compression, file_compression};
    if path == "-" || file_compression(path).ok()? != Compression::Plain {
        return None;
    }
    std::fs::metadata(path)
        .ok()
        .filter(|m| m.is_file())
        .map(|m| m.len())
}

/// A progress line through a sequence file, counting its text once it has been searched (the
/// file is read ahead of the search, a buffer or a segment at a time).
struct Through {
    p: Progress,
    at: u64,
}

impl Through {
    fn new(label: &str, path: &str) -> Through {
        Through {
            p: mmio::log::progress(label, text_size(path), Unit::Bytes),
            at: 0,
        }
    }

    /// The work has got `pos` bytes through the text ([`FastaStream::text_read`]).
    fn to(&mut self, pos: u64) {
        if pos > self.at {
            self.p.add(pos - self.at);
            self.at = pos;
        }
    }

    fn finish(self) {
        self.p.finish();
    }
}

fn open_stream(path: &str, abc: Alphabet, nt: usize) -> Result<FastaStream, String> {
    FastaStream::open_threads(path, abc, decode_threads(nt)).map_err(|e| e.to_string())
}

/// `n thing` or `n things`.
fn plural(n: usize, thing: &str) -> String {
    format!("{n} {thing}{}", if n == 1 { "" } else { "s" })
}

/// Where a scan's database came from, for its step line.
fn loaded_from(from: LoadedFrom, db: &str) -> String {
    match from {
        LoadedFrom::Cache => format!("its cache {db}.mmhm"),
        LoadedFrom::Text | LoadedFrom::StaleCache => db.to_string(),
    }
}

/// ctime(3)'s layout, in UTC ("Tue Dec  8 14:52:29 2026").
fn ctime_utc() -> String {
    let s = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs() as i64);
    let (days, rem) = (s.div_euclid(86400), s.rem_euclid(86400));
    // civil_from_days (Howard Hinnant)
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    let wd = ["Thu", "Fri", "Sat", "Sun", "Mon", "Tue", "Wed"][days.rem_euclid(7) as usize];
    let mn = [
        "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
    ][(m - 1) as usize];
    format!(
        "{wd} {mn} {d:2} {:02}:{:02}:{:02} {y}",
        rem / 3600,
        rem / 60 % 60,
        rem % 60
    )
}

fn hmmsearch(a: &SearchArgs) -> Result<(), String> {
    if a.ali.is_some() || a.pfamtblout.is_some() {
        return Err("-A and --pfamtblout are not supported".into());
    }
    if let Some(f) = &a.tformat
        && !f.eq_ignore_ascii_case("fasta")
    {
        return Err(format!("--tformat {f}: only fasta targets are read"));
    }
    let opts = a.options();
    let nt = threads(a.cpu);
    rayon::ThreadPoolBuilder::new()
        .num_threads(nt)
        .build_global()
        .map_err(|e| e.to_string())?;

    let prov = provenance(a.no_provenance, a.provenance_full, &[&a.hmmfile, &a.seqdb]);
    let out_path = a.output.as_deref().unwrap_or("-");
    let mut out = create(out_path, "output file")?;
    write_provenance(&prov, out_path, &mut out)?;
    let mut tbl = a
        .tblout
        .as_deref()
        .map(|p| create(p, "tabular per-seq output file"))
        .transpose()?;
    if let (Some(t), Some(p)) = (&mut tbl, a.tblout.as_deref()) {
        write_provenance(&prov, p, t)?;
    }
    let mut dom = a
        .domtblout
        .as_deref()
        .map(|p| create(p, "tabular per-dom output file"))
        .transpose()?;
    if let (Some(d), Some(p)) = (&mut dom, a.domtblout.as_deref()) {
        write_provenance(&prov, p, d)?;
    }

    let mut reader = HmmReader::open(&a.hmmfile).map_err(|e| e.to_string())?;
    let first = reader
        .read()
        .map_err(|e| format!("{}: {e}", a.hmmfile))?
        .ok_or_else(|| format!("{}: no models", a.hmmfile))?;
    let abc = first.alphabet;
    step!("reading the target sequences in {}", a.seqdb);
    let reading = mmio::log::progress("reading", text_size(&a.seqdb), Unit::Bytes);
    let input = open_input(&a.seqdb, decode_threads(nt)).map_err(|e| e.to_string())?;
    let seqs = read_fasta_from(reading.reader(input), &a.seqdb, abc).map_err(|e| e.to_string())?;
    reading.finish();
    let nres: usize = seqs.iter().map(|s| s.dsq.len()).sum();
    step!(
        "searching {} sequences ({} residues) with the models in {}",
        fmt::count(seqs.len() as u64),
        fmt::count(nres as u64),
        a.hmmfile
    );
    let searching = mmio::log::progress("searching", None, Unit::Count("models"));
    let mut nhits = 0;

    let io_err = |e: io::Error| format!("write failed: {e}");
    // Models are read on their own thread, a batch ahead, parsed in parallel on the pool.
    let batch_size = (nt * 2).max(4);
    let hmmfile = a.hmmfile.clone();
    let (tx, rx) = std::sync::mpsc::sync_channel::<Result<Vec<Hmm>, String>>(1);
    let reader_thread = std::thread::spawn(move || {
        let mut batch = vec![first];
        loop {
            let before = batch.len();
            let r = reader.read_batch(batch_size - before, &mut batch);
            // a short batch is the end of the file, but what follows its last model (a broken
            // one, say) is only read by the next call: the file ends when a call adds nothing
            let eof = r.is_ok() && batch.len() == before;
            // a model of another alphabet ends the file as an error, after the ones before it
            let bad = batch.iter().position(|h| h.alphabet != abc);
            let err = match (bad, r) {
                (Some(i), _) => {
                    batch.truncate(i);
                    Some(format!("HMM file {hmmfile} contains different alphabets"))
                }
                (None, Err(e)) => Some(format!("{hmmfile}: {e}")),
                (None, Ok(())) => None,
            };
            let last = err.is_some() || eof;
            if !batch.is_empty() && tx.send(Ok(std::mem::take(&mut batch))).is_err() {
                return;
            }
            if let Some(e) = err {
                let _ = tx.send(Err(e));
            }
            if last {
                return;
            }
        }
    });

    let mut nquery = 0;
    let mut write = |hmm: &Hmm, res: QueryResult| -> Result<(), String> {
        nquery += 1;
        searching.add(1);
        nhits += res.hits.nreported;
        let q = Query {
            name: &hmm.name,
            acc: hmm.acc.as_deref(),
        };
        if let Some(t) = &mut tbl {
            tblout::targets(t, &q, &res, nquery == 1).map_err(io_err)?;
        }
        if let Some(d) = &mut dom {
            tblout::domains(d, &q, &res, nquery == 1).map_err(io_err)?;
        }
        let c = &res.counts;
        writeln!(
            out,
            "{}\tM={}\ttargets={}\tresidues={}\tpast_msv={}\tpast_bias={}\tpast_vit={}\tpast_fwd={}\treported={}\tincluded={}",
            hmm.name,
            hmm.m,
            c.nseqs,
            c.nres,
            c.n_past_msv,
            c.n_past_bias,
            c.n_past_vit,
            c.n_past_fwd,
            res.hits.nreported,
            res.hits.nincluded
        )
        .map_err(io_err)
    };

    // Fewer queries than threads: each is split over the targets, all at once. Otherwise each
    // query is one task, searched serially: tasks start as models arrive, at most a few per
    // thread ahead of the oldest unwritten one, and results are written in file order.
    let mut queue: std::collections::VecDeque<Hmm> = Default::default();
    let mut reader_err = None;
    let mut ended = false;
    let next_batch = |queue: &mut std::collections::VecDeque<Hmm>,
                      reader_err: &mut Option<String>,
                      ended: &mut bool| {
        if *ended {
            return;
        }
        match rx.recv() {
            Ok(Ok(b)) => queue.extend(b),
            Ok(Err(e)) => {
                *reader_err = Some(e);
                *ended = true;
            }
            Err(_) => *ended = true,
        }
    };
    next_batch(&mut queue, &mut reader_err, &mut ended);
    if queue.len() < nt {
        next_batch(&mut queue, &mut reader_err, &mut ended);
    }
    let seqs = std::sync::Arc::new(seqs);
    if ended && queue.len() < nt {
        let few: Vec<Hmm> = queue.drain(..).collect();
        let results: Vec<Result<QueryResult, String>> = few
            .par_iter()
            .map(|h| search(h, &seqs, &opts).map_err(|e| e.to_string()))
            .collect();
        for (hmm, res) in few.iter().zip(results) {
            write(hmm, res?)?;
        }
    } else {
        let opts = std::sync::Arc::new(opts);
        type Done = (usize, Hmm, Result<QueryResult, String>);
        let (dtx, drx) = std::sync::mpsc::channel::<Done>();
        let ahead = nt * 4;
        let (mut spawned, mut written) = (0usize, 0usize);
        let mut ready = std::collections::BTreeMap::new();
        loop {
            while spawned < written + ahead {
                if queue.is_empty() {
                    if ended {
                        break;
                    }
                    next_batch(&mut queue, &mut reader_err, &mut ended);
                    continue;
                }
                let h = queue.pop_front().unwrap();
                let (i, seqs, opts, dtx) = (spawned, seqs.clone(), opts.clone(), dtx.clone());
                rayon::spawn(move || {
                    let r = search_serial(&h, &seqs, &opts).map_err(|e| e.to_string());
                    let _ = dtx.send((i, h, r));
                });
                spawned += 1;
            }
            if written == spawned {
                break;
            }
            let (i, h, r) = drx.recv().map_err(|_| "a search task failed".to_string())?;
            ready.insert(i, (h, r));
            while let Some((h, r)) = ready.remove(&written) {
                write(&h, r?)?;
                written += 1;
            }
        }
    }
    reader_thread
        .join()
        .map_err(|_| "model reader thread failed".to_string())?;
    if let Some(e) = reader_err {
        return Err(e);
    }
    searching.finish();
    step!(
        "searched with {}: {} reported",
        plural(nquery, "model"),
        plural(nhits, "hit")
    );

    let cmdline = std::env::args().collect::<Vec<_>>().join(" ") + " ";
    let cwd = std::env::current_dir().map_or("[unknown]".into(), |p| p.display().to_string());
    let date = ctime_utc();
    for w in [tbl.as_mut(), dom.as_mut()].into_iter().flatten() {
        tblout::tail(w, "hmmsearch", &a.hmmfile, &a.seqdb, &cmdline, &cwd, &date)
            .map_err(io_err)?;
        w.flush().map_err(io_err)?;
    }
    out.flush().map_err(io_err)?;
    Ok(())
}

impl ScanArgs {
    fn options(&self) -> Options {
        let pick = |e: Option<f64>, t: Option<f64>, d: f64| match (e, t) {
            (_, Some(t)) => Thresh::T(t),
            (Some(e), None) => Thresh::E(e),
            (None, None) => Thresh::E(d),
        };
        Options {
            rep: pick(self.e, self.t, 10.0),
            domrep: pick(self.dom_e, self.dom_t, 10.0),
            inc: pick(self.inc_e, self.inc_t, 0.01),
            incdom: pick(self.incdom_e, self.incdom_t, 0.01),
            cutoff: if self.cut_ga {
                Some(Cutoff::Ga)
            } else if self.cut_nc {
                Some(Cutoff::Nc)
            } else if self.cut_tc {
                Some(Cutoff::Tc)
            } else {
                None
            },
            z: self.z,
            dom_z: self.dom_z,
            max: self.max,
            f1: self.f1,
            f2: self.f2,
            f3: self.f3,
            nobias: self.nobias,
            nonull2: self.nonull2,
            seed: self.seed,
        }
    }
}

/// Query sequences read a block at a time.
struct SeqBlocks {
    s: FastaStream,
    eof: bool,
}

impl SeqBlocks {
    /// Up to `max_seqs` records, or fewer once they hold `max_res` residues; a read error
    /// comes after the records before it.
    fn next(&mut self, max_seqs: usize, max_res: usize) -> (Vec<Seq>, Option<String>) {
        const TEXT: usize = 1 << 20;
        let mut block = Vec::new();
        let mut res = 0;
        while !self.eof && block.len() < max_seqs && res < max_res {
            let mut dsq = Vec::new();
            let (name, desc) = match self.s.next(&mut dsq, TEXT) {
                Ok(Event::Seq { name, desc }) => (name, desc),
                Ok(Event::Eof) => {
                    self.eof = true;
                    break;
                }
                Ok(Event::Residues { .. }) => unreachable!("residues outside a record"),
                Err(e) => {
                    self.eof = true;
                    return (block, Some(e.to_string()));
                }
            };
            loop {
                match self.s.next(&mut dsq, TEXT) {
                    Ok(Event::Residues { last: true }) => break,
                    Ok(Event::Residues { last: false }) => {}
                    Ok(e) => unreachable!("{e:?} inside a record"),
                    Err(e) => {
                        self.eof = true;
                        return (block, Some(e.to_string()));
                    }
                }
            }
            res += dsq.len();
            block.push(Seq { name, desc, dsq });
        }
        (block, None)
    }
}

/// Query sequences searched at a time: blocks this many sequences long ...
const SCAN_BLOCK_SEQS: usize = 512;
/// ... or holding this many residues.
const SCAN_BLOCK_RES: usize = 1 << 17;

fn hmmscan(a: &ScanArgs) -> Result<(), String> {
    if a.ali.is_some() || a.pfamtblout.is_some() {
        return Err("-A and --pfamtblout are not supported".into());
    }
    if let Some(f) = &a.qformat
        && !f.eq_ignore_ascii_case("fasta")
    {
        return Err(format!("--qformat {f}: only fasta queries are read"));
    }
    let opts = a.options();
    let nt = threads(a.cpu);
    rayon::ThreadPoolBuilder::new()
        .num_threads(nt)
        .build_global()
        .map_err(|e| e.to_string())?;

    let prov = provenance(a.no_provenance, a.provenance_full, &[&a.hmmdb, &a.seqfile]);
    // the whole database, configured, before any output (hmmscan needs it pressed): from its
    // cache if that is fresh, else from the text
    step!("loading the models in {}", a.hmmdb);
    let (mut db, from) = ScanDb::open(&a.hmmdb, &opts, !a.no_cache).map_err(|e| e.to_string())?;
    if from == LoadedFrom::StaleCache {
        warn!("{}", press::stale_warning(&a.hmmdb));
    }
    detail!(
        "loaded {} from {}",
        plural(db.len(), "model"),
        loaded_from(from, &a.hmmdb)
    );
    if db.streamed() {
        detail!(
            "the models are read from the cache for each block of queries (MMHM_SCAN_STREAM=never holds them all)"
        );
    }
    let (block_seqs, block_res) = db.block_size().unwrap_or((SCAN_BLOCK_SEQS, SCAN_BLOCK_RES));
    let mut queries = SeqBlocks {
        s: open_stream(&a.seqfile, db.alphabet, nt)?,
        eof: false,
    };
    let mut scanning = Through::new("scanning", &a.seqfile);
    step!(
        "scanning the sequences in {} against {}",
        a.seqfile,
        plural(db.len(), "model")
    );
    let mut nhits = 0;

    let out_path = a.output.as_deref().unwrap_or("-");
    let mut out = create(out_path, "output file")?;
    write_provenance(&prov, out_path, &mut out)?;
    let mut tbl = a
        .tblout
        .as_deref()
        .map(|p| create(p, "tabular per-seq output file"))
        .transpose()?;
    if let (Some(t), Some(p)) = (&mut tbl, a.tblout.as_deref()) {
        write_provenance(&prov, p, t)?;
    }
    let mut dom = a
        .domtblout
        .as_deref()
        .map(|p| create(p, "tabular per-dom output file"))
        .transpose()?;
    if let (Some(d), Some(p)) = (&mut dom, a.domtblout.as_deref()) {
        write_provenance(&prov, p, d)?;
    }

    let io_err = |e: io::Error| format!("write failed: {e}");
    let mut nquery = 0;
    loop {
        let (block, read_err) = queries.next(block_seqs, block_res);
        let scanned = db.scan(&block);
        for (sq, res) in block.iter().zip(&scanned.results) {
            nquery += 1;
            nhits += res.hits.nreported;
            let q = Query {
                name: &sq.name,
                acc: None,
            };
            if let Some(t) = &mut tbl {
                tblout::targets(t, &q, res, nquery == 1).map_err(io_err)?;
            }
            if let Some(d) = &mut dom {
                tblout::domains(d, &q, res, nquery == 1).map_err(io_err)?;
            }
            let c = &res.counts;
            writeln!(
                out,
                "{}\tL={}\tmodels={}\tnodes={}\tpast_msv={}\tpast_bias={}\tpast_vit={}\tpast_fwd={}\treported={}\tincluded={}",
                sq.name,
                sq.dsq.len(),
                c.nseqs,
                c.nres,
                c.n_past_msv,
                c.n_past_bias,
                c.n_past_vit,
                c.n_past_fwd,
                res.hits.nreported,
                res.hits.nincluded
            )
            .map_err(io_err)?;
        }
        scanning.to(queries.s.text_read());
        if let Some(e) = scanned.err {
            return Err(e.to_string());
        }
        if let Some(e) = read_err {
            return Err(e);
        }
        if queries.eof {
            break;
        }
    }
    scanning.finish();
    step!(
        "scanned {}: {} reported",
        plural(nquery, "sequence"),
        plural(nhits, "hit")
    );

    let cmdline = std::env::args().collect::<Vec<_>>().join(" ") + " ";
    let cwd = std::env::current_dir().map_or("[unknown]".into(), |p| p.display().to_string());
    let date = ctime_utc();
    for w in [tbl.as_mut(), dom.as_mut()].into_iter().flatten() {
        tblout::tail_scan(w, "hmmscan", &a.seqfile, &a.hmmdb, &cmdline, &cwd, &date)
            .map_err(io_err)?;
        w.flush().map_err(io_err)?;
    }
    out.flush().map_err(io_err)?;
    Ok(())
}

impl NhmmerArgs {
    fn options(&self) -> Result<LongOptions, String> {
        let pick = |e: Option<f64>, t: Option<f64>, d: f64| match (e, t) {
            (_, Some(t)) => Thresh::T(t),
            (Some(e), None) => Thresh::E(e),
            (None, None) => Thresh::E(d),
        };
        if let Some(b) = self.w_beta
            && !(0.0..=1.0).contains(&b)
        {
            return Err("Invalid window-length beta value".into());
        }
        let w_length = match self.w_length {
            Some(w) if w < 4 => return Err("Invalid window length value".into()),
            w => w.map(|w| w as usize),
        };
        Ok(LongOptions {
            rep: pick(self.e, self.t, 10.0),
            inc: pick(self.inc_e, self.inc_t, 0.01),
            cutoff: if self.cut_ga {
                Some(Cutoff::Ga)
            } else if self.cut_nc {
                Some(Cutoff::Nc)
            } else if self.cut_tc {
                Some(Cutoff::Tc)
            } else {
                None
            },
            z: self.z,
            max: self.max,
            f1: self.f1,
            f2: self.f2,
            f3: self.f3,
            nobias: self.nobias,
            nonull2: self.nonull2,
            seed: self.seed,
            w_length,
            w_beta: self.w_beta,
            strands: if self.watson {
                Strands::Top
            } else if self.crick {
                Strands::Bottom
            } else {
                Strands::Both
            },
            block_length: self.block_length.map_or(BLOCK_LENGTH, |b| b as usize),
            b1: self.b1,
            b2: self.b2,
            b3: self.b3,
        })
    }
}

/// nhmmer's check of the target file without `--dna`/`--rna` (`esl_sqfile_GuessAlphabet`):
/// Easel's guess from the letters among the first 4000 residues of the first sequence must be
/// DNA or RNA. An assembly that opens with telomeric repeats (no G) can't be guessed, and
/// HMMER refuses it; so does this.
fn check_target_alphabet(path: &str) -> Result<(), String> {
    use std::io::BufRead;
    let f: Box<dyn io::Read + Send> = if path == "-" {
        Box::new(File::open(path).map_err(|e| format!("{path}: {e}"))?)
    } else {
        open_input(path, 1).map_err(|e| e.to_string())?
    };
    let mut ct = [0i64; 26];
    let (mut nres, mut seen) = (0, false);
    for line in io::BufReader::new(f).split(b'\n') {
        let line = line.map_err(|e| format!("{path}: {e}"))?;
        if line.first() == Some(&b'>') {
            if seen {
                break;
            }
            seen = true;
            continue;
        }
        for &c in line
            .iter()
            .filter(|c| !c.is_ascii_whitespace() && !c.is_ascii_digit())
        {
            if nres == 4000 {
                break;
            }
            nres += 1;
            if c.is_ascii_alphabetic() {
                ct[(c.to_ascii_uppercase() - b'A') as usize] += 1;
            }
        }
        if nres == 4000 {
            break;
        }
    }
    let count = |s: &[u8]| {
        s.iter().fold((0i64, 0), |(n, x), &c| {
            let v = ct[(c - b'A') as usize];
            (n + v, x + (v > 0) as i32)
        })
    };
    let n: i64 = ct.iter().sum();
    let (n1, x1) = count(b"EFIJLOPQZ");
    let (n2, x2) = count(b"ACG");
    let (n3, x3) = count(b"DHKMRSVWY");
    let at = |c: u8| ct[(c - b'A') as usize];
    let (nt, nu, nx, nn) = (at(b'T'), at(b'U'), at(b'X'), at(b'N'));
    let (xt, xu, xn) = ((nt > 0) as i32, (nu > 0) as i32, (nn > 0) as i32);
    let nucleic = if n <= 10 {
        None
    } else if n > 2000 && nn == n {
        Some(true)
    } else if n1 > 0 {
        Some(false)
    } else if ((n - (n2 + nt + nn)) as f64 <= 0.02 * n as f64 && x2 + xt == 4)
        || ((n - (n2 + nu + nn)) as f64 <= 0.02 * n as f64 && x2 + xu == 4)
    {
        Some(true) // DNA, or RNA
    } else if (n - (n1 + n2 + n3 + nn + nt + nx)) as f64 <= 0.02 * n as f64
        && n3 > n2
        && x1 + x2 + x3 + xn + xt >= 15
    {
        Some(false)
    } else {
        None
    };
    match nucleic {
        None => Err(format!(
            "Unable to guess alphabet for target sequence database file {path}"
        )),
        Some(false) => Err("Invalid alphabet type in target for nhmmer. Expect DNA or RNA.".into()),
        Some(true) => Ok(()),
    }
}

fn nhmmer(a: &NhmmerArgs) -> Result<(), String> {
    if a.ali.is_some() || a.dfamtblout.is_some() || a.aliscoresout.is_some() || a.hmmout.is_some() {
        return Err("-A, --dfamtblout, --aliscoresout and --hmmout are not supported".into());
    }
    if let Some(f) = &a.tformat
        && !f.eq_ignore_ascii_case("fasta")
    {
        return Err(format!("--tformat {f}: only fasta targets are read"));
    }
    let opts = a.options()?;
    let nt = threads(a.cpu);
    rayon::ThreadPoolBuilder::new()
        .num_threads(nt)
        .build_global()
        .map_err(|e| e.to_string())?;

    let prov = provenance(
        a.no_provenance,
        a.provenance_full,
        &[&a.queryfile, &a.seqfile],
    );
    let out_path = a.output.as_deref().unwrap_or("-");
    let mut out = create(out_path, "output file")?;
    write_provenance(&prov, out_path, &mut out)?;
    let mut tbl = a
        .tblout
        .as_deref()
        .map(|p| create(p, "tabular per-seq output file"))
        .transpose()?;
    if let (Some(t), Some(p)) = (&mut tbl, a.tblout.as_deref()) {
        write_provenance(&prov, p, t)?;
    }
    let io_err = |e: io::Error| format!("write failed: {e}");

    // Queries are searched a batch at a time, every query of a batch in one pass over the
    // target, which is read a segment at a time (memory: a few segments, not the genome) while
    // the one before is searched. Each pass rereads the target (a few seconds a Gb, while the
    // search goes on), and each query of a pass holds its profiles and Forward emission
    // generations (about 2 MB for a Dfam model of M 3500), so a pass is 4 queries a thread;
    // from stdin, which can't be reread, every query is one pass.
    let per_pass = if a.seqfile == "-" {
        usize::MAX
    } else {
        (4 * nt).max(4)
    };
    if a.seqfile != "-" {
        detail!("up to {} a pass over the target", plural(per_pass, "model"));
    }
    if let Ok(k) = std::env::var("MMHM_MATRIX_SETS") {
        detail!("domain definition's matrices held to {k} full-length hits of the longest model");
    }
    let mut reader = HmmReader::open(&a.queryfile).map_err(|e| e.to_string())?;
    let mut abc = None;
    let mut nquery = 0;
    let mut nhits = 0;
    loop {
        let mut batch = Vec::new();
        // a model that can't be read ends the run, after the ones before it (as nhmmer)
        let mut read_err = None;
        while batch.len() < per_pass {
            let hmm = match reader.read() {
                Ok(Some(h)) => h,
                Ok(None) => break,
                Err(e) => {
                    read_err = Some(format!("{}: {e}", a.queryfile));
                    break;
                }
            };
            let want = if a.dna {
                Some(mmhm::Alphabet::Dna)
            } else if a.rna {
                Some(mmhm::Alphabet::Rna)
            } else {
                abc
            };
            if abc.is_none() && want.is_none() && !hmm.alphabet.is_nucleic() {
                return Err("Invalid alphabet type in query for nhmmer. Expect DNA or RNA.".into());
            }
            if !hmm.alphabet.is_nucleic() || want.is_some_and(|w| w != hmm.alphabet) {
                read_err = Some(format!("Error reading hmm from file {} (10)", a.queryfile));
                break;
            }
            // As nhmmer: the target file is checked once the first model has been read.
            if abc.is_none() && !a.dna && !a.rna {
                check_target_alphabet(&a.seqfile)?;
            }
            abc = Some(hmm.alphabet);
            batch.push(hmm);
        }
        let full = batch.len() == per_pass;
        if !batch.is_empty() {
            let abc = batch[0].alphabet;
            let stream = open_stream(&a.seqfile, abc, nt)?;
            let mut searching = Through::new("searching", &a.seqfile);
            step!(
                "searching the sequences in {} with {}",
                a.seqfile,
                if nquery == 0 && !full {
                    plural(batch.len(), "model")
                } else {
                    format!("models {}-{}", nquery + 1, nquery + batch.len())
                }
            );
            let results = ltstream::nhmmer_segments_progress(
                &batch,
                stream,
                abc,
                &opts,
                ltstream::SEG_BLOCKS,
                &mut |pos| searching.to(pos),
            )
            .map_err(|e| e.to_string())?;
            searching.finish();
            for (hmm, res) in batch.iter().zip(results) {
                let res = res.map_err(|e| e.to_string())?;
                nquery += 1;
                nhits += res.nreported;
                let q = Query {
                    name: &hmm.name,
                    acc: hmm.acc.as_deref(),
                };
                if let Some(t) = &mut tbl {
                    tblout::targets_long(t, &q, &res, nquery == 1).map_err(io_err)?;
                }
                let c = &res.counts;
                writeln!(
                    out,
                    "{}\tM={}\tW={}\ttargets={}\tresidues={}\tpast_ssv={}\tpast_bias={}\tpast_vit={}\tpast_fwd={}\thits={}\treported={}\tincluded={}",
                    hmm.name,
                    hmm.m,
                    res.max_length,
                    c.nseqs,
                    c.nres,
                    c.past_msv,
                    c.past_bias,
                    c.past_vit,
                    c.past_fwd,
                    c.n_hits,
                    res.nreported,
                    res.nincluded
                )
                .map_err(io_err)?;
            }
        }
        if let Some(e) = read_err {
            return Err(e);
        }
        if !full {
            break;
        }
    }
    step!(
        "searched with {}: {} reported",
        plural(nquery, "model"),
        plural(nhits, "hit")
    );

    let cmdline = std::env::args().collect::<Vec<_>>().join(" ") + " ";
    let cwd = std::env::current_dir().map_or("[unknown]".into(), |p| p.display().to_string());
    if let Some(w) = tbl.as_mut() {
        tblout::tail(
            w,
            "nhmmer",
            &a.queryfile,
            &a.seqfile,
            &cmdline,
            &cwd,
            &ctime_utc(),
        )
        .map_err(io_err)?;
        w.flush().map_err(io_err)?;
    }
    out.flush().map_err(io_err)?;
    Ok(())
}

/// `mmhm hmmpress`: the database's cache, one file next to it (no provenance line: it is a
/// binary index, not output).
fn hmmpress(a: &PressArgs) -> Result<(), String> {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads(a.cpu))
        .build_global()
        .map_err(|e| e.to_string())?;
    step!("pressing {}", a.hmmfile);
    let p = press::press(&a.hmmfile, a.force).map_err(|e| e.to_string())?;
    println!(
        "Pressed {} models ({} nodes{}) into {} ({:.1} MB)",
        p.models,
        p.nodes,
        if p.striped {
            ", striped for hmmscan"
        } else {
            ""
        },
        p.path,
        p.bytes as f64 / 1e6
    );
    Ok(())
}

#[derive(Args)]
#[command(arg_required_else_help = true)]
struct NhmmscanArgs {
    /// Profile database, HMMER3 text format (DNA or RNA); it needn't be pressed (mmhm hmmpress
    /// writes an optional cache that loads faster)
    hmmdb: String,
    /// Query sequences, FASTA
    seqfile: String,

    /// Write the per-query summary to FILE, not stdout
    #[arg(short = 'o', value_name = "FILE", help_heading = "Output")]
    output: Option<String>,
    /// Save a table of hits to FILE
    #[arg(long, value_name = "FILE", help_heading = "Output")]
    tblout: Option<String>,
    /// Don't write the provenance line (#mm {json}) at the top of output files (also
    /// MM_NO_PROVENANCE=1); use it for byte-for-byte comparisons with HMMER
    #[arg(long, help_heading = "Output")]
    no_provenance: bool,
    /// Fingerprint whole input files in the provenance line, not just their ends
    #[arg(long, help_heading = "Output")]
    provenance_full: bool,
    /// Not supported (HMMER's Dfam-format table)
    #[arg(long, value_name = "FILE", help_heading = "Output", hide = true)]
    dfamtblout: Option<String>,
    /// Not supported (nhmmscan has no alignment output either)
    #[arg(short = 'A', value_name = "FILE", help_heading = "Output", hide = true)]
    ali: Option<String>,
    /// Not supported
    #[arg(long, value_name = "FILE", help_heading = "Output", hide = true)]
    aliscoresout: Option<String>,
    /// Accepted for HMMER compatibility; changes nothing (no text report is written)
    #[arg(long, help_heading = "Output")]
    acc: bool,
    /// Accepted for HMMER compatibility; changes nothing (no alignments are written)
    #[arg(long, help_heading = "Output")]
    noali: bool,
    /// Accepted for HMMER compatibility; changes nothing
    #[arg(long, help_heading = "Output", conflicts_with = "textw")]
    notextw: bool,
    /// Accepted for HMMER compatibility; changes nothing
    #[arg(long, value_name = "N", help_heading = "Output")]
    textw: Option<u32>,

    /// Report hits <= this E-value [default: 10.0]
    #[arg(short = 'E', value_name = "X", help_heading = "Reporting thresholds",
          value_parser = positive, conflicts_with_all = ["t", "cut_ga", "cut_nc", "cut_tc"])]
    e: Option<f64>,
    /// Report hits >= this score
    #[arg(short = 'T', value_name = "X", help_heading = "Reporting thresholds",
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    t: Option<f64>,
    /// Hits <= this E-value are significant [default: 0.01]
    #[arg(long = "incE", value_name = "X", help_heading = "Inclusion thresholds",
          value_parser = positive, conflicts_with_all = ["inc_t", "cut_ga", "cut_nc", "cut_tc"])]
    inc_e: Option<f64>,
    /// Hits >= this score are significant
    #[arg(long = "incT", value_name = "X", help_heading = "Inclusion thresholds",
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    inc_t: Option<f64>,
    /// Accepted for HMMER compatibility (nhmmscan has no domain thresholds); changes nothing
    #[arg(long = "domE", value_name = "X", hide = true, value_parser = positive,
          conflicts_with_all = ["dom_t", "cut_ga", "cut_nc", "cut_tc"])]
    dom_e: Option<f64>,
    #[arg(long = "domT", value_name = "X", hide = true,
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    dom_t: Option<f64>,
    #[arg(long = "incdomE", value_name = "X", hide = true, value_parser = positive,
          conflicts_with_all = ["incdom_t", "cut_ga", "cut_nc", "cut_tc"])]
    incdom_e: Option<f64>,
    #[arg(long = "incdomT", value_name = "X", hide = true,
          conflicts_with_all = ["cut_ga", "cut_nc", "cut_tc"])]
    incdom_t: Option<f64>,
    #[arg(long = "domZ", value_name = "X", hide = true, value_parser = positive)]
    dom_z: Option<f64>,

    /// Use each profile's GA gathering cutoffs for all thresholds
    #[arg(long = "cut_ga", help_heading = "Model cutoffs", conflicts_with_all = ["cut_nc", "cut_tc"])]
    cut_ga: bool,
    /// Use each profile's NC noise cutoffs for all thresholds
    #[arg(
        long = "cut_nc",
        help_heading = "Model cutoffs",
        conflicts_with = "cut_tc"
    )]
    cut_nc: bool,
    /// Use each profile's TC trusted cutoffs for all thresholds
    #[arg(long = "cut_tc", help_heading = "Model cutoffs")]
    cut_tc: bool,

    /// Turn the Viterbi, Forward and bias filters off (slower, more sensitive); the SSV
    /// filter's threshold becomes 0.3, as in nhmmscan
    #[arg(long, help_heading = "Filters", conflicts_with_all = ["f1", "f2", "f3", "nobias"])]
    max: bool,
    /// SSV filter threshold: promote hits with P <= F1 [default: 0.02]
    #[arg(long = "F1", value_name = "X", help_heading = "Filters")]
    f1: Option<f64>,
    /// Viterbi filter threshold: promote hits with P <= F2 [default: 3e-3]
    #[arg(long = "F2", value_name = "X", help_heading = "Filters")]
    f2: Option<f64>,
    /// Forward filter threshold: promote hits with P <= F3 [default: 3e-5]
    #[arg(long = "F3", value_name = "X", help_heading = "Filters")]
    f3: Option<f64>,
    /// Turn off the composition bias filter
    #[arg(long, help_heading = "Filters")]
    nobias: bool,
    /// Window length for the SSV filter's bias correction
    #[arg(long = "B1", value_name = "N", default_value_t = 110, hide = true,
          conflicts_with_all = ["max", "nobias"])]
    b1: usize,
    /// Window length for the Viterbi filter's bias correction
    #[arg(long = "B2", value_name = "N", default_value_t = 240, hide = true,
          conflicts_with_all = ["max", "nobias"])]
    b2: usize,
    /// Window length for the Forward filter's bias correction
    #[arg(long = "B3", value_name = "N", default_value_t = 1000, hide = true,
          conflicts_with_all = ["max", "nobias"])]
    b3: usize,
    /// Not supported (HMMER's override of the background frequencies)
    #[arg(long, value_name = "FILE", hide = true)]
    bgfile: Option<String>,

    /// Only search the top strand
    #[arg(long, help_heading = "Other", conflicts_with = "crick")]
    watson: bool,
    /// Only search the bottom strand
    #[arg(long, help_heading = "Other")]
    crick: bool,
    /// Turn off the biased-composition score corrections (null2)
    #[arg(long, help_heading = "Other")]
    nonull2: bool,
    /// Accepted as nhmmscan accepts it; changes nothing (E-values count the models)
    #[arg(short = 'Z', value_name = "X", help_heading = "Other", value_parser = positive)]
    z: Option<f64>,
    /// Random number seed (0: one arbitrary seed, results not reproducible)
    #[arg(long, value_name = "N", default_value_t = 42, help_heading = "Other")]
    seed: u32,
    /// Checked (0 to 1) as nhmmscan checks it; changes nothing (the window length is MAXL)
    #[arg(long = "w_beta", value_name = "X", help_heading = "Other")]
    w_beta: Option<f64>,
    /// Checked (>= 4) as nhmmscan checks it; changes nothing (the window length is MAXL)
    #[arg(long = "w_length", value_name = "N", help_heading = "Other")]
    w_length: Option<i64>,
    /// Query format: only fasta is read
    #[arg(long, value_name = "S", help_heading = "Other")]
    qformat: Option<String>,
    /// Parse the database's text even if its cache (from mmhm hmmpress) is fresh
    #[arg(long = "no-cache", help_heading = "Other")]
    no_cache: bool,
    /// Worker threads; 0 runs on one [default: $LSB_DJOB_NUMPROC, else min(8, cores)].
    /// Domain definition's matrices are held to max(2, N/4) full-length hits of the longest
    /// model at once (MMHM_MATRIX_SETS=K for K: lower takes less memory and more time)
    #[arg(long, value_name = "N", help_heading = "Other")]
    cpu: Option<usize>,
}

impl NhmmscanArgs {
    fn options(&self) -> Result<LongOptions, String> {
        let pick = |e: Option<f64>, t: Option<f64>, d: f64| match (e, t) {
            (_, Some(t)) => Thresh::T(t),
            (Some(e), None) => Thresh::E(e),
            (None, None) => Thresh::E(d),
        };
        // nhmmscan checks these, then never uses them
        if let Some(b) = self.w_beta
            && !(0.0..=1.0).contains(&b)
        {
            return Err("Invalid window-length beta value".into());
        }
        if let Some(w) = self.w_length
            && w < 4
        {
            return Err("Invalid window length value".into());
        }
        Ok(LongOptions {
            rep: pick(self.e, self.t, 10.0),
            inc: pick(self.inc_e, self.inc_t, 0.01),
            cutoff: if self.cut_ga {
                Some(Cutoff::Ga)
            } else if self.cut_nc {
                Some(Cutoff::Nc)
            } else if self.cut_tc {
                Some(Cutoff::Tc)
            } else {
                None
            },
            z: None,
            max: self.max,
            f1: self.f1,
            f2: self.f2,
            f3: self.f3,
            nobias: self.nobias,
            nonull2: self.nonull2,
            seed: self.seed,
            w_length: None,
            w_beta: None,
            strands: if self.watson {
                Strands::Top
            } else if self.crick {
                Strands::Bottom
            } else {
                Strands::Both
            },
            block_length: BLOCK_LENGTH,
            b1: self.b1,
            b2: self.b2,
            b3: self.b3,
        })
    }
}

/// Query sequences read a batch at a time: whole records, until a batch holds this many
/// residues or records (at least one record).
const SCAN_BATCH_RESIDUES: usize = 8 << 20;
const SCAN_BATCH_SEQS: usize = 4096;

/// The next batch of whole query sequences (empty at the end of the file).
fn read_query_batch(
    stream: &mut mmhm::seqfile::FastaStream,
) -> Result<Vec<mmhm::seqfile::Seq>, String> {
    use mmhm::seqfile::{Event, Seq};
    let mut batch: Vec<Seq> = Vec::new();
    let mut nres = 0;
    let mut cur: Option<Seq> = None;
    loop {
        let mut buf = Vec::new();
        let dsq = match cur.as_mut() {
            Some(s) => &mut s.dsq,
            None => &mut buf,
        };
        match stream.next(dsq, 1 << 22).map_err(|e| e.to_string())? {
            Event::Seq { name, desc } => {
                cur = Some(Seq {
                    name,
                    desc,
                    dsq: Vec::new(),
                });
            }
            Event::Residues { last } => {
                if last && let Some(s) = cur.take() {
                    nres += s.dsq.len();
                    batch.push(s);
                    if nres >= SCAN_BATCH_RESIDUES || batch.len() >= SCAN_BATCH_SEQS {
                        return Ok(batch);
                    }
                }
            }
            Event::Eof => return Ok(batch),
        }
    }
}

fn nhmmscan(a: &NhmmscanArgs) -> Result<(), String> {
    if a.ali.is_some() || a.dfamtblout.is_some() || a.aliscoresout.is_some() {
        return Err("-A, --dfamtblout and --aliscoresout are not supported".into());
    }
    if a.bgfile.is_some() {
        return Err("--bgfile is not supported".into());
    }
    if let Some(f) = &a.qformat
        && !f.eq_ignore_ascii_case("fasta")
    {
        return Err(format!("--qformat {f}: only fasta queries are read"));
    }
    if a.hmmdb == "-" {
        return Err("nhmmscan cannot read <hmm database> from stdin stream".into());
    }
    let opts = a.options()?;
    let nt = threads(a.cpu);
    rayon::ThreadPoolBuilder::new()
        .num_threads(nt)
        .build_global()
        .map_err(|e| e.to_string())?;

    let prov = provenance(a.no_provenance, a.provenance_full, &[&a.hmmdb, &a.seqfile]);
    // from the database's cache (mmhm hmmpress) if that is fresh, else from the text
    step!("loading the models in {}", a.hmmdb);
    let (hmms, from) = press::load_models(&a.hmmdb, !a.no_cache).map_err(|e| e.to_string())?;
    if from == LoadedFrom::StaleCache {
        warn!("{}", press::stale_warning(&a.hmmdb));
    }
    detail!(
        "loaded {} from {}",
        plural(hmms.len(), "model"),
        loaded_from(from, &a.hmmdb)
    );
    let Some(first) = hmms.first() else {
        return Err(format!("no models in {}", a.hmmdb));
    };
    let abc = first.alphabet;
    if !abc.is_nucleic() {
        return Err(
            "Invalid alphabet type in the profile database for nhmmscan. Expect DNA or RNA.".into(),
        );
    }
    let db = LongScanDb::new(&hmms, &opts).map_err(|e| e.to_string())?;
    if let Ok(k) = std::env::var("MMHM_MATRIX_SETS").or_else(|_| std::env::var("MMHM_SCAN_SETS")) {
        detail!("domain definition's matrices held to {k} full-length hits of the longest model");
    }
    let mut stream = open_stream(&a.seqfile, abc, nt)?;
    let mut scanning = Through::new("scanning", &a.seqfile);
    step!(
        "scanning the sequences in {} against {}",
        a.seqfile,
        plural(hmms.len(), "model")
    );
    let mut nhits = 0;

    let out_path = a.output.as_deref().unwrap_or("-");
    let mut out = create(out_path, "output file")?;
    write_provenance(&prov, out_path, &mut out)?;
    let mut tbl = a
        .tblout
        .as_deref()
        .map(|p| create(p, "tabular per-seq output file"))
        .transpose()?;
    if let (Some(t), Some(p)) = (&mut tbl, a.tblout.as_deref()) {
        write_provenance(&prov, p, t)?;
    }
    let io_err = |e: io::Error| format!("write failed: {e}");

    let mut nquery = 0;
    loop {
        let batch = read_query_batch(&mut stream)?;
        if batch.is_empty() {
            break;
        }
        let results = db.search(&batch);
        scanning.to(stream.text_read());
        for (sq, res) in batch.iter().zip(results) {
            let res = match res {
                Ok(r) => r,
                Err(e) => {
                    // as nhmmscan: the queries before this one are written, then it stops
                    if let Some(t) = tbl.as_mut() {
                        t.flush().map_err(io_err)?;
                    }
                    out.flush().map_err(io_err)?;
                    return Err(e.to_string());
                }
            };
            nquery += 1;
            nhits += res.nreported;
            let q = Query {
                name: &sq.name,
                acc: None,
            };
            if let Some(t) = &mut tbl {
                tblout::targets_scan(t, &q, &res, nquery == 1).map_err(io_err)?;
            }
            let c = &res.counts;
            writeln!(
                out,
                "{}\tL={}\tmodels={}\tresidues={}\tpast_ssv={}\tpast_bias={}\tpast_vit={}\tpast_fwd={}\thits={}\treported={}\tincluded={}",
                sq.name,
                sq.dsq.len(),
                c.nmodels,
                c.nres,
                c.past_msv,
                c.past_bias,
                c.past_vit,
                c.past_fwd,
                c.n_hits,
                res.nreported,
                res.nincluded
            )
            .map_err(io_err)?;
        }
    }
    scanning.finish();
    step!(
        "scanned {}: {} reported",
        plural(nquery, "sequence"),
        plural(nhits, "hit")
    );

    let cmdline = std::env::args().collect::<Vec<_>>().join(" ") + " ";
    let cwd = std::env::current_dir().map_or("[unknown]".into(), |p| p.display().to_string());
    if let Some(w) = tbl.as_mut() {
        tblout::tail_scan(
            w,
            "nhmmscan",
            &a.seqfile,
            &a.hmmdb,
            &cmdline,
            &cwd,
            &ctime_utc(),
        )
        .map_err(io_err)?;
        w.flush().map_err(io_err)?;
    }
    out.flush().map_err(io_err)?;
    Ok(())
}

/// The subcommand mmhm was run as: the name it was run under (the file name of argv[0], e.g. a
/// link named `cmsearch` to the binary), when that is one of its subcommands' names.
fn run_as() -> Option<String> {
    let argv0 = std::env::args_os().next()?;
    let name = std::path::Path::new(&argv0).file_name()?.to_str()?;
    Cli::command()
        .get_subcommands()
        .any(|s| s.get_name() == name)
        .then(|| name.to_owned())
}

/// The command line as `mmhm SUBCOMMAND ARGS` would give it. Run under the name of one of its
/// subcommands ([`run_as`]), mmhm is that program: `cmsearch ARGS` runs as `mmhm cmsearch ARGS`,
/// so a tool that runs Infernal's or HMMER's programs from a directory it is given
/// (tRNAscan-SE's `infernal_dir`) can run them on mmhm. Help and errors then name `mmhm
/// cmsearch`; the tables' trailer names the program as it was run, as Infernal's does. Under
/// any other name the command line is left as it is.
fn command_line() -> Vec<std::ffi::OsString> {
    let mut args: Vec<std::ffi::OsString> = std::env::args_os().collect();
    if let Some(name) = run_as() {
        args[0] = "mmhm".into();
        args.insert(1, name.into());
    }
    args
}

/// The level for stderr: from `-q`/`-v`, else `MM_LOG`, else normal. Run as one of Infernal's or
/// HMMER's programs ([`run_as`]), only warnings and errors unless `-v` or `MM_LOG` asks for
/// more: those programs write nothing to stderr when all goes well, and the tools that run them
/// pass it on (tRNAscan-SE to the terminal, once per call).
fn log_level(log: &mmio::log::LogArgs) -> mmio::log::Level {
    let asked = log.verbose > 0 || std::env::var_os(mmio::log::ENV_LEVEL).is_some();
    if run_as().is_some() && !asked {
        mmio::log::Level::Quiet
    } else {
        log.level()
    }
}

fn main() -> ExitCode {
    let cli = Cli::parse_from(command_line());
    let info = cli.cmd.run_info();
    let level = log_level(&cli.log);
    // quiet with no run log file: a failure is the error line alone ([`quiet_fail`])
    let error_alone = level == mmio::log::Level::Quiet && cli.log.file().is_none();
    // the start line now; the summary when `run` is dropped, or from run.fail / run.exit
    let run = match mmio::log::init(
        mmio::log::config!()
            .command(info.command)
            .level(level)
            .log_file(cli.log.file())
            .threads(threads(info.cpu))
            .data_to_stdout(info.to_stdout)
            .no_provenance(info.no_provenance)
            .inputs(info.inputs.iter()),
    ) {
        Ok(run) => run,
        Err(e) => {
            eprintln!("mmhm: error: {e}");
            return ExitCode::FAILURE;
        }
    };
    let r = match &cli.cmd {
        Cmd::Hmmsearch(a) => hmmsearch(a),
        Cmd::Nhmmer(a) => nhmmer(a),
        Cmd::Hmmscan(a) => hmmscan(a),
        Cmd::Hmmpress(a) => hmmpress(a),
        Cmd::Nhmmscan(a) => nhmmscan(a),
        Cmd::Cmsearch(a) => cmsearch_cmd::cmsearch(a),
        Cmd::Cmscan(a) => cmscan_cmd::cmscan(a),
        Cmd::Hmmalign(a) => hmmalign_cmd::hmmalign(a),
        Cmd::Hmmbuild(a) => hmmbuild_cmd::hmmbuild(a),
        Cmd::Hmmfetch(a) => hmmfetch_cmd::hmmfetch(a),
    };
    match r {
        Ok(()) => {
            drop(run);
            ExitCode::SUCCESS
        }
        // the reader of stdout went away (`| head`): status 0, as every mm* tool
        Err(e) if e.contains("Broken pipe") => run.exit(0),
        Err(e) if error_alone => quiet_fail(run, e),
        Err(e) => run.fail(e),
    }
}

/// A failed run at the quiet level (`-q`, `MM_LOG=quiet`, or run through a link) with no run
/// log file: `mmhm: error: ...` alone, without mm-io's `mmhm failed after ...` summary, as
/// Infernal's and HMMER's programs print the error alone and the tools that run them pass their
/// stderr on. The line is mm-io's error line (`error:` in bold red on a terminal, unless
/// `NO_COLOR` is set), and the status 1. With `--log FILE` the run ends through `Run::fail`, so
/// the file keeps the failure's summary.
fn quiet_fail(run: mmio::log::Run, err: impl std::fmt::Display) -> ExitCode {
    use std::io::{IsTerminal, Write};
    // dropping the guard would end the run log as done (quiet: nothing on stderr); nothing is
    // left to flush, as a quiet run with no log file shows no progress
    std::mem::forget(run);
    let color = std::io::stderr().is_terminal()
        && !cfg!(windows)
        && std::env::var_os("NO_COLOR").is_none_or(|v| v.is_empty());
    let label = if color {
        "\x1b[1;31merror:\x1b[0m"
    } else {
        "error:"
    };
    let msg = format!("{err:#}");
    let mut s = String::new();
    // each line of the message is an error line, as mm-io writes them; an empty message is one
    for line in msg.lines().chain(msg.is_empty().then_some("")) {
        s.push_str(&format!("mmhm: {label} {line}\n"));
    }
    let _ = std::io::stderr().write_all(s.as_bytes());
    ExitCode::FAILURE
}
