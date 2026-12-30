//! Covariance models: Infernal 1.1.5's `cmsearch` and `cmscan`, ported to Rust.
//!
//! A covariance model (CM) describes an RNA family by its consensus sequence and secondary
//! structure. This module reads Infernal 1.1 `.cm` files, configures the models and searches
//! RNA or DNA sequences with them, with the same hits, scores and E-values as Infernal 1.1.5,
//! and writes the same text report and `--tblout` tables.
//!
//! A search takes these steps:
//!
//! 1. [`CmReader`] or [`read_cms`] reads models ([`Cm`]) from a `.cm` file.
//! 2. [`config::configure`] makes a model's score tables for a local or glocal search
//!    ([`Configured`], [`Mode`]).
//! 3. [`search::cmsearch`] searches digital sequences ([`crate::seqfile::Seq`]) with one
//!    model, as cmsearch does, and returns the hits ([`search::CmResult`], [`search::CmHit`])
//!    with the alignments of the reported ones ([`display::AliDisplay`]).
//!    [`search::cmsearch_stream`] reads a large target file a window at a time instead of
//!    holding it in memory; [`search::cmsearch_cached`] keeps what it sets up for a model
//!    between calls, for a cmscan-like search of many sequences.
//! 4. [`report`] writes cmsearch's text report and [`tblout`] its `--tblout` table;
//!    [`cmscan`] puts one query's results from many models together and writes them as
//!    cmscan does.
//!
//! The reader ([`file`](mod@file)) and the score configuration ([`config`]) follow Infernal
//! 1.1.5 (`cm_file.c`, `cm.c`, `cm_modelconfig.c`) step by step, including its mix of float
//! and double arithmetic, so that every score is bit-identical to the one `cmsearch` uses.
//! `dev/ref/cmref.c` dumps Infernal's values for comparison.
//!
//! Conventions: hit coordinates are 1-based and inclusive in the target sequence, and a hit on
//! the bottom strand has `start > stop`. Scores are in bits; P-values and E-values are plain
//! (not logarithms). Searches run on the current rayon thread pool, and their results do not
//! depend on the number of threads.
//!
//! The other modules here (the HMM filter stages, HMM bands, CM scanners, alignment and the
//! truncated-hit machinery) are public for the tests and the developer tools in `dev/` and
//! `examples/`, and hidden from these docs: they are not part of the API.
//!
//! # Examples
//!
//! Search a few sequences with a tRNA model, with cmsearch's default settings:
//!
//! ```
//! use mmhm::Alphabet;
//! use mmhm::cm::search::{SearchOpts, Strategy, cmsearch};
//! use mmhm::cm::{Mode, config::configure, read_cms};
//! use mmhm::seqfile::read_fasta;
//!
//! # fn main() -> mmhm::Result<()> {
//! # let (cm_path, fa_path) = ("tests/data/cm/tRNA5.c.cm", "tests/data/cm/targets.fa");
//! let cm = read_cms(cm_path)?.remove(0);
//! // cmsearch's defaults: local mode, the HMM filter pipeline, truncated hits at the ends
//! let opts = SearchOpts {
//!     strategy: Strategy::Default,
//!     mode: Mode::Local,
//!     trunc: true,
//!     ..SearchOpts::default()
//! };
//! let c = configure(&cm, opts.mode, None)?;
//! let seqs = read_fasta(fa_path, Alphabet::Rna)?;
//! let res = cmsearch(&cm, &c, &seqs, &opts)?;
//! // the best hit: a tRNA inside random flanks, on the top strand
//! let best = &res.hits[res.order[0]];
//! assert_eq!(seqs[best.seq].name, "trna_flank");
//! assert_eq!((best.start, best.stop), (301, 373));
//! assert!(best.included && best.evalue < 1e-10);
//! # Ok(())
//! # }
//! ```

pub mod align_hb;
pub mod align_trhb;
pub mod anytrunc;
pub mod cmscan;
pub mod config;
pub mod cp9;
pub mod display;
pub mod dpsmall;
pub mod file;
pub mod gdp;
pub mod hmmband;
pub mod hmmonly;
pub mod p7envdef;
pub mod p7filter;
pub mod parsetree;
pub mod report;
pub mod scan;
pub mod scan_hb;
pub mod scan_trhb;
pub mod search;
pub mod tblout;
pub mod trunc;

pub use config::{Configured, Mode};
pub use file::{CmReader, read_cms};

/// Score of an impossible path in float DP (`IMPOSSIBLE`, a double `-1e36` stored as float).
pub const IMPOSSIBLE: f32 = -1e36_f64 as f32;
/// `IMPOSSIBLE` before it is stored as a float, for comparisons Infernal makes in double.
pub const IMPOSSIBLE_D: f64 = -1e36;
/// Score of an impossible path in scaled-integer DP (`-INFTY`).
pub const NEG_INFTY: i32 = -987_654_321;
/// Scale of integer scores: an integer score is bits times `INTSCALE`, rounded (`INTSCALE`).
pub const INTSCALE: f32 = 1000.0;

/// Whether a float score is a possible one (`NOT_IMPOSSIBLE(x)`): above `-9.999e35`.
#[inline]
pub fn not_impossible(x: f32) -> bool {
    (x as f64) > -9.999e35
}

/// State types, the values of [`Cm::sttype`], with Infernal's codes (`D_st` ...).
pub mod st {
    /// Delete state: emits nothing (`D_st`).
    pub const D: u8 = 0;
    /// Match-pair state: emits a base pair, one residue on each side (`MP_st`).
    pub const MP: u8 = 1;
    /// Match-left state: emits one residue on the left (`ML_st`).
    pub const ML: u8 = 2;
    /// Match-right state: emits one residue on the right (`MR_st`).
    pub const MR: u8 = 3;
    /// Insert-left state: inserts residues on the left (`IL_st`).
    pub const IL: u8 = 4;
    /// Insert-right state: inserts residues on the right (`IR_st`).
    pub const IR: u8 = 5;
    /// Start state of a ROOT, BEGL or BEGR node (`S_st`).
    pub const S: u8 = 6;
    /// End state of an END node (`E_st`).
    pub const E: u8 = 7;
    /// Bifurcation state: splits into two subtrees (`B_st`).
    pub const B: u8 = 8;
    /// Local end state, used in local mode (`EL_st`).
    pub const EL: u8 = 9;
}

/// Node types, the values of [`Cm::ndtype`], with Infernal's codes (`BIF_nd` ...).
pub mod nd {
    /// Bifurcation node (`BIF_nd`).
    pub const BIF: u8 = 0;
    /// Base-pair node: a consensus base pair (`MATP_nd`).
    pub const MATP: u8 = 1;
    /// Left singlet node: a consensus residue on the left (`MATL_nd`).
    pub const MATL: u8 = 2;
    /// Right singlet node: a consensus residue on the right (`MATR_nd`).
    pub const MATR: u8 = 3;
    /// Start of a bifurcation's left subtree (`BEGL_nd`).
    pub const BEGL: u8 = 4;
    /// Start of a bifurcation's right subtree (`BEGR_nd`).
    pub const BEGR: u8 = 5;
    /// Root node, node 0 (`ROOT_nd`).
    pub const ROOT: u8 = 6;
    /// End node of a subtree (`END_nd`).
    pub const END: u8 = 7;
}

/// Unique state identifiers, the values of [`Cm::stid`]: node type and state type together,
/// with Infernal's codes (`ROOT_S` ...).
pub mod sid {
    /// Start state of the ROOT node.
    pub const ROOT_S: u8 = 0;
    /// Insert-left state of the ROOT node.
    pub const ROOT_IL: u8 = 1;
    /// Insert-right state of the ROOT node.
    pub const ROOT_IR: u8 = 2;
    /// Start state of a BEGL node.
    pub const BEGL_S: u8 = 3;
    /// Start state of a BEGR node.
    pub const BEGR_S: u8 = 4;
    /// Insert-left state of a BEGR node.
    pub const BEGR_IL: u8 = 5;
    /// Match-pair state of a MATP node.
    pub const MATP_MP: u8 = 6;
    /// Match-left state of a MATP node (right residue deleted).
    pub const MATP_ML: u8 = 7;
    /// Match-right state of a MATP node (left residue deleted).
    pub const MATP_MR: u8 = 8;
    /// Delete state of a MATP node.
    pub const MATP_D: u8 = 9;
    /// Insert-left state of a MATP node.
    pub const MATP_IL: u8 = 10;
    /// Insert-right state of a MATP node.
    pub const MATP_IR: u8 = 11;
    /// Match-left state of a MATL node.
    pub const MATL_ML: u8 = 12;
    /// Delete state of a MATL node.
    pub const MATL_D: u8 = 13;
    /// Insert-left state of a MATL node.
    pub const MATL_IL: u8 = 14;
    /// Match-right state of a MATR node.
    pub const MATR_MR: u8 = 15;
    /// Delete state of a MATR node.
    pub const MATR_D: u8 = 16;
    /// Insert-right state of a MATR node.
    pub const MATR_IR: u8 = 17;
    /// End state of an END node.
    pub const END_E: u8 = 18;
    /// Bifurcation state of a BIF node.
    pub const BIF_B: u8 = 19;
    /// Local end state.
    pub const END_EL: u8 = 20;
}

/// Maximum number of children of a state (`MAXCONNECT`).
pub const MAXCONNECT: usize = 6;

/// Residues emitted by a state of type `t`: 2 for pairs, 1 for singlets (`StateDelta`).
#[inline]
pub fn state_delta(t: u8) -> usize {
    match t {
        st::MP => 2,
        st::ML | st::MR | st::IL | st::IR => 1,
        _ => 0,
    }
}

/// Residues emitted on the left (`StateLeftDelta`).
#[inline]
pub fn state_left_delta(t: u8) -> usize {
    usize::from(matches!(t, st::MP | st::ML | st::IL))
}

/// Residues emitted on the right (`StateRightDelta`).
#[inline]
pub fn state_right_delta(t: u8) -> usize {
    usize::from(matches!(t, st::MP | st::MR | st::IR))
}

/// E-value parameters of one search mode, from an `ECM..` line written by cmcalibrate
/// (Infernal's `ExpInfo_t`).
///
/// Hit scores in that mode have an exponential tail: the P-value of a score `s` of at least
/// `mu_extrap` is `exp(-lambda * (s - mu_extrap))` (1 below it), and its E-value the P-value
/// times [`ExpInfo::eff_dbsize`].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ExpInfo {
    /// Scale parameter of the exponential tail.
    pub lambda: f64,
    /// Location parameter, extrapolated to cover all `nrandhits` hits of the calibration:
    /// `mu_orig - ln(1 / tailp) / lambda`.
    pub mu_extrap: f64,
    /// Location parameter of the original fit to the tail (`tailp`) of the calibration's
    /// score histogram.
    pub mu_orig: f64,
    /// Size in residues of the random database searched by cmcalibrate.
    pub dbsize: f64,
    /// Number of hits cmcalibrate found in that random database.
    pub nrandhits: i32,
    /// Fraction of the hit histogram (its high-scoring tail) that the exponential was fitted
    /// to.
    pub tailp: f64,
}

impl ExpInfo {
    /// The expected number of hits in a search space of `z` residues, by which a P-value is
    /// multiplied to give the E-value: `z / dbsize * nrandhits` (`cur_eff_dbsize`, as
    /// `UpdateExpsForDBSize()` sets it).
    pub fn eff_dbsize(&self, z: f64) -> f64 {
        (z / self.dbsize) * (self.nrandhits as f64)
    }
}

/// Indexes into [`Cm::exp`]: glocal or local, CYK or Inside (Infernal's `EXP_CM_GC` ...).
///
/// cmsearch's CYK filter uses the CYK parameters of its mode, and the final stage the Inside
/// ones.
pub mod exp_mode {
    /// Glocal CYK (`ECMGC`).
    pub const GC: usize = 0;
    /// Glocal Inside (`ECMGI`).
    pub const GI: usize = 1;
    /// Local CYK (`ECMLC`).
    pub const LC: usize = 2;
    /// Local Inside (`ECMLI`).
    pub const LI: usize = 3;
}

/// A covariance model as read from an Infernal 1.1 `.cm` file, before configuration
/// (Infernal's `CM_t`): its probabilities, its structure as a tree of nodes and states, the
/// query-dependent bands stored with it and its filter HMM.
///
/// States are numbered `0..m` in preorder, nodes `0..nodes`; the per-state vectors have `m`
/// entries and the per-node ones `nodes`. [`crate::cm::config::configure`] turns a `Cm` into
/// the score tables a search uses. Read models with [`CmReader`] or [`read_cms`].
#[derive(Clone, Debug)]
pub struct Cm {
    /// Model name (`NAME` line).
    pub name: String,
    /// Accession (`ACC` line), such as an Rfam accession; `None` if the file has none.
    pub acc: Option<String>,
    /// One-line description (`DESC` line); `None` if the file has none.
    pub desc: Option<String>,
    /// Number of states (`STATES`, Infernal's `M`).
    pub m: usize,
    /// Number of nodes (`NODES`).
    pub nodes: usize,
    /// Consensus length: 2 per MATP node and 1 per MATL or MATR node, as counted from the
    /// node lines.
    pub clen: usize,
    /// Maximum hit length in residues (`W`).
    pub w: usize,
    /// Type of each state, an [`st`] code.
    pub sttype: Vec<u8>,
    /// Unique identifier of each state (node type and state type), an [`sid`] code.
    pub stid: Vec<u8>,
    /// Node of each state.
    pub ndidx: Vec<usize>,
    /// First child of each state; for a B state, the BEGL_S child.
    pub cfirst: Vec<i32>,
    /// Number of children of each state; for a B state, the BEGR_S child.
    pub cnum: Vec<i32>,
    /// Last (highest-numbered) parent of each state: the parents of `v` are `plast[v]`,
    /// `plast[v] - 1`, ..., `pnum[v]` of them.
    pub plast: Vec<i32>,
    /// Number of parents of each state.
    pub pnum: Vec<i32>,
    /// Type of each node, an [`nd`] code.
    pub ndtype: Vec<u8>,
    /// First state of each node.
    pub nodemap: Vec<usize>,
    /// Consensus residues on each node line (left, right; `-` where none), used when
    /// `has_cons` (`CONS yes`).
    pub node_cons: Vec<(u8, u8)>,
    /// Reference annotation on each node line, used when `has_rf` (`RF yes`).
    pub node_rf: Vec<(u8, u8)>,
    /// The node lines carry consensus residues (`CONS yes`).
    pub has_cons: bool,
    /// The node lines carry reference annotation (`RF yes`).
    pub has_rf: bool,
    /// Transition probabilities, `cnum` of them per state.
    pub t: Vec<[f32; MAXCONNECT]>,
    /// Emission probabilities: 4 for singlets, 16 (left*4+right) for pairs.
    pub e: Vec<[f32; 16]>,
    /// Background residue probabilities (A, C, G, U).
    pub null: [f32; 4],
    /// Local begin probability spread over the internal nodes in local mode (`PBEGIN`,
    /// default 0.05).
    pub pbegin: f32,
    /// Local end probability spread over the internal nodes in local mode (`PEND`, default
    /// 0.05).
    pub pend: f32,
    /// Tail loss probability with which `w` was computed (`WBETA`, default 1e-7).
    pub beta_w: f64,
    /// Prior probability of the null2 model (`N2OMEGA`).
    pub null2_omega: f32,
    /// Prior probability of the null3 model (`N3OMEGA`), used by the null3 score correction.
    pub null3_omega: f32,
    /// Score in bits of the local-end state's self transition, as read (`ELSELF`).
    pub el_selfsc: f32,
    /// Gathering threshold in bits (`GA`), if the file has one.
    pub ga: Option<f32>,
    /// Trusted cutoff in bits (`TC`), if the file has one.
    pub tc: Option<f32>,
    /// Noise cutoff in bits (`NC`), if the file has one.
    pub nc: Option<f32>,
    /// Tail loss probability of the first set of query-dependent bands (`QDBBETA1`), which
    /// the CYK filter uses: `dmin1`, `dmax1`.
    pub beta1: f64,
    /// Tail loss probability of the second set of query-dependent bands (`QDBBETA2`), which
    /// the final stage uses: `dmin2`, `dmax2`.
    pub beta2: f64,
    /// Shortest subsequence each state may align to, in the bands of `beta1`.
    pub dmin1: Vec<i32>,
    /// Longest subsequence each state may align to, in the bands of `beta1`.
    pub dmax1: Vec<i32>,
    /// Shortest subsequence each state may align to, in the bands of `beta2`.
    pub dmin2: Vec<i32>,
    /// Longest subsequence each state may align to, in the bands of `beta2`.
    pub dmax2: Vec<i32>,
    /// E-value parameters by [`exp_mode`], if the model is calibrated (all four `ECM..`
    /// lines); `None` if it is not.
    pub exp: Option<[ExpInfo; 4]>,
    /// Location parameter (mu) of the filter HMM's glocal Forward scores (`EFP7GF`).
    pub fp7_gfmu: f32,
    /// Scale parameter (lambda) of the filter HMM's glocal Forward scores (`EFP7GF`).
    pub fp7_gflambda: f32,
    /// The filter HMM's text (`HMMER3/f` ... `//`), kept for the HMM filter stages.
    pub fp7_text: String,
}

impl Cm {
    /// Number of base pairs in the consensus structure: the number of MATP nodes.
    ///
    /// A local search of a model without base pairs uses its filter HMM alone, as
    /// Infernal's does ([`crate::cm::search::SearchOpts::hmmonly_for`]).
    pub fn nbp(&self) -> usize {
        self.ndtype.iter().filter(|&&t| t == nd::MATP).count()
    }
}
