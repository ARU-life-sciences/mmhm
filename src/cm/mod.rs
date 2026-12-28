//! Covariance models: Infernal 1.1's `cmsearch`, ported to Rust.
//!
//! The reader ([`file`]) and the score configuration ([`config`]) follow Infernal 1.1.5
//! (`cm_file.c`, `cm.c`, `cm_modelconfig.c`) step by step, including its mix of float and
//! double arithmetic, so that every score is bit-identical to the one `cmsearch` uses.
//! `dev/ref/cmref.c` dumps Infernal's values for comparison.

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
/// Integer scores are bits times `INTSCALE`.
pub const INTSCALE: f32 = 1000.0;

/// `NOT_IMPOSSIBLE(x)`: a float score above `-9.999e35`.
#[inline]
pub fn not_impossible(x: f32) -> bool {
    (x as f64) > -9.999e35
}

/// State types (`sttype`), with Infernal's codes.
pub mod st {
    pub const D: u8 = 0;
    pub const MP: u8 = 1;
    pub const ML: u8 = 2;
    pub const MR: u8 = 3;
    pub const IL: u8 = 4;
    pub const IR: u8 = 5;
    pub const S: u8 = 6;
    pub const E: u8 = 7;
    pub const B: u8 = 8;
    pub const EL: u8 = 9;
}

/// Node types (`ndtype`).
pub mod nd {
    pub const BIF: u8 = 0;
    pub const MATP: u8 = 1;
    pub const MATL: u8 = 2;
    pub const MATR: u8 = 3;
    pub const BEGL: u8 = 4;
    pub const BEGR: u8 = 5;
    pub const ROOT: u8 = 6;
    pub const END: u8 = 7;
}

/// Unique state identifiers (`stid`): node type and state type together.
pub mod sid {
    pub const ROOT_S: u8 = 0;
    pub const ROOT_IL: u8 = 1;
    pub const ROOT_IR: u8 = 2;
    pub const BEGL_S: u8 = 3;
    pub const BEGR_S: u8 = 4;
    pub const BEGR_IL: u8 = 5;
    pub const MATP_MP: u8 = 6;
    pub const MATP_ML: u8 = 7;
    pub const MATP_MR: u8 = 8;
    pub const MATP_D: u8 = 9;
    pub const MATP_IL: u8 = 10;
    pub const MATP_IR: u8 = 11;
    pub const MATL_ML: u8 = 12;
    pub const MATL_D: u8 = 13;
    pub const MATL_IL: u8 = 14;
    pub const MATR_MR: u8 = 15;
    pub const MATR_D: u8 = 16;
    pub const MATR_IR: u8 = 17;
    pub const END_E: u8 = 18;
    pub const BIF_B: u8 = 19;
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

/// E-value parameters for one search mode (an `ECM..` line, `ExpInfo_t`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ExpInfo {
    pub lambda: f64,
    pub mu_extrap: f64,
    pub mu_orig: f64,
    pub dbsize: f64,
    pub nrandhits: i32,
    pub tailp: f64,
}

impl ExpInfo {
    /// The effective database size for `z` residues (`UpdateExpsForDBSize`).
    pub fn eff_dbsize(&self, z: f64) -> f64 {
        (z / self.dbsize) * (self.nrandhits as f64)
    }
}

/// Indexes into [`Cm::exp`]: glocal or local, CYK or Inside (`EXP_CM_GC` ...).
pub mod exp_mode {
    pub const GC: usize = 0;
    pub const GI: usize = 1;
    pub const LC: usize = 2;
    pub const LI: usize = 3;
}

/// A covariance model as read from a file, before configuration: probabilities, structure
/// and the query-dependent bands stored with it.
#[derive(Clone, Debug)]
pub struct Cm {
    pub name: String,
    pub acc: Option<String>,
    pub desc: Option<String>,
    /// Number of states.
    pub m: usize,
    pub nodes: usize,
    /// Consensus length.
    pub clen: usize,
    /// Maximum hit length.
    pub w: usize,
    pub sttype: Vec<u8>,
    pub stid: Vec<u8>,
    pub ndidx: Vec<usize>,
    /// First child; for a B state, the BEGL_S child.
    pub cfirst: Vec<i32>,
    /// Number of children; for a B state, the BEGR_S child.
    pub cnum: Vec<i32>,
    pub plast: Vec<i32>,
    pub pnum: Vec<i32>,
    pub ndtype: Vec<u8>,
    /// First state of each node.
    pub nodemap: Vec<usize>,
    /// Consensus residues on each node line (left, right; `-` where none), used when
    /// `has_cons` (`CONS yes`).
    pub node_cons: Vec<(u8, u8)>,
    /// Reference annotation on each node line, used when `has_rf` (`RF yes`).
    pub node_rf: Vec<(u8, u8)>,
    pub has_cons: bool,
    pub has_rf: bool,
    /// Transition probabilities, `cnum` of them per state.
    pub t: Vec<[f32; MAXCONNECT]>,
    /// Emission probabilities: 4 for singlets, 16 (left*4+right) for pairs.
    pub e: Vec<[f32; 16]>,
    /// Background residue probabilities.
    pub null: [f32; 4],
    pub pbegin: f32,
    pub pend: f32,
    pub beta_w: f64,
    pub null2_omega: f32,
    pub null3_omega: f32,
    /// Score of the local-end state's self transition, as read.
    pub el_selfsc: f32,
    pub ga: Option<f32>,
    pub tc: Option<f32>,
    pub nc: Option<f32>,
    /// Query-dependent bands: `beta1` for the CYK filter, `beta2` for the final stage.
    pub beta1: f64,
    pub beta2: f64,
    pub dmin1: Vec<i32>,
    pub dmax1: Vec<i32>,
    pub dmin2: Vec<i32>,
    pub dmax2: Vec<i32>,
    /// E-value parameters by [`exp_mode`], if the model is calibrated.
    pub exp: Option<[ExpInfo; 4]>,
    /// Filter HMM's glocal Forward mu and lambda (`EFP7GF`).
    pub fp7_gfmu: f32,
    pub fp7_gflambda: f32,
    /// The filter HMM's text (`HMMER3/f` ... `//`), kept for the HMM filter stages.
    pub fp7_text: String,
}

impl Cm {
    /// Number of MATP nodes (base pairs).
    pub fn nbp(&self) -> usize {
        self.ndtype.iter().filter(|&&t| t == nd::MATP).count()
    }
}
