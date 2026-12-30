//! The profile HMM as written in a model file (HMMER's `P7_HMM`).
//!
//! [`Hmm`] holds a model's probabilities and annotation as [`crate::HmmReader`] reads them
//! from a HMMER3 text file (or as `hmmbuild` makes them). To search with it, configure a
//! [`crate::Profile`] from it. [`tr`] names the seven transitions of a node, [`EvParams`] the
//! E-value parameters and [`Cutoffs`] the Pfam-style bit-score thresholds.
//!
//! ```
//! use mmhm::HmmReader;
//! use mmhm::hmm::tr;
//!
//! # let path = "tests/data/models/globins4.hmm";
//! let hmm = HmmReader::open(path)?.read()?.expect("one model");
//! assert_eq!((hmm.name.as_str(), hmm.m), ("globins4", 149));
//! // every node's transitions out of M sum to 1
//! let t = hmm.t[10];
//! assert!((t[tr::MM] + t[tr::MI] + t[tr::MD] - 1.0).abs() < 1e-4);
//! assert_eq!(hmm.mat(1).len(), 20);
//! # Ok::<(), mmhm::Error>(())
//! ```

use crate::alphabet::Alphabet;

/// Transition indices within a node, in file order (`p7H_MM` .. `p7H_DD`): the columns of
/// [`Hmm::t`].
pub mod tr {
    /// M_k to M_k+1 (`p7H_MM`).
    pub const MM: usize = 0;
    /// M_k to I_k (`p7H_MI`).
    pub const MI: usize = 1;
    /// M_k to D_k+1 (`p7H_MD`).
    pub const MD: usize = 2;
    /// I_k to M_k+1 (`p7H_IM`).
    pub const IM: usize = 3;
    /// I_k to I_k (`p7H_II`).
    pub const II: usize = 4;
    /// D_k to M_k+1 (`p7H_DM`).
    pub const DM: usize = 5;
    /// D_k to D_k+1 (`p7H_DD`).
    pub const DD: usize = 6;
}

/// HMMER3 text format version (`HMMER3/a` .. `HMMER3/f`), from a model's first line. Later
/// versions compare greater.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Format {
    /// `HMMER3/a`: the first HMMER3 format, with three single-value `STATS` lines.
    V3a,
    /// `HMMER3/b`: `STATS LOCAL` lines with a location and a scale each.
    V3b,
    /// `HMMER3/c`: adds `MAXL`.
    V3c,
    /// `HMMER3/d`.
    V3d,
    /// `HMMER3/e`: adds the `CONS` line and the consensus column on match lines.
    V3e,
    /// `HMMER3/f`: adds the `MM` line and the model-mask column; the format HMMER 3.4 writes.
    V3f,
}

impl Format {
    /// The format named by a model's first token, such as `HMMER3/f`; `None` for anything else.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::hmm::Format;
    ///
    /// assert_eq!(Format::from_tag("HMMER3/f"), Some(Format::V3f));
    /// assert!(Format::from_tag("HMMER3/e") < Format::from_tag("HMMER3/f"));
    /// assert_eq!(Format::from_tag("HMMER2.0"), None);
    /// ```
    pub fn from_tag(tag: &str) -> Option<Format> {
        Some(match tag {
            "HMMER3/a" => Format::V3a,
            "HMMER3/b" => Format::V3b,
            "HMMER3/c" => Format::V3c,
            "HMMER3/d" => Format::V3d,
            "HMMER3/e" => Format::V3e,
            "HMMER3/f" => Format::V3f,
            _ => return None,
        })
    }
}

/// The E-value parameters from the `STATS LOCAL` lines (`hmm->evparam`): the Gumbel location
/// and scale of MSV and Viterbi scores, and the exponential tail of Forward scores, all for
/// scores in bits (see [`crate::evd`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EvParams {
    /// MSV Gumbel location mu (`p7_MMU`).
    pub msv_mu: f32,
    /// MSV Gumbel scale lambda (`p7_MLAMBDA`).
    pub msv_lambda: f32,
    /// Viterbi Gumbel location mu (`p7_VMU`).
    pub vit_mu: f32,
    /// Viterbi Gumbel scale lambda (`p7_VLAMBDA`).
    pub vit_lambda: f32,
    /// Forward exponential tail location tau (`p7_FTAU`).
    pub fwd_tau: f32,
    /// Forward exponential tail scale lambda (`p7_FLAMBDA`).
    pub fwd_lambda: f32,
}

/// Pfam-style bit-score cutoffs: (sequence, domain). DNA models give one value, used for both.
/// `None` where the model file has no such line; `--cut_ga`, `--cut_tc` and `--cut_nc` need
/// the line.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Cutoffs {
    /// Gathering thresholds, the `GA` line (`p7_GA1`, `p7_GA2`).
    pub ga: Option<(f32, f32)>,
    /// Trusted cutoffs, the `TC` line (`p7_TC1`, `p7_TC2`).
    pub tc: Option<(f32, f32)>,
    /// Noise cutoffs, the `NC` line (`p7_NC1`, `p7_NC2`).
    pub nc: Option<(f32, f32)>,
}

/// A profile HMM with M match states, as read from a HMMER3 file.
///
/// Probabilities are stored as HMMER stores them after reading: `expf(-x)` of the file's
/// negative natural-log values, in single precision. Per-node arrays are indexed by node
/// `0..=M`; node 0 holds the begin transitions and the N/B insert emissions, and node 0's match
/// emissions follow HMMER's convention (`mat[0][0] = 1`, the rest 0). Per-position annotation
/// (`rf`, `mm`, `consensus`, `cs`) has M+1 bytes with a space at index 0, as in HMMER.
#[derive(Clone, Debug, PartialEq)]
pub struct Hmm {
    /// The file format the model was read from.
    pub format: Format,
    /// The model's name, the `NAME` line.
    pub name: String,
    /// Accession, the `ACC` line.
    pub acc: Option<String>,
    /// One-line description, the `DESC` line (trailing whitespace removed, as HMMER does).
    pub desc: Option<String>,
    /// Alphabet, the `ALPH` line.
    pub alphabet: Alphabet,
    /// Number of match states.
    pub m: usize,
    /// Match emissions, `(M+1) * K`, node-major.
    pub mat: Vec<f32>,
    /// Insert emissions, `(M+1) * K`, node-major.
    pub ins: Vec<f32>,
    /// Transitions, one row of 7 per node (see [`tr`]).
    pub t: Vec<[f32; 7]>,
    /// Model composition from the `COMPO` line, used by the bias filter.
    pub compo: Option<Vec<f32>>,
    /// E-value parameters, the `STATS LOCAL` lines; `None` when the file has none (searches
    /// need them).
    pub evparams: Option<EvParams>,
    /// Pfam-style cutoffs, the `GA`, `TC` and `NC` lines.
    pub cutoffs: Cutoffs,
    /// `MAXL`: the longest expected hit, used by nhmmer for windows (3/c and later).
    pub max_length: Option<usize>,
    /// Number of sequences the model was built from, the `NSEQ` line.
    pub nseq: Option<u32>,
    /// Effective number of sequences after weighting, the `EFFN` line.
    pub eff_nseq: Option<f32>,
    /// Checksum of the training alignment, the `CKSUM` line.
    pub checksum: Option<u32>,
    /// Creation date, the `DATE` line's text as written.
    pub ctime: Option<String>,
    /// The command log: each `COM` line's command (without its `[N]`), joined by newlines.
    pub comlog: Option<String>,
    /// Reference annotation per position (`RF yes`), M+1 bytes with a space at index 0.
    pub rf: Option<Vec<u8>>,
    /// Model mask per position (`MM yes`, 3/f), M+1 bytes with a space at index 0.
    pub mm: Option<Vec<u8>>,
    /// Consensus residue per position (`CONS yes`, 3/e and later), M+1 bytes with a space at
    /// index 0. Older formats leave it `None` (HMMER computes one for alignment display).
    pub consensus: Option<Vec<u8>>,
    /// Consensus structure per position (`CS yes`), M+1 bytes with a space at index 0.
    pub cs: Option<Vec<u8>>,
    /// Alignment column of each node in the training alignment (`MAP yes`), M+1 values with 0
    /// at index 0.
    pub map: Option<Vec<u32>>,
}

impl Hmm {
    /// Number of canonical residues in the model's alphabet.
    pub fn k(&self) -> usize {
        self.alphabet.k()
    }

    /// Match emission probabilities of node `k` (`hmm->mat[k]`): K values, in the alphabet's
    /// order.
    ///
    /// # Panics
    ///
    /// If `k > M`.
    pub fn mat(&self, k: usize) -> &[f32] {
        let kk = self.k();
        &self.mat[k * kk..(k + 1) * kk]
    }

    /// Insert emission probabilities of node `k` (`hmm->ins[k]`): K values, in the alphabet's
    /// order.
    ///
    /// # Panics
    ///
    /// If `k > M`.
    pub fn ins(&self, k: usize) -> &[f32] {
        let kk = self.k();
        &self.ins[k * kk..(k + 1) * kk]
    }
}
