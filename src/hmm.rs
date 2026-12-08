//! The profile HMM as written in a model file (HMMER's `P7_HMM`).

use crate::alphabet::Alphabet;

/// Transition indices within a node, in file order (`p7H_MM` .. `p7H_DD`).
pub mod tr {
    pub const MM: usize = 0;
    pub const MI: usize = 1;
    pub const MD: usize = 2;
    pub const IM: usize = 3;
    pub const II: usize = 4;
    pub const DM: usize = 5;
    pub const DD: usize = 6;
}

/// HMMER3 text format version (`HMMER3/a` .. `HMMER3/f`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Format {
    V3a,
    V3b,
    V3c,
    V3d,
    V3e,
    V3f,
}

impl Format {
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

/// The E-value parameters from the `STATS LOCAL` lines (`hmm->evparam`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EvParams {
    pub msv_mu: f32,
    pub msv_lambda: f32,
    pub vit_mu: f32,
    pub vit_lambda: f32,
    pub fwd_tau: f32,
    pub fwd_lambda: f32,
}

/// Pfam-style bit-score cutoffs: (sequence, domain). DNA models give one value, used for both.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Cutoffs {
    pub ga: Option<(f32, f32)>,
    pub tc: Option<(f32, f32)>,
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
    pub format: Format,
    pub name: String,
    pub acc: Option<String>,
    pub desc: Option<String>,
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
    pub evparams: Option<EvParams>,
    pub cutoffs: Cutoffs,
    /// `MAXL`: the longest expected hit, used by nhmmer for windows (3/c and later).
    pub max_length: Option<usize>,
    pub nseq: Option<u32>,
    pub eff_nseq: Option<f32>,
    pub checksum: Option<u32>,
    pub ctime: Option<String>,
    pub comlog: Option<String>,
    pub rf: Option<Vec<u8>>,
    pub mm: Option<Vec<u8>>,
    pub consensus: Option<Vec<u8>>,
    pub cs: Option<Vec<u8>>,
    pub map: Option<Vec<u32>>,
}

impl Hmm {
    /// Number of canonical residues in the model's alphabet.
    pub fn k(&self) -> usize {
        self.alphabet.k()
    }

    /// Match emission probabilities of node `k` (`hmm->mat[k]`).
    pub fn mat(&self, k: usize) -> &[f32] {
        let kk = self.k();
        &self.mat[k * kk..(k + 1) * kk]
    }

    /// Insert emission probabilities of node `k` (`hmm->ins[k]`).
    pub fn ins(&self, k: usize) -> &[f32] {
        let kk = self.k();
        &self.ins[k * kk..(k + 1) * kk]
    }
}
