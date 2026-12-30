//! HMMER 3.4's `hmmalign`: sequences aligned to one profile HMM by their optimal accuracy
//! traces, written as a multiple alignment.
//!
//! The steps, as `hmmalign` runs them:
//!
//! 1. Configure the model in unihit local mode ([`crate::Profile::config`] with
//!    [`crate::Mode::UniLocal`]) and convert it to its striped form
//!    ([`crate::OProfile::convert`]).
//! 2. [`trace`] each sequence: its optimal accuracy [`Trace`], with posterior probabilities.
//! 3. [`msa::build`] the traces into a text alignment ([`msa::TextMsa`]).
//! 4. [`write::write`](fn@write::write) it in one of Easel's ten alignment formats
//!    ([`write::Format`]).
//!
//! For each sequence (`p7_tracealign_computeTraces`), [`trace`] runs Forward, Backward,
//! posterior decoding and the optimal accuracy fill (the last two in one pass over the rows),
//! then the traceback. Where decoding overflows (unihit mode and a target with strong copies of
//! the model) HMMER redoes the sequence with its generic routines, and so does [`trace`].
//!
//! `hmmalign` runs with the processor's default floating-point mode, not the flush-to-zero
//! mode of the search programs, so these kernels keep subnormal values where the search
//! kernels flush them. Profile configuration is shared with the searches: it gives the same
//! values in both modes unless the model holds a probability below `FLT_MIN`-ish (a field
//! above 87 in the `.hmm` file), which [`check_model_text`] looks for.
//!
//! # Example
//!
//! Three sequences aligned to a model built in memory ([`crate::build`]), written as
//! Stockholm. The rows are those `hmmalign` gives for the same model and sequences.
//!
//! ```
//! use mmhm::align::msa::{self, Row};
//! use mmhm::align::write::{self, Format};
//! use mmhm::align::{self, Work};
//! use mmhm::seqfile::parse_fasta;
//! use mmhm::{Bg, Mode, OProfile, Profile};
//! # use mmhm::Alphabet;
//! # use mmhm::build::{BuildOpts, Builder, msa::MsaFile};
//!
//! # fn main() -> Result<(), String> {
//! # let sto = b"# STOCKHOLM 1.0\n#=GF ID tiny\nseq1 ACGTACGTACGTAC\nseq2 ACGTTCGTACG-AC\n\
//! #     seq3 ACGAACGTAC-TAC\nseq4 ACGTACCTACGTAC\n//\n";
//! # let mut afp = MsaFile::from_bytes(sto.to_vec(), None, None, Some(Alphabet::Dna))
//! #     .map_err(|e| e.to_string())?;
//! # let mut ali = afp.read().map_err(|e| e.to_string())?.unwrap();
//! # let hmm = Builder::new(Alphabet::Dna, &BuildOpts::default())
//! #     .build(&mut ali, "")
//! #     .map_err(|e| e.to_string())?;
//! // `hmm` is an mmhm::Hmm (read with mmhm::HmmReader, or built with mmhm::build)
//! let fasta = b">s1\nACGTACGTACGTAC\n>s2 second sequence\nACGTACTTTGTACGTAC\n>s3\nCGTACGTAC\n";
//! let seqs = parse_fasta(fasta, hmm.alphabet)?;
//!
//! let bg = Bg::new(hmm.alphabet);
//! let gm = Profile::config(&hmm, &bg, seqs[0].dsq.len(), Mode::UniLocal);
//! let mut om = OProfile::convert(&gm);
//! let mut work = Work::new();
//! let mut traces = Vec::new();
//! for s in &seqs {
//!     let (tr, _generic) = align::trace(&gm, &mut om, &s.dsq, &mut work).map_err(|e| e.0)?;
//!     traces.push(tr);
//! }
//!
//! let rows: Vec<Row> = seqs
//!     .iter()
//!     .map(|s| Row { name: &s.name, desc: &s.desc, dsq: &s.dsq })
//!     .collect();
//! let ali = msa::build(&rows, &traces, hmm.m, hmm.alphabet, hmm.mm.as_deref(), false);
//! let mut out: Vec<u8> = Vec::new();
//! write::write(&mut out, &ali, Format::Stockholm, None).map_err(|e| e.to_string())?;
//!
//! let text = String::from_utf8(out).unwrap();
//! assert!(text.starts_with("# STOCKHOLM 1.0\n\n#=GS s2 DE second sequence\n\n"));
//! assert!(text.contains("\ns1           .ACGTAC...GTACGTAC\n#=GR s1 PP   .79****...*****997\n"));
//! assert!(text.contains("\ns2           a-CGTACtttGTACGTAC\n"));
//! assert!(text.ends_with("#=GC RF      .xxxxxx...xxxxxxxx\n//\n"));
//! # Ok(())
//! # }
//! ```

pub mod generic;
pub mod ieee;
pub mod msa;
pub mod write;

use crate::dp::fwdback::FMatrix;
use crate::dp::optacc::oa_trace;
use crate::oprofile::OProfile;
use crate::profile::Profile;
use crate::trace::Trace;

/// The largest `-log(p)` field of a model file whose probability, and everything computed
/// from it, stays a normal float (e^-87 is about 1.6e-38; `FLT_MIN` is e^-87.34).
pub const MAX_NEGLOG: f64 = 87.0;

/// Looks through the text of an HMMER3 model for a probability field above [`MAX_NEGLOG`],
/// and returns the first one found (its line and text). Such a probability is subnormal as a
/// float: `hmmalign` keeps it, while mmhm's profile code (shared with the search programs,
/// which flush them to zero as HMMER's do) would not.
///
/// `text` is the model file's text and `k` the alphabet size ([`crate::Alphabet::k`]: 4 for
/// DNA and RNA, 20 for protein). The line number is 1-based. `mmhm hmmalign` refuses a model
/// for which this returns `Some`, since its alignment could differ from HMMER's.
///
/// # Examples
///
/// ```
/// use mmhm::align::check_model_text;
///
/// # let path = "tests/data/fetch/mixed_abc.hmm";
/// let text = std::fs::read(path).unwrap();
/// assert_eq!(check_model_text(&text, 20), None);
/// ```
pub fn check_model_text(text: &[u8], k: usize) -> Option<(usize, String)> {
    let mut in_body = false;
    let mut skip_next = false;
    for (n, line) in text.split(|&c| c == b'\n').enumerate() {
        let toks: Vec<&[u8]> = line
            .split(|c| c.is_ascii_whitespace())
            .filter(|t| !t.is_empty())
            .collect();
        if toks.is_empty() {
            continue;
        }
        if !in_body {
            if toks[0] == b"HMM" {
                in_body = true;
                skip_next = true; // the transition names line
            }
            continue;
        }
        if skip_next {
            skip_next = false;
            continue;
        }
        if toks[0] == b"//" {
            in_body = false;
            continue;
        }
        // insert-emission (K fields) and transition (7) lines are all probabilities; a match
        // line (node number, K emissions, then annotations) and COMPO have K after a label
        let fields: &[&[u8]] = if toks.len() == k || toks.len() == 7 {
            &toks
        } else {
            &toks[1..toks.len().min(k + 1)]
        };
        for t in fields {
            if let Some(v) = std::str::from_utf8(t)
                .ok()
                .and_then(|s| s.parse::<f64>().ok())
                && v > MAX_NEGLOG
            {
                return Some((n + 1, String::from_utf8_lossy(t).into_owned()));
            }
        }
    }
    None
}

/// Why a sequence could not be aligned: HMMER aborts on these (`fwdback.c` range errors).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AlignError(
    /// HMMER's message, e.g. `forward score overflow (is infinity)`.
    pub String,
);

impl std::fmt::Display for AlignError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for AlignError {}

/// The dynamic programming matrices [`trace`] works in, kept between calls.
///
/// Use one per thread. The matrices grow to the largest sequence and model aligned (Forward
/// and Backward are full matrices: about `12 * L * M` bytes each for a sequence of `L`
/// residues and a model of `M` match states).
#[derive(Default)]
pub struct Work {
    fwd: FMatrix,
    bck: FMatrix,
}

impl Work {
    /// Empty work space; the matrices are allocated by the first [`trace`].
    pub fn new() -> Work {
        Work::default()
    }
}

/// The optimal accuracy trace of `dsq` (digital residues, unpadded) for the unilocal profile
/// `gm` and its striped form `om` (whose length model is set here), and whether it took the
/// generic route. An empty sequence gets an empty trace, as in HMMER.
///
/// This is `p7_tracealign_computeTraces` for one sequence. `gm` must be configured as
/// `hmmalign` configures it ([`Profile::config`] in [`crate::Mode::UniLocal`], for any length)
/// and `om` must be [`OProfile::convert`] of it; `om`'s length model is changed for `dsq`. The
/// trace has posterior probabilities ([`Trace::pp`]); its residue positions (`i`) and node
/// numbers (`k`) are 1-based. The `bool` is `true` when posterior decoding overflowed and the
/// trace came from HMMER's generic (log-space) routines instead, as `hmmalign` does too; the
/// trace is HMMER's either way.
///
/// The work is on the calling thread, in `work`'s matrices; the cost is a few passes over an
/// `L` by `M` matrix.
///
/// # Errors
///
/// An [`AlignError`] with HMMER's message when the Forward or Backward score is NaN,
/// underflows to 0 or overflows to infinity (`hmmalign` aborts on these).
///
/// # Panics
///
/// If `dsq` holds a code outside the model alphabet's digital codes.
///
/// # Examples
///
/// ```
/// use mmhm::align::{self, Work};
/// use mmhm::{Bg, HmmReader, Mode, OProfile, Profile};
///
/// # let path = "tests/data/fetch/mixed_abc.hmm";
/// let text = std::fs::read(path).unwrap();
/// let hmm = HmmReader::new(&text[..]).read().unwrap().unwrap(); // XYPPX, 5 nodes
/// let gm = Profile::config(&hmm, &Bg::new(hmm.alphabet), 100, Mode::UniLocal);
/// let mut om = OProfile::convert(&gm);
///
/// let mut dsq = Vec::new();
/// hmm.alphabet.digitize_fasta(b"MKAGYPPQSG", &mut dsq).unwrap();
/// let (tr, generic) = align::trace(&gm, &mut om, &dsq, &mut Work::new()).unwrap();
/// assert!(!generic);
/// assert_eq!((tr.m, tr.l), (5, 10));
/// ```
pub fn trace(
    gm: &Profile,
    om: &mut OProfile,
    dsq: &[u8],
    work: &mut Work,
) -> Result<(Trace, bool), AlignError> {
    let mut tr = Trace::new(true);
    let n = dsq.len();
    if n == 0 {
        return Ok((tr, false));
    }
    om.reconfig_length(n);
    let Work { fwd, bck } = work;
    ieee::forward(om, dsq, fwd).map_err(|(e, w)| AlignError(ieee::range_message(e, w)))?;
    ieee::backward(om, dsq, fwd, bck).map_err(|(e, w)| AlignError(ieee::range_message(e, w)))?;
    // bck becomes the posteriors and fwd the alignment matrix, as p7_Decoding(om, fwd, bck, bck)
    // then p7_OptimalAccuracy(om, bck, fwd) leave them
    if ieee::decoding_optacc(om, fwd, bck).is_ok() {
        oa_trace(om, bck, fwd, &mut tr);
        Ok((tr, false))
    } else {
        let mut g = gm.clone();
        g.reconfig_length(n);
        generic::trace(&g, dsq, &mut tr);
        Ok((tr, true))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_tiny_probabilities() {
        let ok = b"HMMER3/f\nNAME x\nHMM A C G T\n m->m m->i\n  COMPO 1.0 1.0 1.0 1.0\n   1.0 1.0 1.0 1.0\n   0.1 2.0 3.0 0.5 0.9 0.0 *\n      1 1.0 1.0 1.0 1.0 120 a - - -\n//\n";
        assert_eq!(check_model_text(ok, 4), None);
        let bad = b"HMMER3/f\nHMM A C G T\n m->m\n   1.0 1.0 1.0 1.0\n   0.1 2.0 3.0 0.5 0.9 0.0 87.5\n//\n";
        assert_eq!(check_model_text(bad, 4), Some((5, "87.5".to_string())));
    }
}
