//! HMMER 3.4's `hmmalign`: sequences aligned to one profile HMM by their optimal accuracy
//! traces, written as a multiple alignment.
//!
//! For each sequence (`p7_tracealign_computeTraces`): the unilocal profile set for its length,
//! Forward, Backward, posterior decoding and the optimal accuracy fill ([`ieee`]; the last two
//! in one pass over the rows), then the traceback ([`crate::dp::optacc`]). Where decoding
//! overflows (unihit mode and a target with strong copies of the model) HMMER redoes the
//! sequence with its generic routines, and so does [`generic`]. The traces become a text
//! alignment ([`msa`]), written in one of Easel's formats ([`write`]).
//!
//! `hmmalign` runs with the processor's default floating-point mode, not the flush-to-zero
//! mode of the search programs, so these kernels keep subnormal values where the search
//! kernels flush them. Profile configuration is shared with the searches: it gives the same
//! values in both modes unless the model holds a probability below `FLT_MIN`-ish (a field
//! above 87 in the `.hmm` file), which [`check_model_text`] looks for.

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
pub struct AlignError(pub String);

/// Per-thread work space.
#[derive(Default)]
pub struct Work {
    fwd: FMatrix,
    bck: FMatrix,
}

impl Work {
    pub fn new() -> Work {
        Work::default()
    }
}

/// The optimal accuracy trace of `dsq` (digital residues, unpadded) for the unilocal profile
/// `gm` and its striped form `om` (whose length model is set here), and whether it took the
/// generic route. An empty sequence gets an empty trace, as in HMMER.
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
