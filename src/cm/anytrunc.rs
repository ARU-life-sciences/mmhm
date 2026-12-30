//! The pass that allows truncated hits anywhere in the target (`--anytrunc`,
//! `PLI_PASS_5P_AND_3P_ANY`). It searches every window again, whole, after the standard pass
//! and the passes at the target's ends. Its local stages are the standard pass's; its
//! envelopes are defined in local mode with HMMER's domain definition (`pli_p7_env_def()` with
//! `do_local_envdef`: the parsers of the optimised local profile, then
//! `p7_domaindef_ByPosteriorHeuristics()`) and scored with the local Forward statistics. Its
//! CM stages are those of hits truncated at both ends ([`super::trunc`]: `Tcp9` for bands,
//! the penalties of 5' and 3' truncation, the truncated scanners), with no residue forced
//! into its hits.
//!
//! `define_domains` is shared with the HMM-only pass ([`super::hmmonly`]).

// an engine module of cm::search, public but not API
#![doc(hidden)]

use super::p7filter::{Counts, Envelope, FilterWork, LocalDef, P7Filter};
use crate::domaindef::DomainDef;
use crate::dp::fwdback::{FMatrix, backward, forward};
use crate::error::{Error, Result};
use crate::evd::exp_surv;
use crate::float::{ftz, log, to_f32};
use crate::oprofile::OProfile;

const LOG2: f64 = std::f64::consts::LN_2;

impl LocalDef {
    /// Work space with the pipeline's seed for the domain definition's sampling (`--seed`).
    pub(super) fn new(seed: u32) -> LocalDef {
        LocalDef {
            ddef: DomainDef::new(seed),
            fwd: FMatrix::new(),
            bck: FMatrix::new(),
        }
    }
}

/// HMMER's local domain definition on one window `sub` (`p7_oprofile_ReconfigLength()`,
/// `p7_ForwardParser()`, `p7_BackwardParser()`, `p7_domaindef_ByPosteriorHeuristics()`):
/// the window's domains are left in `ld.ddef.dcl`, in window coordinates.
pub(super) fn define_domains(om: &mut OProfile, ld: &mut LocalDef, sub: &[u8]) -> Result<()> {
    let wlen = sub.len();
    om.reconfig_length(wlen);
    // (Infernal goes on whatever the parsers return; they overflow only on scores far beyond
    // any window's)
    let err = |what: &str| Error::Input(format!("{what} of a {wlen}-residue window overflowed"));
    forward(om, sub, &mut ld.fwd, false).map_err(|_| err("the local Forward parser"))?;
    backward(om, sub, &ld.fwd, &mut ld.bck, false).map_err(|_| err("the local Backward parser"))?;
    // the domains of this window alone: Infernal sets `ndom` back to 0 after each window, and
    // its region counters only ever tell it that some window had none
    ld.ddef.reuse();
    ld.ddef
        .by_posterior_heuristics(sub, om, &ld.fwd, &ld.bck)
        .map_err(|_| Error::Input("envelope definition workflow failure".into()))
}

/// Envelope definition in pass 5 for one merged window `sub` that starts at residue `s` of
/// the sequence searched: each domain scored as `pli_p7_env_def()` scores envelopes of local
/// definition (its envelope score, the residues outside it at the window's length, the
/// window's null score; P-value from the local Forward statistics) and kept if it passes F5
/// (and F5b, off by default). Kept envelopes are appended to `envs` in the sequence's
/// coordinates; `counts` get the envelope definition's tallies.
pub(super) fn local_envelopes(
    f: &P7Filter,
    ws: &mut FilterWork,
    sub: &[u8],
    s: i64,
    counts: &mut Counts,
    envs: &mut Vec<Envelope>,
) -> Result<()> {
    let (th, ev) = (&f.th, &f.ev);
    let wlen = sub.len();
    let FilterWork { om, bg, local, .. } = ws;
    let ld = local.get_or_insert_with(|| Box::new(LocalDef::new(f.seed)));
    bg.set_length(wlen);
    let nullsc = bg.null_one(wlen);
    define_domains(om, ld, sub)?;
    let bits = |sc: f32, null: f32| to_f32(ftz(sc - null) as f64 / LOG2);
    let surv = |x: f32| exp_surv(x as f64, ev.lftau as f64, ev.lflambda as f64);
    // log((float) wlen / (float) (wlen+3)), the length penalty for residues outside
    let lpen = log((wlen as i32 as f32 / (wlen as i32 + 3) as f32) as f64);
    for dom in &ld.ddef.dcl {
        let env_len = dom.jenv - dom.ienv + 1;
        let env_sc = to_f32(dom.envsc as f64 + (wlen - env_len) as f64 * lpen);
        // (the null2 correction is cmsearch's --null2, off)
        let mut sc = bits(env_sc, nullsc);
        if surv(sc) > th.f5 {
            continue;
        }
        counts.n_past_edef += 1;
        counts.pos_past_edef += env_len as i64;
        if th.do_edefbias {
            // the bias filter's score of the whole window
            let fs = bg.filter_score(sub);
            sc = bits(env_sc, fs);
            if surv(sc) > th.f5b {
                continue;
            }
        }
        counts.n_past_edefbias += 1;
        counts.pos_past_edefbias += env_len as i64;
        envs.push(Envelope {
            start: dom.ienv as i64 + s - 1,
            end: dom.jenv as i64 + s - 1,
            score: sc,
        });
    }
    Ok(())
}
