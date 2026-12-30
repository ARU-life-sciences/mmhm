//! Models searched with their filter HMM alone (`PLI_PASS_HMM_ONLY_ANY`): Infernal does this
//! for a model without base pairs in a local search, unless `--nohmmonly`, `--max` or `--nohmm`
//! (`cm_pli_NewModel()`), and for every model with cmsearch's `--hmmonly`.
//!
//! Each strand of each window goes through the HMM-only pipeline's local stages
//! ([`P7Filter::hmmonly_windows`]: SSV and the MSV bias filter at `--hmmF1` 0.02, Viterbi at
//! `--hmmF2` 1e-3, Forward at `--hmmF3` 1e-5), and the windows that survive through HMMER's
//! local domain definition (`super::anytrunc::define_domains`). Each domain is scored as
//! nhmmer scores its hits (`pli_final_stage_hmmonly()`: as though it came from a window of the
//! filter HMM's `MAXL` residues, with HMMER's null2 correction) and is a hit if it reaches the
//! threshold; a domain that overlaps the one before it in its window is not, and the residues
//! it adds are searched again as a window of their own once all windows are done. A hit spans
//! its alignment, not its envelope; its P-value comes from the local Forward statistics and
//! its E-value from a search space of Z / `MAXL` hits (`e2score`, `eff_dbsize`).
//!
//! The alignment display is HMMER's (`p7_alidisplay_Create()`) made into Infernal's
//! (`cm_alidisplay_CreateFromP7()`): the filter HMM's consensus, RF and CS lines, no NC line,
//! model coordinates of the HMM's match states.

// an engine module of cm::search, public but not API
#![doc(hidden)]

use super::Cm;
use super::anytrunc::define_domains;
use super::display::AliDisplay;
use super::p7filter::{Counts, FilterWork, LocalDef, P7Filter};
use super::scan::fcount;
use crate::alphabet::Alphabet;
use crate::error::{Error, Result};
use crate::evd::exp_surv;
use crate::float::{ftz, log, to_f32};
use crate::logsum::flogsum;
use crate::oprofile::{OProfile, nqf};
use crate::trace::{St, Trace};

const LOG2: f64 = std::f64::consts::LN_2;

/// A hit of the HMM-only pass, in the coordinates of the sequence searched (one strand of a
/// window), with its alignment.
pub(super) struct HmmHit {
    pub start: i64,
    pub stop: i64,
    pub score: f32,
    /// HMMER's null2 correction of the domain, nats (`hit->bias`).
    pub bias: f32,
    pub pvalue: f64,
    pub ad: AliDisplay,
}

/// The filter HMM's `MAXL` (`om->max_length`), the hit length its E-values assume.
pub(super) fn max_length(f: &P7Filter) -> Result<usize> {
    f.hmm
        .max_length
        .filter(|&l| l > 0)
        .ok_or_else(|| Error::Input(format!("filter HMM {} has no MAXL line", f.hmm.name)))
}

/// `cm_p7_E2Score(E, Z, hitlen, mu, lambda)`: the bit score of E-value `e` in a search space of
/// `z` residues and hits of `hitlen`, from the local Forward statistics; float, as Infernal
/// returns it.
pub(super) fn e2score(e: f64, z: f64, hitlen: usize, mu: f32, lambda: f32) -> f64 {
    // log(E/(Z / (float) hitlen)) / (-1 * lambda), in double
    let x = mu as f64 + log(e / (z / (hitlen as f32) as f64)) / (-lambda) as f64;
    to_f32(x) as f64
}

/// The effective search space of HMM-only hits (`pli->Z / (float) om->max_length`).
pub(super) fn eff_dbsize(z: f64, hitlen: usize) -> f64 {
    z / (hitlen as f32) as f64
}

/// The HMM-only pass on `w`, one strand of a window (`pli_p7_filter()`, then
/// `pli_final_stage_hmmonly()`): the hits that reach `t` bits, in Infernal's order.
pub(super) fn strand(
    f: &P7Filter,
    ws: &mut FilterWork,
    cm: &Cm,
    w: &[u8],
    t: f64,
    counts: &mut Counts,
) -> Result<Vec<HmmHit>> {
    let mut hits = Vec::new();
    let mut wins = f.hmmonly_windows(ws, w, counts)?;
    let maxl = max_length(f)? as i32;
    // nullsc2 = (float)L * log((float)L/(L+1)) + log(1./(L+1)), nhmmer's null score of a
    // window of the hit length
    let lf = maxl as f32;
    let nullsc2 =
        to_f32(lf as f64 * log((lf / (maxl + 1) as f32) as f64) + log(1.0 / (maxl + 1) as f64));
    let do_null2 = f.th.hmmonly.do_null2;
    // the windows, then the stretches of overlapping domains to search again (Infernal's
    // recursive call), until there are none
    while !wins.is_empty() {
        let mut rerun: Vec<(i64, i64)> = Vec::new();
        let mut prv_sqto = 0i64;
        for &(s, e) in &wins {
            let sub = &w[(s - 1) as usize..e as usize];
            let wlen = sub.len() as i32;
            let FilterWork { om, bg, local, .. } = &mut *ws;
            let ld = local.get_or_insert_with(|| Box::new(LocalDef::new(f.seed)));
            bg.set_length(sub.len());
            define_domains(om, ld, sub)?;
            let log_omega = log(bg.omega as f64);
            for (d, dom) in ld.ddef.dcl.iter().enumerate() {
                // the alignment's span (the P7_ALIDISPLAY's sqfrom..sqto), window coordinates
                let (sqfrom, sqto) = (dom.iali as i64, dom.jali as i64);
                if d > 0 && sqfrom <= prv_sqto {
                    let (rs, re) = (prv_sqto + s, sqto + s - 1);
                    if rs <= re {
                        rerun.push((rs, re));
                    }
                    prv_sqto = sqto;
                    continue;
                }
                // nhmmer's score adjustment (postMSV_LongTarget())
                let env_len = (dom.jenv - dom.ienv + 1) as i32;
                let ali_len = (dom.jali - dom.iali + 1) as i32;
                let lw = log((wlen as f32 / (wlen + 2) as f32) as f64);
                let ll = log((lf / (maxl + 2) as f32) as f64);
                let mut bitscore = dom.envsc;
                bitscore = to_f32(
                    bitscore as f64
                        - (2.0 * log(2.0 / (wlen + 2) as f64) + (env_len - ali_len) as f64 * lw),
                );
                bitscore = to_f32(bitscore as f64 + 2.0 * log(2.0 / (maxl + 2) as f64));
                bitscore = to_f32(bitscore as f64 + (maxl.max(env_len) - ali_len) as f64 * ll);
                let dom_bias = if do_null2 {
                    flogsum(0.0, to_f32(log_omega + dom.domcorrection as f64))
                } else {
                    0.0
                };
                let dom_score = to_f32(ftz(bitscore - ftz(nullsc2 + dom_bias)) as f64 / LOG2);
                prv_sqto = sqto;
                if (dom_score as f64) < t {
                    continue;
                }
                let avgpp =
                    to_f32(dom.oasc as f64 / (1.0 + ((dom.jenv - dom.ienv) as f32).abs() as f64));
                let mut ad = alidisplay(f, om, cm, &dom.tr, sub)?;
                (ad.sc, ad.avgpp) = (dom_score, avgpp);
                (ad.sqfrom, ad.sqto) = (sqfrom + s - 1, sqto + s - 1);
                hits.push(HmmHit {
                    start: sqfrom + s - 1,
                    stop: sqto + s - 1,
                    score: dom_score,
                    bias: dom_bias,
                    pvalue: exp_surv(dom_score as f64, f.ev.lftau as f64, f.ev.lflambda as f64),
                    ad,
                });
            }
        }
        wins = rerun;
    }
    Ok(hits)
}

/// `p7_alidisplay_EncodePostProb()`: the PP line's character for posterior `p`.
fn encode_pp(p: f32) -> u8 {
    let v = p as f64 + 0.05;
    if v >= 1.0 {
        b'*'
    } else {
        (v * 10.0) as u8 + b'0'
    }
}

/// `p7_alidisplay_Create(tr, 0, om, sq)` then `cm_alidisplay_CreateFromP7()` for a domain's
/// trace `tr` (residues numbered in the window `sub`): the lines from the first to the last
/// match state, model coordinates from the HMM's match states, and the G+C fraction of the
/// aligned residues. Score, average PP and sequence coordinates are the caller's to set.
fn alidisplay(f: &P7Filter, om: &OProfile, cm: &Cm, tr: &Trace, sub: &[u8]) -> Result<AliDisplay> {
    let hmm = &f.hmm;
    let missing = |what: &str| Error::Input(format!("filter HMM {} has no {what} line", hmm.name));
    let (z1, z2) = tr
        .first_domain_span()
        .ok_or_else(|| Error::Input("domain trace without a match state".into()))?;
    let cons = hmm
        .consensus
        .as_deref()
        .ok_or_else(|| missing("consensus (CONS)"))?;
    let cs = hmm
        .cs
        .as_deref()
        .ok_or_else(|| missing("consensus structure (CS)"))?;
    let rf = hmm.rf.as_deref();
    let abc = Alphabet::Rna;
    let (sym, inmap) = (abc.symbols(), abc.inmap());
    let nq = nqf(om.m);
    // p7_oprofile_FGetEmission(): match odds ratio of residue x at node k
    let emission = |k: usize, x: u8| om.rfv[(x as usize * nq + (k - 1) % nq) * 4 + (k - 1) / nq];
    let n = z2 - z1 + 1;
    let mut rfline = rf.map(|_| Vec::with_capacity(n));
    let (mut csline, mut model, mut mline, mut aseq, mut ppline) = (
        Vec::with_capacity(n),
        Vec::with_capacity(n),
        Vec::with_capacity(n),
        Vec::with_capacity(n),
        Vec::with_capacity(n),
    );
    for z in z1..=z2 {
        let (st, k) = (tr.st[z], tr.k[z] as usize);
        let ins = st == St::I;
        if let (Some(l), Some(rf)) = (rfline.as_mut(), rf) {
            l.push(if ins { b'.' } else { rf[k] });
        }
        csline.push(if ins { b'.' } else { cs[k] });
        ppline.push(if st == St::D {
            b'.'
        } else {
            encode_pp(tr.pp[z])
        });
        match st {
            St::M => {
                let x = sub[tr.i[z] as usize - 1];
                model.push(cons[k]);
                mline.push(if x == inmap[cons[k] as usize] {
                    cons[k]
                } else if emission(k, x) > 1.0 {
                    b'+'
                } else {
                    b' '
                });
                aseq.push(sym[x as usize].to_ascii_uppercase());
            }
            St::I => {
                let x = sub[tr.i[z] as usize - 1];
                model.push(b'.');
                mline.push(b' ');
                aseq.push(sym[x as usize].to_ascii_lowercase());
            }
            _ => {
                model.push(cons[k]);
                mline.push(b' ');
                aseq.push(b'-');
            }
        }
    }
    let (hmmfrom, hmmto) = (tr.k[z1], tr.k[z2]);
    let (sqfrom, sqto) = (tr.i[z1] as i64, tr.i[z2] as i64);
    let mut act = [0.0f32; 4];
    for &x in &sub[(sqfrom - 1) as usize..sqto as usize] {
        fcount(&mut act, x);
    }
    Ok(AliDisplay {
        rfline,
        ncline: Vec::new(),
        csline,
        model,
        mline,
        aseq,
        ppline: Some(ppline),
        sc: 0.0,
        avgpp: 0.0,
        cmname: cm.name.clone(),
        cmacc: cm.acc.clone().unwrap_or_default(),
        sqname: String::new(),
        sqacc: String::new(),
        sqfrom,
        sqto,
        cfrom_emit: hmmfrom,
        cto_emit: hmmto,
        cfrom_span: hmmfrom,
        cto_span: hmmto,
        clen: cm.clen as i32,
        gc: (act[1] + act[2]) / (sqto - sqfrom + 1) as f32,
        hmmonly: true,
    })
}

#[cfg(test)]
mod tests {
    use super::{e2score, encode_pp};

    /// HMMER adds 0.05 in double: 0.95f stays just under 1 and is '9', not '*'.
    #[test]
    fn pp_code_adds_in_double() {
        assert_eq!(encode_pp(0.95), b'9');
        assert_eq!(encode_pp(0.96), b'*');
        assert_eq!(encode_pp(0.0), b'0');
        assert_eq!(encode_pp(0.449), b'4');
    }

    /// E-value 10 over 1e6 residues with hits of 100: 1e4 hits, P = 1e-3.
    #[test]
    fn e2score_is_the_exponential_tail() {
        let t = e2score(10.0, 1e6, 100, -5.0, 0.7);
        let p = (-0.7f64 * (t + 5.0)).exp();
        assert!((p - 1e-3).abs() < 1e-7, "{p}");
    }
}
