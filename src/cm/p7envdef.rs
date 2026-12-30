//! Infernal's glocal envelope definition (`cm_p7_domaindef.c`,
//! `p7_domaindef_GlocalByPosteriorHeuristics()`): HMMER's posterior-decoding heuristics for
//! domains, on the generic glocal profile of the filter HMM. Infernal runs it without null2
//! (`--null2` off by default) and without alignments, so each envelope keeps only its
//! coordinates and its glocal Forward score.

// an engine module of cm::search, public but not API
#![doc(hidden)]

use super::gdp::{GMatrix, g_domain_decoding, g_forward, g_stochastic_trace};
use crate::error::{Error, Result};
use crate::float::ftz;
use crate::profile::Profile;
use crate::rng::Rng;
use crate::spensemble::{LinkParams, SpEnsemble};
use crate::trace::Trace;

/// One envelope (`P7_DOMAIN`, the fields Infernal sets): residues `ienv..=jenv` of the window
/// and their unihit glocal Forward score in nats.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GDomain {
    pub ienv: usize,
    pub jenv: usize,
    pub envsc: f32,
}

/// `P7_DOMAINDEF` as Infernal's pipeline uses it: work space, HMMER's default thresholds,
/// counters that keep growing over every window searched, and the envelopes of the last
/// window.
pub struct GlocalDef {
    pub btot: Vec<f32>,
    pub etot: Vec<f32>,
    pub mocc: Vec<f32>,
    rng: Rng,
    pub do_reseeding: bool,
    sp: SpEnsemble,
    tr: Trace,
    fwd: GMatrix,
    pub rt1: f32,
    pub rt2: f32,
    pub rt3: f32,
    pub nsamples: usize,
    pub min_overlap: f32,
    pub of_smaller: bool,
    pub max_diagdiff: i32,
    pub min_posterior: f32,
    pub min_endpointp: f32,
    pub nexpected: f32,
    pub nregions: usize,
    pub nclustered: usize,
    pub noverlaps: usize,
    pub nenvelopes: usize,
    pub dcl: Vec<GDomain>,
}

impl GlocalDef {
    /// `p7_domaindef_Create` with Infernal's RNG seed (`--seed`, default 181) and its
    /// `--rt1/--rt2/--rt3/--ns` defaults, which are HMMER's.
    pub fn new(seed: u32) -> GlocalDef {
        GlocalDef {
            btot: Vec::new(),
            etot: Vec::new(),
            mocc: Vec::new(),
            rng: Rng::new(seed),
            do_reseeding: true,
            sp: SpEnsemble::default(),
            tr: Trace::new(false),
            fwd: GMatrix::new(),
            rt1: 0.25,
            rt2: 0.10,
            rt3: 0.20,
            nsamples: 200,
            min_overlap: 0.8,
            of_smaller: true,
            max_diagdiff: 4,
            min_posterior: 0.25,
            min_endpointp: 0.02,
            nexpected: 0.0,
            nregions: 0,
            nclustered: 0,
            noverlaps: 0,
            nenvelopes: 0,
            dcl: Vec::new(),
        }
    }

    /// `p7_domaindef_Reuse`: counters and envelopes cleared (the RNG keeps its state).
    pub fn reuse(&mut self) {
        self.dcl.clear();
        self.nexpected = 0.0;
        self.nregions = 0;
        self.nclustered = 0;
        self.noverlaps = 0;
        self.nenvelopes = 0;
        self.sp.reuse();
        self.tr.reuse();
    }

    /// `p7_domaindef_GlocalByPosteriorHeuristics(sq, gm, gxf, gxb, ..., do_null2 = FALSE)`:
    /// `gxf` and `gxb` are the Forward and Backward matrices of `dsq` (the window, unpadded)
    /// with `gm`, a multihit glocal profile configured for the window's length, which is
    /// switched to unihit and back; or one of the unihit profiles of truncated hits
    /// ([`super::trunc::TruncProfiles`]), which is never reconfigured. The envelopes found are
    /// appended to [`Self::dcl`], which the caller clears (Infernal's `ddef->ndom = 0`). An
    /// error, as in Infernal, if a unihit profile finds a region that looks like several
    /// domains (`eslEINCONCEIVABLE`).
    pub fn by_posterior_heuristics(
        &mut self,
        dsq: &[u8],
        gm: &mut Profile,
        gxf: &GMatrix,
        gxb: &GMatrix,
    ) -> Result<()> {
        let n = dsq.len();
        let save_l = gm.l;
        // a unihit profile is never reconfigured (length nor mode)
        let save_mode_is_unihit = !gm.mode.is_multihit();
        g_domain_decoding(gm, gxf, gxb, &mut self.btot, &mut self.etot, &mut self.mocc);
        self.nexpected = self.btot[n];
        if !save_mode_is_unihit {
            gm.reconfig_unihit(save_l);
        }

        let mut i: Option<usize> = None;
        let mut triggered = false;
        for j in 1..=n {
            if !triggered {
                if ftz(self.mocc[j] - ftz(self.btot[j] - self.btot[j - 1])) < self.rt2
                    || i.is_none()
                {
                    i = Some(j);
                }
                if self.mocc[j] >= self.rt1 {
                    triggered = true;
                }
            } else if ftz(self.mocc[j] - ftz(self.etot[j] - self.etot[j - 1])) < self.rt2 {
                let i0 = i.unwrap();
                self.nregions += 1;
                if self.is_multidomain_region(i0, j) {
                    if save_mode_is_unihit {
                        return Err(Error::Input(
                            "unexpected failure during glocal envelope defn".into(),
                        ));
                    }
                    self.nclustered += 1;
                    gm.reconfig_multihit(save_l);
                    let mut fwd = std::mem::take(&mut self.fwd);
                    g_forward(&dsq[i0 - 1..j], gm, &mut fwd);
                    let nc = self.region_trace_ensemble(gm, &fwd, dsq, i0);
                    gm.reconfig_unihit(save_l);
                    let mut last_j2 = 0;
                    for d in 0..nc {
                        let (i2, j2) = (self.sp.sigc[d].i as usize, self.sp.sigc[d].j as usize);
                        if i2 <= last_j2 {
                            self.noverlaps += 1;
                        }
                        self.nenvelopes += 1;
                        self.rescore_isolated_domain(gm, dsq, i2, j2, &mut fwd);
                        last_j2 = j2;
                    }
                    self.fwd = fwd;
                    self.sp.reuse();
                    self.tr.reuse();
                } else {
                    self.nenvelopes += 1;
                    let mut fwd = std::mem::take(&mut self.fwd);
                    self.rescore_isolated_domain(gm, dsq, i0, j, &mut fwd);
                    self.fwd = fwd;
                }
                i = None;
                triggered = false;
            }
        }
        if !save_mode_is_unihit {
            gm.reconfig_multihit(save_l);
        }
        Ok(())
    }

    fn is_multidomain_region(&self, i: usize, j: usize) -> bool {
        let mut max = -1.0f32;
        for z in i..=j {
            let a = ftz(self.etot[z] - self.etot[i - 1]);
            let b = ftz(self.btot[j] - self.btot[z - 1]);
            let expected = if a < b { a } else { b };
            max = if max > expected { max } else { expected };
        }
        max >= self.rt3
    }

    /// `glocal_region_trace_ensemble` without null2: sample `nsamples` paths through the
    /// region that starts at `ireg` (its Forward matrix is `fwd`), cluster their domains and
    /// drop clusters dominated by an overlapping one. Returns how many are left in
    /// `self.sp.sigc`.
    fn region_trace_ensemble(
        &mut self,
        gm: &Profile,
        fwd: &GMatrix,
        dsq: &[u8],
        ireg: usize,
    ) -> usize {
        let lr = fwd.l;
        if self.do_reseeding {
            self.rng.reinit();
        }
        let sub = &dsq[ireg - 1..ireg - 1 + lr];
        let off = ireg as i32 - 1;
        for t in 0..self.nsamples {
            g_stochastic_trace(&mut self.rng, sub, gm, fwd, &mut self.tr);
            self.tr.index();
            for d in 0..self.tr.ndom {
                let tr = &self.tr;
                self.sp.add(
                    t,
                    tr.sqfrom[d] + off,
                    tr.sqto[d] + off,
                    tr.hmmfrom[d],
                    tr.hmmto[d],
                );
            }
            self.tr.reuse();
        }
        let lp = LinkParams {
            min_overlap: self.min_overlap,
            of_smaller: self.of_smaller,
            max_diagdiff: self.max_diagdiff,
        };
        let nc = self.sp.cluster(&lp, self.min_posterior, self.min_endpointp);

        let sig = &self.sp.sigc;
        let mut dominated = vec![false; nc];
        for d in 0..nc {
            for d2 in d + 1..nc {
                let nov = sig[d].j.min(sig[d2].j) - sig[d].i.max(sig[d2].i) + 1;
                if nov == 0 {
                    break;
                }
                let n = (sig[d].j - sig[d].i + 1).min(sig[d2].j - sig[d2].i + 1);
                if (nov as f32 / n as f32) as f64 >= 0.8 {
                    if sig[d].prob > sig[d2].prob {
                        dominated[d2] = true;
                    } else {
                        dominated[d] = true;
                    }
                }
            }
        }
        let mut z = 0;
        self.sp.sigc.retain(|_| {
            z += 1;
            !dominated[z - 1]
        });
        self.sp.sigc.len()
    }

    /// `glocal_rescore_isolated_domain` without null2 or alignment: the unihit Forward score
    /// of residues i..=j, stored as an envelope.
    fn rescore_isolated_domain(
        &mut self,
        gm: &Profile,
        dsq: &[u8],
        i: usize,
        j: usize,
        mx: &mut GMatrix,
    ) {
        let envsc = g_forward(&dsq[i - 1..j], gm, mx);
        self.dcl.push(GDomain {
            ienv: i,
            jenv: j,
            envsc,
        });
    }
}
