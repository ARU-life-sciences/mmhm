//! Domain definition (`p7_domaindef.c`, the protein path): regions from posterior decoding,
//! multi-domain regions split by clustering stochastic tracebacks, and each envelope rescored
//! with full Forward/Backward, an optimal accuracy alignment and a null2 bias correction.

use crate::dp::decoding::{decoding, domain_decoding};
use crate::dp::fwdback::{DpRange, FMatrix, backward, forward};
use crate::dp::null2::{null2_by_expectation, null2_by_trace};
use crate::dp::optacc::{oa_trace, optimal_accuracy};
use crate::dp::stotrace::stochastic_trace;
use crate::float::{ftz, logf};
use crate::oprofile::OProfile;
use crate::profile::Mode;
use crate::rng::Rng;
use crate::spensemble::{LinkParams, SpEnsemble};
use crate::trace::Trace;

/// One domain (`P7_DOMAIN`). Coordinates are 1-based and inclusive.
#[derive(Clone, Debug)]
pub struct Domain {
    pub ienv: usize,
    pub jenv: usize,
    pub iali: usize,
    pub jali: usize,
    pub hmmfrom: usize,
    pub hmmto: usize,
    /// Forward score of the envelope, nats, without null2.
    pub envsc: f32,
    /// null2 score of the envelope, nats.
    pub domcorrection: f32,
    pub dombias: f32,
    /// Expected number of correctly aligned residues.
    pub oasc: f32,
    pub bitscore: f32,
    pub lnp: f64,
    pub is_reported: bool,
    pub is_included: bool,
    /// The optimal accuracy trace, residue numbers in the full sequence, with posteriors.
    pub tr: Trace,
}

/// `P7_DOMAINDEF`: reusable work space, thresholds and the results for one sequence.
pub struct DomainDef {
    pub mocc: Vec<f32>,
    pub btot: Vec<f32>,
    pub etot: Vec<f32>,
    /// null2 log-odds per residue 1..=L (0 outside envelopes).
    pub n2sc: Vec<f32>,
    rng: Rng,
    pub do_reseeding: bool,
    sp: SpEnsemble,
    tr: Trace,
    fwd: FMatrix,
    bck: FMatrix,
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
    pub dcl: Vec<Domain>,
}

impl DomainDef {
    /// `p7_domaindef_Create` with the pipeline's RNG seed (`--seed`, default 42).
    pub fn new(seed: u32) -> DomainDef {
        DomainDef {
            mocc: Vec::new(),
            btot: Vec::new(),
            etot: Vec::new(),
            n2sc: Vec::new(),
            rng: Rng::new(seed),
            do_reseeding: true,
            sp: SpEnsemble::default(),
            tr: Trace::new(true),
            fwd: FMatrix::new(),
            bck: FMatrix::new(),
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

    /// `p7_domaindef_Reuse`.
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

    /// `p7_domaindef_ByPosteriorHeuristics` (not long_target): `oxf` and `oxb` are the Forward
    /// and Backward parser matrices of `dsq` (unpadded, residue i at `dsq[i-1]`). `om` is left
    /// in the mode and length it came in.
    pub fn by_posterior_heuristics(
        &mut self,
        dsq: &[u8],
        om: &mut OProfile,
        oxf: &FMatrix,
        oxb: &FMatrix,
    ) -> Result<(), DpRange> {
        let l = dsq.len();
        let (save_l, save_mode) = (om.l, om.mode);
        domain_decoding(om, oxf, oxb, &mut self.btot, &mut self.etot, &mut self.mocc)?;
        self.n2sc.clear();
        self.n2sc.resize(l + 1, 0.0);
        self.nexpected = self.btot[l];
        om.reconfig_unihit(save_l);

        let mut i: Option<usize> = None;
        let mut triggered = false;
        for j in 1..=l {
            if !triggered {
                let d = ftz(self.mocc[j] - ftz(self.btot[j] - self.btot[j - 1]));
                if d < self.rt2 || i.is_none() {
                    i = Some(j);
                }
                if self.mocc[j] >= self.rt1 {
                    triggered = true;
                }
            } else if ftz(self.mocc[j] - ftz(self.etot[j] - self.etot[j - 1])) < self.rt2 {
                let i0 = i.unwrap();
                self.nregions += 1;
                if self.is_multidomain_region(i0, j) {
                    self.nclustered += 1;
                    om.reconfig_multihit(save_l);
                    // (HMMER ignores this Forward's status)
                    let _ = forward(om, &dsq[i0 - 1..j], &mut self.fwd, true);
                    let nc = self.region_trace_ensemble(om, dsq, i0, j);
                    om.reconfig_unihit(save_l);
                    let mut last_j2 = 0;
                    for d in 0..nc {
                        let (i2, j2) = (self.sp.sigc[d].i as usize, self.sp.sigc[d].j as usize);
                        if i2 <= last_j2 {
                            self.noverlaps += 1;
                        }
                        self.nenvelopes += 1;
                        if self.rescore_isolated_domain(om, dsq, i2, j2, true) {
                            last_j2 = j2;
                        }
                    }
                    self.sp.reuse();
                    self.tr.reuse();
                } else {
                    self.nenvelopes += 1;
                    self.rescore_isolated_domain(om, dsq, i0, j, false);
                }
                i = None;
                triggered = false;
            }
        }
        match save_mode {
            Mode::Local | Mode::Glocal => om.reconfig_multihit(save_l),
            Mode::UniLocal | Mode::UniGlocal => om.reconfig_unihit(save_l),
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

    /// `region_trace_ensemble`: sample tracebacks of region ireg..jreg (whose Forward matrix is
    /// in `self.fwd`), set its null2 scores, and cluster the sampled domains. Returns how many
    /// clusters survive, in `self.sp.sigc`.
    fn region_trace_ensemble(
        &mut self,
        om: &OProfile,
        dsq: &[u8],
        ireg: usize,
        jreg: usize,
    ) -> usize {
        let lr = jreg - ireg + 1;
        self.n2sc[ireg..=jreg].fill(0.0);
        if self.do_reseeding {
            self.rng.reinit();
        }
        for t in 0..self.nsamples {
            stochastic_trace(&mut self.rng, om, &self.fwd, &mut self.tr);
            self.tr.index();
            let mut pos = 1;
            for d in 0..self.tr.ndom {
                let tr = &self.tr;
                let off = ireg as i32 - 1;
                self.sp.add(
                    t,
                    tr.sqfrom[d] + off,
                    tr.sqto[d] + off,
                    tr.hmmfrom[d],
                    tr.hmmto[d],
                );
                let null2 = null2_by_trace(om, tr, tr.tfrom[d], tr.tto[d]);
                // (HMMER's first loop includes sqfrom itself)
                while pos <= tr.sqfrom[d] as usize {
                    self.n2sc[ireg + pos - 1] += 1.0;
                    pos += 1;
                }
                while pos <= tr.sqto[d] as usize {
                    self.n2sc[ireg + pos - 1] += null2[dsq[ireg + pos - 2] as usize];
                    pos += 1;
                }
            }
            while pos <= lr {
                self.n2sc[ireg + pos - 1] += 1.0;
                pos += 1;
            }
            self.tr.reuse();
        }
        for pos in ireg..=jreg {
            self.n2sc[pos] = logf(ftz(self.n2sc[pos] / self.nsamples as f32));
        }
        let lp = LinkParams {
            min_overlap: self.min_overlap,
            of_smaller: self.of_smaller,
            max_diagdiff: self.max_diagdiff,
        };
        let nc = self.sp.cluster(&lp, self.min_posterior, self.min_endpointp);

        // remove clusters dominated (by posterior) by one overlapping them by 80% or more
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

    /// `rescore_isolated_domain`; true if a domain was added.
    fn rescore_isolated_domain(
        &mut self,
        om: &OProfile,
        dsq: &[u8],
        i: usize,
        j: usize,
        null2_is_done: bool,
    ) -> bool {
        let sub = &dsq[i - 1..j];
        let envsc = match forward(om, sub, &mut self.fwd, true) {
            Ok(s) => s,
            Err(_) => panic!("Forward failed on envelope {i}..{j} (HMMER aborts here)"),
        };
        if backward(om, sub, &self.fwd, &mut self.bck, true).is_err() {
            panic!("Backward failed on envelope {i}..{j} (HMMER aborts here)");
        }
        if decoding(om, &self.fwd, &mut self.bck).is_err() {
            // numeric overflow: taken as repetitive garbage [J3/119-121]
            self.tr.reuse();
            return false;
        }
        let pp = &self.bck;
        let oasc = optimal_accuracy(om, pp, &mut self.fwd);
        oa_trace(om, pp, &self.fwd, &mut self.tr);
        for v in self.tr.i.iter_mut() {
            if *v > 0 {
                *v += i as i32 - 1;
            }
        }
        let (z1, z2) = self
            .tr
            .first_domain_span()
            .expect("domain trace without an M state");
        let tr = &self.tr;
        let (iali, jali) = (tr.i[z1] as usize, tr.i[z2] as usize);
        let (hmmfrom, hmmto) = (tr.k[z1] as usize, tr.k[z2] as usize);
        if !null2_is_done {
            let null2 = null2_by_expectation(om, pp);
            for pos in i..=j {
                self.n2sc[pos] = logf(null2[dsq[pos - 1] as usize]);
            }
        }
        let mut domcorrection = 0.0f32;
        for &x in &self.n2sc[i..=j] {
            domcorrection += x;
        }
        let tr = std::mem::replace(&mut self.tr, Trace::new(true));
        self.dcl.push(Domain {
            ienv: i,
            jenv: j,
            iali,
            jali,
            hmmfrom,
            hmmto,
            envsc,
            domcorrection,
            dombias: 0.0,
            oasc,
            bitscore: 0.0,
            lnp: 0.0,
            is_reported: false,
            is_included: false,
            tr,
        });
        true
    }
}

mod longtarget;
pub use longtarget::{Reparam, fwd_emission_array, update_fwd_emissions};
