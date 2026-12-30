//! Domains and domain definition (`p7_domaindef.c`): where in a target the model matches, and
//! each match's scores.
//!
//! Every hit of every search carries its domains as [`Domain`]s
//! ([`crate::tophits::Hit::dcl`]): each an envelope and its alignment, with coordinates
//! 1-based and inclusive, a bit score and a P-value. hmmsearch and hmmscan define them as HMMER
//! does on proteins: regions from posterior decoding, multi-domain regions split by clustering
//! stochastic tracebacks, and each envelope rescored with full Forward/Backward, an optimal
//! accuracy alignment and a null2 bias correction. nhmmer's variant (`long_target`) rescores
//! each envelope with the model's emissions reparameterised to its composition.
//!
//! The workspace that does this (`DomainDef`) is internal to the searches.

use crate::dp::decoding::domain_decoding;
use crate::dp::fwdback::{
    BckJob, DpRange, FMatrix, FwdJob, backward, backward_batch, forward, forward_batch,
};
use crate::dp::null2::{Null2Work, null2_by_expectation};
use crate::dp::optacc::{decoding_optacc, oa_trace};
use crate::dp::stotrace::Sampler;
use crate::float::{ftz, logf};
use crate::oprofile::{OProfile, nqf};
use crate::profile::Mode;
use crate::rng::Rng;
use crate::spensemble::{LinkParams, SpEnsemble};
use crate::trace::Trace;

/// One domain of a hit (HMMER's `P7_DOMAIN`): an envelope, its optimal accuracy alignment, and
/// its scores.
///
/// Coordinates are 1-based and inclusive: residues of the sequence searched (the target of
/// hmmsearch and nhmmer, the query of hmmscan and nhmmscan), and nodes of the model for
/// `hmmfrom` and `hmmto`. nhmmer and nhmmscan number residues on the top strand: a hit on the
/// reverse complement has `iali > jali` and `ienv > jenv`.
#[derive(Clone, Debug)]
pub struct Domain {
    /// The envelope's first residue (`ienv`).
    pub ienv: usize,
    /// The envelope's last residue (`jenv`).
    pub jenv: usize,
    /// The alignment's first residue (`iali`).
    pub iali: usize,
    /// The alignment's last residue (`jali`).
    pub jali: usize,
    /// The alignment's first model node.
    pub hmmfrom: usize,
    /// The alignment's last model node.
    pub hmmto: usize,
    /// Forward score of the envelope, nats, without null2.
    pub envsc: f32,
    /// null2 score of the envelope, nats.
    pub domcorrection: f32,
    /// The bias correction taken off the domain's score, nats (`dombias`: `FLogsum(0,
    /// log(omega) + domcorrection)`; nhmmer's is `domcorrection` itself). The tables' domain
    /// `bias` column is this in bits.
    pub dombias: f32,
    /// Expected number of correctly aligned residues.
    pub oasc: f32,
    /// The domain's bit score, bias-corrected, as if it were the only domain in the target
    /// (`bitscore`).
    pub bitscore: f32,
    /// The natural-log P-value of `bitscore` (`lnP`). For nhmmer and nhmmscan it is the hit's
    /// [`lnp`](crate::tophits::Hit::lnp), with the search space in.
    pub lnp: f64,
    /// Whether the domain passes the domain reporting threshold (`is_reported`). The
    /// `--domtblout` table lists the reported domains of reported hits.
    pub is_reported: bool,
    /// Whether the domain passes the domain inclusion threshold (`is_included`).
    pub is_included: bool,
    /// The optimal accuracy trace, residue numbers in the full sequence, with posteriors
    /// (hmmsearch and hmmscan). nhmmer and nhmmscan domains leave it empty.
    pub tr: Trace,
}

/// An envelope to rescore, and the multi-domain region it came from (if it did).
#[derive(Clone, Copy)]
struct Envelope {
    i: usize,
    j: usize,
    null2_is_done: bool,
    region: Option<usize>,
}

/// `P7_DOMAINDEF`: reusable work space, thresholds and the results for one sequence.
// public for the long-target pipeline's plumbing and dev/p7dump_fmt.rs (examples/p7dump.rs),
// not API: callers get domains in `Hit::dcl`
#[doc(hidden)]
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
    /// Room for null2 of each sampled domain.
    n2w: Null2Work,
    /// The trace ensembles' sampler.
    smp: Sampler,
    fwd: FMatrix,
    bck: FMatrix,
    /// Forward and Backward matrices for envelopes rescored together.
    envm: Vec<(FMatrix, FMatrix)>,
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
            n2w: Null2Work::default(),
            smp: Sampler::default(),
            fwd: FMatrix::new(),
            bck: FMatrix::new(),
            envm: Vec::new(),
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
    ///
    /// # Errors
    ///
    /// [`DpRange`] when posterior decoding overflows (HMMER's `eslERANGE`).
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
        let mut envs: Vec<Envelope> = Vec::new();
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
                    let mut fwd = std::mem::take(&mut self.fwd);
                    let _ = forward(om, &dsq[i0 - 1..j], &mut fwd, true);
                    let nc = self.region_trace_ensemble(om, &fwd, dsq, i0, j, true);
                    self.fwd = fwd;
                    om.reconfig_unihit(save_l);
                    for d in 0..nc {
                        envs.push(Envelope {
                            i: self.sp.sigc[d].i as usize,
                            j: self.sp.sigc[d].j as usize,
                            null2_is_done: true,
                            region: Some(self.nclustered),
                        });
                    }
                    self.sp.reuse();
                    self.tr.reuse();
                } else {
                    envs.push(Envelope {
                        i: i0,
                        j,
                        null2_is_done: false,
                        region: None,
                    });
                }
                i = None;
                triggered = false;
            }
        }
        // The envelopes are rescored after all the regions are found (nothing they write is
        // read by the regions' sampling), and their overlaps counted as HMMER counts them,
        // within each multi-domain region, against the last envelope that gave a domain.
        let added = self.rescore_envelopes(om, dsq, &envs);
        let (mut region, mut last_j2) = (None, 0);
        for (e, &ok) in envs.iter().zip(&added) {
            self.nenvelopes += 1;
            if e.region.is_some() {
                if e.region != region {
                    (region, last_j2) = (e.region, 0);
                }
                if e.i <= last_j2 {
                    self.noverlaps += 1;
                }
                if ok {
                    last_j2 = e.j;
                }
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
    /// `fwd`), set its null2 scores (with `null2`; nhmmer's envelopes take theirs from
    /// elsewhere, and leave `n2sc` alone), and cluster the sampled domains. Returns how many
    /// clusters survive, in `self.sp.sigc`.
    fn region_trace_ensemble(
        &mut self,
        om: &OProfile,
        fwd: &FMatrix,
        dsq: &[u8],
        ireg: usize,
        jreg: usize,
        null2: bool,
    ) -> usize {
        let lr = jreg - ireg + 1;
        if null2 {
            self.n2sc[ireg..=jreg].fill(0.0);
        }
        if self.do_reseeding {
            self.rng.reinit();
        }
        let kp = om.abc.kp();
        let off = ireg as i32 - 1;
        self.smp.prepare(om, fwd);
        for t in 0..self.nsamples {
            let n2w = null2.then_some(&mut self.n2w);
            self.smp.sample(&mut self.rng, om, fwd, n2w);
            let smp = &self.smp;
            let mut pos = 1;
            // (the sampler gives the domains last first)
            for (d, &[sqfrom, sqto, hmmfrom, hmmto]) in smp.doms.iter().enumerate().rev() {
                self.sp.add(t, sqfrom + off, sqto + off, hmmfrom, hmmto);
                if !null2 {
                    continue;
                }
                let null2 = &smp.null2[d * kp..(d + 1) * kp];
                // (HMMER's first loop includes sqfrom itself)
                while pos <= sqfrom as usize {
                    self.n2sc[ireg + pos - 1] += 1.0;
                    pos += 1;
                }
                while pos <= sqto as usize {
                    self.n2sc[ireg + pos - 1] += null2[dsq[ireg + pos - 2] as usize];
                    pos += 1;
                }
            }
            if null2 {
                while pos <= lr {
                    self.n2sc[ireg + pos - 1] += 1.0;
                    pos += 1;
                }
            }
        }
        if null2 {
            for pos in ireg..=jreg {
                self.n2sc[pos] = logf(ftz(self.n2sc[pos] / self.nsamples as f32));
            }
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
        let (mut fwd, mut bck) = (std::mem::take(&mut self.fwd), std::mem::take(&mut self.bck));
        let envsc = match forward(om, sub, &mut fwd, true) {
            Ok(s) => s,
            Err(_) => panic!("Forward failed on envelope {i}..{j} (HMMER aborts here)"),
        };
        if backward(om, sub, &fwd, &mut bck, true).is_err() {
            panic!("Backward failed on envelope {i}..{j} (HMMER aborts here)");
        }
        let added = self.envelope_domain(om, dsq, i, j, null2_is_done, envsc, &mut fwd, &mut bck);
        (self.fwd, self.bck) = (fwd, bck);
        added
    }

    /// [`rescore_isolated_domain`](Self::rescore_isolated_domain) on each envelope in turn
    /// (in `envs` order, as HMMER does them), with their Forward and Backward run several at a
    /// time ([`forward_batch`]). Whether each added a domain.
    fn rescore_envelopes(&mut self, om: &OProfile, dsq: &[u8], envs: &[Envelope]) -> Vec<bool> {
        /// Envelopes per batch, and DP cells ((L+1) * Q) per batch: a full batch's matrices
        /// are 96 MB (long TE proteins against models of thousands of nodes need that much
        /// to pair their envelopes at all).
        const ENVS: usize = 6;
        const CELLS: usize = 1 << 20;
        let nq = nqf(om.m);
        let cells = |e: &Envelope| (e.j - e.i + 2) * nq;
        let mut added = Vec::with_capacity(envs.len());
        let mut k = 0;
        while k < envs.len() {
            let (mut end, mut n) = (k + 1, cells(&envs[k]));
            while end < envs.len() && end - k < ENVS && n + cells(&envs[end]) <= CELLS {
                n += cells(&envs[end]);
                end += 1;
            }
            let batch = &envs[k..end];
            k = end;
            if batch.len() == 1 {
                let e = batch[0];
                added.push(self.rescore_isolated_domain(om, dsq, e.i, e.j, e.null2_is_done));
                continue;
            }
            let mut mats = std::mem::take(&mut self.envm);
            if mats.len() < batch.len() {
                mats.resize_with(batch.len(), Default::default);
            }
            let mut fj: Vec<FwdJob> = batch
                .iter()
                .zip(mats.iter_mut())
                .map(|(e, (f, _))| FwdJob {
                    dsq: &dsq[e.i - 1..e.j],
                    xf: om.xf,
                    rf: None,
                    mx: f,
                    sc: Ok(0.0),
                })
                .collect();
            forward_batch(om, &mut fj, true);
            let fsc: Vec<_> = fj.iter().map(|jb| jb.sc).collect();
            drop(fj);
            let mut bj: Vec<BckJob> = batch
                .iter()
                .zip(mats.iter_mut())
                .map(|(e, (f, b))| BckJob {
                    dsq: &dsq[e.i - 1..e.j],
                    xf: om.xf,
                    rf: None,
                    fwd: &*f,
                    bck: b,
                    sc: Ok(0.0),
                })
                .collect();
            backward_batch(om, &mut bj, true);
            let bsc: Vec<_> = bj.iter().map(|jb| jb.sc).collect();
            drop(bj);
            for (e, ((f, b), (fs, bs))) in
                batch.iter().zip(mats.iter_mut().zip(fsc.iter().zip(&bsc)))
            {
                let (i, j) = (e.i, e.j);
                let Ok(envsc) = *fs else {
                    panic!("Forward failed on envelope {i}..{j} (HMMER aborts here)");
                };
                if bs.is_err() {
                    panic!("Backward failed on envelope {i}..{j} (HMMER aborts here)");
                }
                added.push(self.envelope_domain(om, dsq, i, j, e.null2_is_done, envsc, f, b));
            }
            // (each matrix keeps the longest envelope it has held: let long ones go)
            if mats
                .iter()
                .map(|(f, b)| f.dp.len() + b.dp.len())
                .sum::<usize>()
                > 8 * CELLS
            {
                mats.clear();
            }
            self.envm = mats;
        }
        added
    }

    /// The rest of `rescore_isolated_domain` once the envelope's full Forward (`fwd`, score
    /// `envsc`) and Backward (`bck`) are done: posterior decoding, the optimal accuracy
    /// alignment, null2, and the domain. False if decoding overflows (no domain).
    #[allow(clippy::too_many_arguments)]
    fn envelope_domain(
        &mut self,
        om: &OProfile,
        dsq: &[u8],
        i: usize,
        j: usize,
        null2_is_done: bool,
        envsc: f32,
        fwd: &mut FMatrix,
        bck: &mut FMatrix,
    ) -> bool {
        let Ok(oasc) = decoding_optacc(om, fwd, bck) else {
            // numeric overflow: taken as repetitive garbage [J3/119-121]
            self.tr.reuse();
            return false;
        };
        let pp = &*bck;
        oa_trace(om, pp, fwd, &mut self.tr);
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
        // the domain keeps a copy the size of its trace, and the room stays for the next one
        // (taking it and starting an empty trace grew the next one push by push)
        let tr = self.tr.clone();
        self.tr.reuse();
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
// nhmmer's domain definition plumbing, public for `pipeline::longtarget`; not API
#[doc(hidden)]
pub use longtarget::{LongPlan, LongRegions, Reparam, fwd_emission_array, update_fwd_emissions};
