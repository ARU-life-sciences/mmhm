//! Domain definition for nhmmer (`p7_domaindef_ByPosteriorHeuristics` with `long_target`):
//! the same regions and clustering as the protein path, but each envelope is rescored with the
//! model's Forward emissions reparameterised to the envelope's own composition
//! (`reparameterize_model`), trimmed to 20 residues around its alignment, and its bias
//! correction is the score difference to the unreparameterised model.
//!
//! Reverting the reparameterisation does not restore the original emissions exactly: HMMER
//! rebuilds them from emission probabilities captured at the start of the window
//! (`p7_oprofile_GetFwdEmissionArray`), which round-trip through log and exp. [`Reparam`]
//! carries the emissions a revert installs, so the caller can follow how they drift.

use super::{Domain, DomainDef};
use crate::alphabet::Alphabet;
use crate::dp::decoding::domain_decoding;
use crate::dp::f4::F4;
use crate::dp::fwdback::{
    BckJob, DpRange, FMatrix, FwdJob, Xf, backward_batch, backward_with, forward_batch,
    forward_with,
};
use crate::dp::optacc::{decoding_optacc, oa_trace};
use crate::float::{ftz, log, to_f32};
use crate::oprofile::{OProfile, nqf, sse_expf4};
use crate::profile::Mode;
use crate::trace::Trace;

/// The emission probabilities HMMER captures from a profile's Forward match odds
/// (`p7_oprofile_GetFwdEmissionArray`): `[k * Kp + x] = rfv(k, x) * f[x]` for nodes 1..=M and
/// canonical residues (the only entries anything reads).
// public for pipeline::longtarget (Forward emission generations); not API
#[doc(hidden)]
pub fn fwd_emission_array(m: usize, abc: Alphabet, rfv: &[f32], bgf: &[f32]) -> Vec<f32> {
    let (k, kp) = (abc.k(), abc.kp());
    let nq = nqf(m);
    let mut arr = vec![0.0f32; (m + 1) * kp];
    for node in 1..=m {
        let (q, z) = ((node - 1) % nq, (node - 1) / nq);
        for x in 0..k {
            arr[node * kp + x] = ftz(rfv[(x * nq + q) * 4 + z] * bgf[x]);
        }
    }
    arr
}

/// `p7_oprofile_UpdateFwdEmissionScores`: Forward match odds (striped `rfv`) from emission
/// probabilities `fwd_em` and background `bgf`; degenerate codes get the expected score, and
/// masked positions (`mm[k] == 'm'`) score 0.
// public for pipeline::longtarget (Forward emission generations); not API
#[doc(hidden)]
pub fn update_fwd_emissions(
    m: usize,
    abc: Alphabet,
    fwd_em: &[f32],
    bgf: &[f32],
    mm: Option<&[u8]>,
) -> Vec<f32> {
    let (k, kp) = (abc.k(), abc.kp());
    let nq = nqf(m);
    // each degenerate code's residues and the sum of their frequencies (the same at every node)
    let degen: Vec<(u32, f32)> = (k + 1..=kp - 3)
        .map(|x| {
            let mask = abc.degeneracy(x as u8);
            let mut denom = 0.0f32;
            for (y, &f) in bgf.iter().enumerate().take(k) {
                if mask & (1 << y) != 0 {
                    denom = ftz(denom + f);
                }
            }
            (mask, denom)
        })
        .collect();
    // scores by node (padding nodes past M: -inf, so expf gives 0), then expf four nodes at a
    // time in their striped order, as HMMER does
    let mut all = vec![f32::NEG_INFINITY; (4 * nq + 1) * kp];
    // each residue's score times its frequency, by residue then node (for the degenerate codes)
    let mut wsc = vec![0.0f32; k * m];
    for node in 1..=m {
        let sc = &mut all[node * kp..(node + 1) * kp];
        let masked = mm.is_some_and(|mm| mm[node] == b'm');
        for x in 0..k {
            sc[x] = if masked {
                0.0
            } else {
                to_f32(log(fwd_em[node * kp + x] as f64 / bgf[x] as f64))
            };
            wsc[x * m + node - 1] = ftz(sc[x] * bgf[x]);
        }
    }
    // esl_abc_FExpectScVec: a degenerate code's score is the mean of its residues' scores
    // weighted by their frequencies, the residues added in ascending order (one code at a time
    // over all the nodes, so that the same steps run on many nodes at once)
    let mut acc = vec![0.0f32; m];
    for (d, &(mask, denom)) in degen.iter().enumerate() {
        acc.fill(0.0);
        let mut bits = mask;
        while bits != 0 {
            let y = bits.trailing_zeros() as usize;
            bits &= bits - 1;
            for (a, &w) in acc.iter_mut().zip(&wsc[y * m..(y + 1) * m]) {
                *a = ftz(*a + w);
            }
        }
        for (node, &a) in (1..=m).zip(&acc) {
            all[node * kp + k + 1 + d] = ftz(a / denom);
        }
    }
    let mut rfv = vec![0.0f32; kp * nq * 4];
    #[cfg(x86simd)]
    if let Some(e8) = crate::dp::expf8::Expf8::new() {
        e8.striped(&all, nq, kp, &mut rfv);
        return rfv;
    }
    for q in 0..nq {
        let lane = |z: usize, x: usize| all[(q + 1 + z * nq) * kp + x];
        for x in 0..kp {
            let v = [lane(0, x), lane(1, x), lane(2, x), lane(3, x)];
            // (expf of -inf is +0, which rfv holds: the gap, '*' and '~' codes, and nodes past M)
            if v != [f32::NEG_INFINITY; 4] {
                rfv[(x * nq + q) * 4..][..4].copy_from_slice(&sse_expf4(v));
            }
        }
    }
    rfv
}

/// `esl_sq_CountResidues` then `esl_vec_FNorm`: the composition of `dsq`, degenerate codes
/// split evenly, gaps and missing or non-residue codes skipped.
fn composition(abc: Alphabet, dsq: &[u8]) -> Vec<f32> {
    let k = abc.k();
    let mut ct = vec![0.0f32; k];
    for &x in dsq {
        if (x as usize) < k {
            ct[x as usize] += 1.0;
        } else if x == abc.gap() || x == abc.missing() || x == abc.nonresidue() {
            continue;
        } else {
            let w = ftz(1.0 / abc.ndegen(x) as f32);
            let mask = abc.degeneracy(x);
            for (y, c) in ct.iter_mut().enumerate() {
                if mask & (1 << y) != 0 {
                    *c = ftz(*c + w);
                }
            }
        }
    }
    // esl_vec_FSum (Kahan)
    let (mut sum, mut c) = (0.0f32, 0.0f32);
    for &v in &ct {
        let y = ftz(v - c);
        let t = ftz(sum + y);
        c = ftz(ftz(t - sum) - y);
        sum = t;
    }
    if sum != 0.0 {
        for v in &mut ct {
            *v = ftz(*v / sum);
        }
    } else {
        ct.fill(to_f32(1.0 / (k as f32) as f64));
    }
    ct
}

/// What `reparameterize_model` works from during one LongTarget call (one strand of one
/// sequence block).
// public for pipeline::longtarget's window scoring; not API
#[doc(hidden)]
pub struct Reparam<'a> {
    /// The model's alphabet.
    pub abc: Alphabet,
    /// The background frequencies (`bg->f`).
    pub bgf: &'a [f32],
    /// Emission probabilities captured at the start of the call ([`fwd_emission_array`]).
    pub fwd_em: &'a [f32],
    /// The Forward match odds a revert installs: [`update_fwd_emissions`] of `fwd_em` with
    /// the plain background.
    pub revert_rfv: &'a [f32],
    /// `om->mm`, the model mask, when the model has one.
    pub mm: Option<&'a [u8]>,
    /// Whether a revert has happened (the profile now holds `revert_rfv`).
    pub reverted: bool,
}

impl Reparam<'_> {
    /// `reparameterize_model(bg, om, sq, start, L, ..)`: the background mixed with the
    /// composition of residues `start..start+len` (1-based) of `dsq`, which is the whole
    /// window (`sq->n` sets the mixing weight).
    /// The Forward match odds (striped) `reparameterize_model` installs.
    fn rfv(&self, m: usize, dsq: &[u8], start: usize, len: usize) -> Vec<f32> {
        let smooth = to_f32(25.0 / (dsq.len().clamp(50, 100) as f64));
        let ct = composition(self.abc, &dsq[start - 1..start - 1 + len]);
        let f: Vec<f32> = (0..self.abc.k())
            .map(|x| {
                to_f32(ftz(smooth * self.bgf[x]) as f64 + (1.0 - smooth as f64) * ct[x] as f64)
            })
            .collect();
        update_fwd_emissions(m, self.abc, self.fwd_em, &f, self.mm)
    }

    /// [`rfv`](Self::rfv) as the vectors `om.rf4` holds.
    fn rf4(&self, m: usize, dsq: &[u8], start: usize, len: usize) -> Vec<F4> {
        let rfv = self.rfv(m, dsq, start, len);
        rfv.as_chunks::<4>()
            .0
            .iter()
            .map(|c| F4::from_array(*c))
            .collect()
    }

    /// `reparameterize_model(bg, om, NULL, ..)`: back to the background.
    fn revert(&mut self, om: &mut OProfile) {
        om.set_rfv(self.revert_rfv);
        self.reverted = true;
    }
}

impl DomainDef {
    /// Swaps the full Forward and Backward matrices that envelope rescoring uses with `fwd`
    /// and `bck`, so a caller can keep them from one workspace to the next. Their contents
    /// don't matter: every call writes the cells it reads.
    pub fn swap_matrices(&mut self, fwd: &mut FMatrix, bck: &mut FMatrix) {
        std::mem::swap(&mut self.fwd, fwd);
        std::mem::swap(&mut self.bck, bck);
    }

    /// The length of a window's longest region (0 if none): every envelope and region
    /// Forward of its domain definition fits in that many rows plus one.
    pub fn longest_region(r: &LongRegions) -> usize {
        r.regions
            .iter()
            .map(|&(i, j, _)| j + 1 - i)
            .max()
            .unwrap_or(0)
    }

    /// Swaps the matrices of envelopes rescored together with `envm`, as
    /// [`swap_matrices`](Self::swap_matrices) does the full ones.
    pub fn swap_envm(&mut self, envm: &mut Vec<(FMatrix, FMatrix)>) {
        std::mem::swap(&mut self.envm, envm);
    }

    /// `p7_domaindef_ByPosteriorHeuristics` with `long_target`: `dsq` is the window
    /// (unpadded), `oxf` and `oxb` its Forward and Backward parser matrices. `rp` is `None`
    /// with `--nonull2` (no reparameterisation). `om` is left in the mode and length it came
    /// in, but its Forward emissions may have moved to `rp.revert_rfv`.
    ///
    /// The envelopes are found first ([`plan_long`](Self::plan_long)), then rescored
    /// together ([`rescore_long_batch`](Self::rescore_long_batch)), then entered in order
    /// ([`finish_long`](Self::finish_long)); the pipeline does the same over several windows.
    pub fn by_posterior_heuristics_long(
        &mut self,
        dsq: &[u8],
        om: &mut OProfile,
        oxf: &FMatrix,
        oxb: &FMatrix,
        mut rp: Option<&mut Reparam>,
    ) -> Result<(), DpRange> {
        let plan = self.plan_long(dsq, om, oxf, oxb, rp.as_deref_mut())?;
        let mut plans = [(dsq, plan)];
        self.rescore_long_batch(om, rp.as_deref(), &mut plans);
        let [(_, plan)] = plans;
        self.finish_long(plan);
        Ok(())
    }

    /// The regions and envelopes of `by_posterior_heuristics_long`, without rescoring them:
    /// [`regions_long`](Self::regions_long) then [`plan_long_batch`](Self::plan_long_batch)
    /// for one window.
    pub fn plan_long(
        &mut self,
        dsq: &[u8],
        om: &mut OProfile,
        oxf: &FMatrix,
        oxb: &FMatrix,
        rp: Option<&mut Reparam>,
    ) -> Result<LongPlan, DpRange> {
        let regions = self.regions_long(dsq, om, oxf, oxb)?;
        let [plan] = self
            .plan_long_batch(om, rp, &[(dsq, regions)])
            .try_into()
            .unwrap();
        Ok(plan)
    }

    /// The regions of a window (`om` at its length) from its parser matrices, and whether
    /// each needs clustering.
    pub fn regions_long(
        &mut self,
        dsq: &[u8],
        om: &OProfile,
        oxf: &FMatrix,
        oxb: &FMatrix,
    ) -> Result<LongRegions, DpRange> {
        let l = dsq.len();
        domain_decoding(om, oxf, oxb, &mut self.btot, &mut self.etot, &mut self.mocc)?;
        let mut out = LongRegions {
            nexpected: self.btot[l],
            len: om.l,
            regions: Vec::new(),
        };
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
                out.regions.push((i0, j, self.is_multidomain_region(i0, j)));
                i = None;
                triggered = false;
            }
        }
        Ok(out)
    }

    /// The envelopes of several windows' regions (each with the window's residues): each
    /// multi-domain region's full Forward and stochastic traces run here, with the emissions
    /// the one-at-a-time order gives them (`rp.revert_rfv` once an envelope has been
    /// rescored, which every envelope before the region has been). Where that can't change
    /// the emissions (no `rp`, or it reverts to what `om` holds) the regions' Forwards run
    /// several at a time. `om` is left as that order leaves it: in the mode and length it came
    /// in, holding `rp.revert_rfv` if there was an envelope.
    pub fn plan_long_batch(
        &mut self,
        om: &mut OProfile,
        mut rp: Option<&mut Reparam>,
        wins: &[(&[u8], LongRegions)],
    ) -> Vec<LongPlan> {
        let (save_l, save_mode) = (om.l, om.mode);
        let fixed = rp.as_deref().is_none_or(|r| {
            r.reverted
                || om
                    .rfv
                    .iter()
                    .zip(r.revert_rfv)
                    .all(|(a, b)| a.to_bits() == b.to_bits())
        });
        let mut plans: Vec<LongPlan> = wins
            .iter()
            .map(|(_, r)| LongPlan {
                nexpected: r.nexpected,
                ..LongPlan::default()
            })
            .collect();
        // the multi-domain regions, by window
        let multi: Vec<(usize, usize, usize)> = wins
            .iter()
            .enumerate()
            .flat_map(|(w, (_, r))| {
                r.regions
                    .iter()
                    .filter(|x| x.2)
                    .map(move |&(i, j, _)| (w, i, j))
            })
            .collect();
        let mut clusters: Vec<Vec<(usize, usize)>> = Vec::with_capacity(multi.len());
        let mut seen = false; // an envelope before this region (in these windows)
        let mut k = 0;
        for (w, (_, r)) in wins.iter().enumerate() {
            let plan = &mut plans[w];
            for &(i0, j, is_multi) in &r.regions {
                plan.nregions += 1;
                if !is_multi {
                    plan.envs.push(LongEnv {
                        i: i0,
                        j,
                        multi: false,
                        first: false,
                        dom: None,
                    });
                    seen = true;
                    continue;
                }
                plan.nclustered += 1;
                if k == clusters.len() {
                    if seen
                        && let Some(r) = rp.as_deref_mut()
                        && !r.reverted
                    {
                        r.revert(om);
                    }
                    // the next regions' Forwards (only this one while the emissions may move)
                    let n = if fixed { multi.len() - k } else { 1 };
                    let todo: Vec<(&[u8], usize, usize, usize)> = multi[k..k + n]
                        .iter()
                        .map(|&(w, i, j)| (wins[w].0, wins[w].1.len, i, j))
                        .collect();
                    clusters.extend(self.region_ensembles(om, &todo));
                }
                for (d, &(i2, j2)) in clusters[k].iter().enumerate() {
                    plan.envs.push(LongEnv {
                        i: i2,
                        j: j2,
                        multi: true,
                        first: d == 0,
                        dom: None,
                    });
                    seen = true;
                }
                k += 1;
            }
        }
        if seen
            && let Some(r) = rp
            && !r.reverted
        {
            r.revert(om);
        }
        match save_mode {
            Mode::Local | Mode::Glocal => om.reconfig_multihit(save_l),
            Mode::UniLocal | Mode::UniGlocal => om.reconfig_unihit(save_l),
        }
        plans
    }

    /// The clusters (envelopes) of regions `(window, window length, i, j)`, in order: each
    /// region's full Forward (multihit, at its window's length; several at a time where
    /// their matrices fit) and its stochastic trace ensemble.
    fn region_ensembles(
        &mut self,
        om: &mut OProfile,
        regs: &[(&[u8], usize, usize, usize)],
    ) -> Vec<Vec<(usize, usize)>> {
        let nq = nqf(om.m);
        let cells = |&(_, _, i, j): &(&[u8], usize, usize, usize)| (j - i + 2) * nq;
        let mut out = Vec::with_capacity(regs.len());
        let mut k = 0;
        while k < regs.len() {
            let (mut end, mut n) = (k + 1, cells(&regs[k]));
            while end < regs.len() && end - k < LONG_ENVS && n + cells(&regs[end]) <= LONG_CELLS {
                n += cells(&regs[end]);
                end += 1;
            }
            let batch = &regs[k..end];
            k = end;
            let mut mats = if batch.len() == 1 {
                vec![(std::mem::take(&mut self.fwd), FMatrix::new())]
            } else {
                let mut m = std::mem::take(&mut self.envm);
                if m.len() < batch.len() {
                    m.resize_with(batch.len(), Default::default);
                }
                m
            };
            let xfs: Vec<Xf> = batch
                .iter()
                .map(|&(_, len, _, _)| {
                    om.reconfig_multihit(len);
                    om.xf
                })
                .collect();
            // (HMMER ignores these Forwards' status)
            let mut fj: Vec<FwdJob> = batch
                .iter()
                .zip(mats.iter_mut())
                .zip(&xfs)
                .map(|((&(dsq, _, i, j), (f, _)), &xf)| FwdJob {
                    dsq: &dsq[i - 1..j],
                    xf,
                    rf: None,
                    mx: f,
                    sc: Ok(0.0),
                })
                .collect();
            forward_batch(om, &mut fj, true);
            drop(fj);
            for (&(dsq, len, i, j), (f, _)) in batch.iter().zip(&mats) {
                om.reconfig_multihit(len);
                // (null2 comes from the envelopes' rescoring, so the region's isn't needed)
                let nc = self.region_trace_ensemble(om, f, dsq, i, j, false);
                out.push(
                    self.sp.sigc[..nc]
                        .iter()
                        .map(|c| (c.i as usize, c.j as usize))
                        .collect(),
                );
                self.sp.reuse();
                self.tr.reuse();
            }
            if batch.len() == 1 {
                self.fwd = mats.pop().unwrap().0;
            } else {
                keep_envm(&mut self.envm, mats);
            }
        }
        out
    }

    /// `rescore_isolated_domain` with `long_target` on every envelope of `plans` (each with
    /// its window's residues), their Forward and Backward several at a time: each envelope
    /// gets its domain, or none if decoding overflowed. `om` must hold the emissions a revert
    /// installs (`rp.revert_rfv`), as [`plan_long`](Self::plan_long) leaves it, and is left
    /// in the mode and length it came in.
    ///
    /// Each envelope is scored as HMMER scores it one at a time: Forward, Backward, decoding
    /// and an optimal accuracy alignment with the emissions reparameterised to its own
    /// composition (unless `rp` is `None`), at its own length; again on the envelope trimmed
    /// to 20 residues around that alignment if it reaches further; and, for the bias
    /// correction, Forward with the reverted emissions. None of these depends on another
    /// envelope's.
    pub fn rescore_long_batch(
        &mut self,
        om: &mut OProfile,
        rp: Option<&Reparam>,
        plans: &mut [(&[u8], LongPlan)],
    ) {
        const MAX_ENV_EXTRA: i64 = 20;
        let (save_l, save_mode) = (om.l, om.mode);
        om.reconfig_unihit(save_l);
        let all: Vec<(usize, usize)> = plans
            .iter()
            .enumerate()
            .flat_map(|(p, (_, plan))| (0..plan.envs.len()).map(move |e| (p, e)))
            .collect();
        // the envelopes as found
        let jobs: Vec<(&[u8], usize, usize)> = all
            .iter()
            .map(|&(p, e)| (plans[p].0, plans[p].1.envs[e].i, plans[p].1.envs[e].j))
            .collect();
        let first = self.align_envelopes(om, rp, &jobs);
        // those that reach far beyond their alignment, trimmed
        let mut fin: Vec<Option<(usize, usize, Aligned)>> = Vec::with_capacity(all.len());
        let mut again = Vec::new();
        for (k, a) in first.into_iter().enumerate() {
            let (dsq, mut i, mut j) = jobs[k];
            fin.push(a.map(|a| {
                let (sqfrom, sqto) = (a.sqfrom as i64, a.sqto as i64);
                if (i as i64) < sqfrom - MAX_ENV_EXTRA || j as i64 > sqto + MAX_ENV_EXTRA {
                    i = (i as i64).max(sqfrom - MAX_ENV_EXTRA) as usize;
                    j = (j as i64).min(sqto + MAX_ENV_EXTRA) as usize;
                    again.push((k, (dsq, i, j)));
                }
                (i, j, a)
            }));
        }
        let trimmed: Vec<_> = again.iter().map(|&(_, job)| job).collect();
        let second = self.align_envelopes(om, rp, &trimmed);
        for (&(k, (_, i, j)), a) in again.iter().zip(second) {
            fin[k] = a.map(|a| (i, j, a));
        }
        // the bias correction: Forward without the reparameterisation
        let corr: Vec<Option<f32>> = match rp {
            None => vec![None; all.len()],
            Some(_) => {
                let jobs: Vec<Option<(&[u8], usize, usize)>> = fin
                    .iter()
                    .zip(&jobs)
                    .map(|(f, &(dsq, _, _))| f.as_ref().map(|&(i, j, _)| (dsq, i, j)))
                    .collect();
                self.envelope_scores(om, &jobs)
            }
        };
        for (k, &(p, e)) in all.iter().enumerate() {
            let Some((i, j, a)) = fin[k].take() else {
                continue;
            };
            let mut envsc = a.envsc;
            let domcorrection = corr[k].unwrap_or(envsc);
            if domcorrection < envsc {
                envsc = domcorrection;
            }
            plans[p].1.envs[e].dom = Some(Domain {
                ienv: i,
                jenv: j,
                iali: a.sqfrom,
                jali: a.sqto,
                hmmfrom: a.hmmfrom,
                hmmto: a.hmmto,
                envsc,
                domcorrection: ftz(domcorrection - envsc),
                dombias: 0.0,
                oasc: a.oasc,
                bitscore: 0.0,
                lnp: 0.0,
                is_reported: false,
                is_included: false,
                tr: Trace::new(false),
            });
        }
        match save_mode {
            Mode::Local | Mode::Glocal => om.reconfig_multihit(save_l),
            Mode::UniLocal | Mode::UniGlocal => om.reconfig_unihit(save_l),
        }
    }

    /// Enters a plan's results as `by_posterior_heuristics_long` leaves them: the counts, and
    /// the domains in envelope order (overlaps counted within each multi-domain region,
    /// against the last envelope of it that gave a domain).
    pub fn finish_long(&mut self, plan: LongPlan) {
        self.dcl.clear();
        self.nexpected = plan.nexpected;
        self.nregions = plan.nregions;
        self.nclustered = plan.nclustered;
        self.noverlaps = 0;
        self.nenvelopes = 0;
        let mut last_j2 = 0;
        for e in plan.envs {
            self.nenvelopes += 1;
            if e.multi {
                if e.first {
                    last_j2 = 0;
                }
                if e.i <= last_j2 {
                    self.noverlaps += 1;
                }
                if e.dom.is_some() {
                    last_j2 = e.j;
                }
            }
            if let Some(d) = e.dom {
                self.dcl.push(d);
            }
        }
    }

    /// Forward, Backward, decoding and an optimal accuracy alignment of each envelope
    /// `(window, i, j)` at its own length, with emissions reparameterised to its composition
    /// if `rp` is given (else `om`'s), several at a time where their matrices fit: None where
    /// decoding overflowed. `om` is unihit; its length moves.
    fn align_envelopes(
        &mut self,
        om: &mut OProfile,
        rp: Option<&Reparam>,
        jobs: &[(&[u8], usize, usize)],
    ) -> Vec<Option<Aligned>> {
        let nq = nqf(om.m);
        let cells = |&(_, i, j): &(&[u8], usize, usize)| (j - i + 2) * nq;
        let xf = |om: &mut OProfile, len: usize| -> Xf {
            om.reconfig_rest_length(len);
            om.xf
        };
        let mut out = Vec::with_capacity(jobs.len());
        let mut k = 0;
        while k < jobs.len() {
            let (mut end, mut n) = (k + 1, cells(&jobs[k]));
            while end < jobs.len() && end - k < LONG_ENVS && n + cells(&jobs[end]) <= LONG_CELLS {
                n += cells(&jobs[end]);
                end += 1;
            }
            let batch = &jobs[k..end];
            k = end;
            let rfs: Vec<Option<Vec<F4>>> = batch
                .iter()
                .map(|&(dsq, i, j)| rp.map(|r| r.rf4(om.m, dsq, i, j - i + 1)))
                .collect();
            let xfs: Vec<Xf> = batch.iter().map(|&(_, i, j)| xf(om, j - i + 1)).collect();
            if batch.len() == 1 {
                let (dsq, i, j) = batch[0];
                let rf = rfs[0].as_deref().unwrap_or(&om.rf4);
                let sub = &dsq[i - 1..j];
                let (mut fwd, mut bck) =
                    (std::mem::take(&mut self.fwd), std::mem::take(&mut self.bck));
                let Ok(envsc) = forward_with(om, rf, &xfs[0], sub, &mut fwd, true) else {
                    panic!("Forward failed on envelope {i}..{j} (HMMER aborts here)");
                };
                if backward_with(om, rf, &xfs[0], sub, &fwd, &mut bck, true).is_err() {
                    panic!("Backward failed on envelope {i}..{j} (HMMER aborts here)");
                }
                om.reconfig_rest_length(j - i + 1);
                out.push(self.aligned(om, i, envsc, &mut fwd, &mut bck));
                (self.fwd, self.bck) = (fwd, bck);
                continue;
            }
            let mut mats = std::mem::take(&mut self.envm);
            if mats.len() < batch.len() {
                mats.resize_with(batch.len(), Default::default);
            }
            let mut fj: Vec<FwdJob> = batch
                .iter()
                .zip(mats.iter_mut())
                .zip(rfs.iter().zip(&xfs))
                .map(|((&(dsq, i, j), (f, _)), (rf, &xf))| FwdJob {
                    dsq: &dsq[i - 1..j],
                    xf,
                    rf: rf.as_deref(),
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
                .zip(rfs.iter().zip(&xfs))
                .map(|((&(dsq, i, j), (f, b)), (rf, &xf))| BckJob {
                    dsq: &dsq[i - 1..j],
                    xf,
                    rf: rf.as_deref(),
                    fwd: &*f,
                    bck: b,
                    sc: Ok(0.0),
                })
                .collect();
            backward_batch(om, &mut bj, true);
            let bsc: Vec<_> = bj.iter().map(|jb| jb.sc).collect();
            drop(bj);
            for (&(_, i, j), ((f, b), (fs, bs))) in
                batch.iter().zip(mats.iter_mut().zip(fsc.iter().zip(&bsc)))
            {
                let Ok(envsc) = *fs else {
                    panic!("Forward failed on envelope {i}..{j} (HMMER aborts here)");
                };
                if bs.is_err() {
                    panic!("Backward failed on envelope {i}..{j} (HMMER aborts here)");
                }
                om.reconfig_rest_length(j - i + 1);
                out.push(self.aligned(om, i, envsc, f, b));
            }
            keep_envm(&mut self.envm, mats);
        }
        out
    }

    /// Decoding and the optimal accuracy alignment of an envelope starting at residue `i` of
    /// its window, from its full Forward (`fwd`, score `envsc`) and Backward (`bck`); `om` at
    /// the envelope's length. None if decoding overflowed.
    fn aligned(
        &mut self,
        om: &OProfile,
        i: usize,
        envsc: f32,
        fwd: &mut FMatrix,
        bck: &mut FMatrix,
    ) -> Option<Aligned> {
        self.tr.reuse();
        let Ok(oasc) = decoding_optacc(om, fwd, bck) else {
            return None;
        };
        oa_trace(om, bck, fwd, &mut self.tr);
        for v in self.tr.i.iter_mut() {
            if *v > 0 {
                *v += i as i32 - 1;
            }
        }
        let (sqfrom, sqto, hmmfrom, hmmto) = self.trace_span();
        self.tr.reuse();
        Some(Aligned {
            envsc,
            oasc,
            sqfrom,
            sqto,
            hmmfrom,
            hmmto,
        })
    }

    /// Forward scores (`om`'s emissions, each envelope at its own length) of the envelopes
    /// given, several at a time.
    fn envelope_scores(
        &mut self,
        om: &mut OProfile,
        jobs: &[Option<(&[u8], usize, usize)>],
    ) -> Vec<Option<f32>> {
        let live: Vec<(usize, &[u8], Xf)> = jobs
            .iter()
            .enumerate()
            .filter_map(|(k, job)| {
                let &(dsq, i, j) = job.as_ref()?;
                om.reconfig_rest_length(j - i + 1);
                Some((k, &dsq[i - 1..j], om.xf))
            })
            .collect();
        let mut mats = std::mem::take(&mut self.envm);
        if mats.len() < live.len().min(LONG_ENVS * 4) {
            mats.resize_with(live.len().min(LONG_ENVS * 4), Default::default);
        }
        let mut out = vec![None; jobs.len()];
        for chunk in live.chunks(mats.len().max(1)) {
            let mut fj: Vec<FwdJob> = chunk
                .iter()
                .zip(mats.iter_mut())
                .map(|(&(_, dsq, xf), (f, _))| FwdJob {
                    dsq,
                    xf,
                    rf: None,
                    mx: f,
                    sc: Ok(0.0),
                })
                .collect();
            forward_batch(om, &mut fj, false);
            for (&(k, dsq, _), jb) in chunk.iter().zip(&fj) {
                let Ok(sc) = jb.sc else {
                    panic!(
                        "Forward failed on an envelope of {} residues (HMMER aborts here)",
                        dsq.len()
                    );
                };
                out[k] = Some(sc);
            }
        }
        keep_envm(&mut self.envm, mats);
        out
    }

    /// The aligned span of the current trace: (sqfrom, sqto, hmmfrom, hmmto).
    fn trace_span(&self) -> (usize, usize, usize, usize) {
        let (z1, z2) = self
            .tr
            .first_domain_span()
            .expect("domain trace without an M state");
        let tr = &self.tr;
        (
            tr.i[z1] as usize,
            tr.i[z2] as usize,
            tr.k[z1] as usize,
            tr.k[z2] as usize,
        )
    }
}

/// Envelopes per batch, and DP cells ((L+1) * Q) per batch, for nhmmer's rescoring: larger
/// than hmmsearch's, as nhmmer's envelopes are longer (a full batch's matrices are 96 MB).
const LONG_ENVS: usize = 6;
const LONG_CELLS: usize = 1 << 20;

/// Puts the batch matrices back, unless together they have grown past what a few batches
/// need (each keeps the longest envelope it has held).
fn keep_envm(envm: &mut Vec<(FMatrix, FMatrix)>, mats: Vec<(FMatrix, FMatrix)>) {
    let held: usize = mats.iter().map(|(f, b)| f.dp.len() + b.dp.len()).sum();
    *envm = if held > 8 * LONG_CELLS {
        Vec::new()
    } else {
        mats
    };
}

/// An envelope's alignment: its Forward score, optimal accuracy score and the aligned span
/// (residues numbered in the window).
struct Aligned {
    envsc: f32,
    oasc: f32,
    sqfrom: usize,
    sqto: usize,
    hmmfrom: usize,
    hmmto: usize,
}

/// One envelope of a [`LongPlan`]: its residues in the window, whether it came from a
/// multi-domain region (and is that region's first), and once rescored, its domain.
#[derive(Clone, Debug)]
#[doc(hidden)]
pub struct LongEnv {
    i: usize,
    j: usize,
    multi: bool,
    first: bool,
    dom: Option<Domain>,
}

/// A window's regions ([`DomainDef::regions_long`]): residues i..j and whether each needs
/// clustering, with the expected number of domains and the window's length (`om.l`).
#[derive(Clone, Debug, Default)]
// public for pipeline::longtarget's window scoring; not API
#[doc(hidden)]
pub struct LongRegions {
    nexpected: f32,
    len: usize,
    regions: Vec<(usize, usize, bool)>,
}

/// One window's domain definition between finding its envelopes
/// ([`DomainDef::plan_long`]) and entering their domains ([`DomainDef::finish_long`]).
#[derive(Clone, Debug, Default)]
// public for pipeline::longtarget's window scoring; not API
#[doc(hidden)]
pub struct LongPlan {
    nexpected: f32,
    nregions: usize,
    nclustered: usize,
    envs: Vec<LongEnv>,
}

impl LongPlan {
    /// How many envelopes it has.
    pub fn len(&self) -> usize {
        self.envs.len()
    }

    /// Whether it has none.
    pub fn is_empty(&self) -> bool {
        self.envs.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::testrand::Rand;

    /// `update_fwd_emissions` as first written: the degenerate codes' products and
    /// frequency sums formed for each code, and every quad through expf.
    fn update_fwd_emissions_ref(
        m: usize,
        abc: Alphabet,
        fwd_em: &[f32],
        bgf: &[f32],
        mm: Option<&[u8]>,
    ) -> Vec<f32> {
        let (k, kp) = (abc.k(), abc.kp());
        let nq = nqf(m);
        let mut all = vec![f32::NEG_INFINITY; (4 * nq + 1) * kp];
        for node in 1..=m {
            let sc = &mut all[node * kp..(node + 1) * kp];
            let masked = mm.is_some_and(|mm| mm[node] == b'm');
            for x in 0..k {
                sc[x] = if masked {
                    0.0
                } else {
                    to_f32(log(fwd_em[node * kp + x] as f64 / bgf[x] as f64))
                };
            }
            for x in k + 1..=kp - 3 {
                let mask = abc.degeneracy(x as u8);
                let (mut result, mut denom) = (0.0f32, 0.0f32);
                for y in 0..k {
                    if mask & (1 << y) != 0 {
                        result = ftz(result + ftz(sc[y] * bgf[y]));
                        denom = ftz(denom + bgf[y]);
                    }
                }
                sc[x] = ftz(result / denom);
            }
        }
        let mut rfv = vec![0.0f32; kp * nq * 4];
        for q in 0..nq {
            let lane = |z: usize, x: usize| all[(q + 1 + z * nq) * kp + x];
            for x in 0..kp {
                let e = sse_expf4([lane(0, x), lane(1, x), lane(2, x), lane(3, x)]);
                rfv[(x * nq + q) * 4..][..4].copy_from_slice(&e);
            }
        }
        rfv
    }

    /// The emissions rebuilt with the products shared between degenerate codes, and the
    /// all -inf quads left at +0, are the first version's bits: DNA, RNA and amino acids,
    /// model sizes around the segment boundaries, masked nodes, zero emission probabilities
    /// and backgrounds with a zero frequency.
    #[test]
    fn rebuilt_emissions_match_the_first_version() {
        let bits = |v: &[f32]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(
            bits(&sse_expf4([f32::NEG_INFINITY; 4])),
            bits(&[0.0f32; 4]),
            "expf(-inf) is +0"
        );
        let mut rng = Rand(0xfeed);
        let mut unif = || (rng.next() >> 40) as f32 / (1u64 << 24) as f32;
        let mut n = 0;
        for abc in [Alphabet::Dna, Alphabet::Rna, Alphabet::Amino] {
            let (k, kp) = (abc.k(), abc.kp());
            for m in [1, 2, 3, 4, 5, 7, 8, 9, 31, 33, 123, 200, 317] {
                for case in 0..6 {
                    let mut fwd_em = vec![0.0f32; (m + 1) * kp];
                    for node in 1..=m {
                        let row = &mut fwd_em[node * kp..node * kp + k];
                        for v in row.iter_mut() {
                            *v = if case == 3 && unif() < 0.2 {
                                0.0
                            } else {
                                unif()
                            };
                        }
                        let s: f32 = row.iter().sum();
                        if s > 0.0 {
                            row.iter_mut().for_each(|v| *v /= s);
                        }
                    }
                    let mut bgf: Vec<f32> = (0..k).map(|_| 0.05 + unif()).collect();
                    if case == 4 {
                        bgf[k / 2] = 0.0;
                    }
                    let s: f32 = bgf.iter().sum();
                    bgf.iter_mut().for_each(|v| *v /= s);
                    let mm: Option<Vec<u8>> = (case == 5).then(|| {
                        (0..=m)
                            .map(|z| if z > 0 && z % 3 == 0 { b'm' } else { b'-' })
                            .collect()
                    });
                    let want = update_fwd_emissions_ref(m, abc, &fwd_em, &bgf, mm.as_deref());
                    let got = update_fwd_emissions(m, abc, &fwd_em, &bgf, mm.as_deref());
                    assert_eq!(bits(&want), bits(&got), "{abc:?} M={m} case {case}");
                    n += 1;
                }
            }
        }
        assert_eq!(n, 3 * 13 * 6);
    }
}
