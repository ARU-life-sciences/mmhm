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
use crate::dp::decoding::{decoding, domain_decoding};
use crate::dp::fwdback::{DpRange, FMatrix, backward, forward};
use crate::dp::optacc::{oa_trace, optimal_accuracy};
use crate::float::{ftz, log, to_f32};
use crate::oprofile::{OProfile, nqf, sse_expf4};
use crate::profile::Mode;
use crate::trace::Trace;

/// The emission probabilities HMMER captures from a profile's Forward match odds
/// (`p7_oprofile_GetFwdEmissionArray`): `[k * Kp + x] = rfv(k, x) * f[x]` for nodes 1..=M and
/// canonical residues (the only entries anything reads).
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
pub fn update_fwd_emissions(
    m: usize,
    abc: Alphabet,
    fwd_em: &[f32],
    bgf: &[f32],
    mm: Option<&[u8]>,
) -> Vec<f32> {
    let (k, kp) = (abc.k(), abc.kp());
    let nq = nqf(m);
    // scores by node (padding nodes past M: -inf, so expf gives 0), then expf four nodes at a
    // time in their striped order, as HMMER does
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
pub struct Reparam<'a> {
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
    fn apply(&self, om: &mut OProfile, dsq: &[u8], start: usize, len: usize) {
        let smooth = to_f32(25.0 / (dsq.len().clamp(50, 100) as f64));
        let ct = composition(self.abc, &dsq[start - 1..start - 1 + len]);
        let f: Vec<f32> = (0..self.abc.k())
            .map(|x| {
                to_f32(ftz(smooth * self.bgf[x]) as f64 + (1.0 - smooth as f64) * ct[x] as f64)
            })
            .collect();
        let rfv = update_fwd_emissions(om.m, self.abc, self.fwd_em, &f, self.mm);
        om.set_rfv(&rfv);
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

    /// `p7_domaindef_ByPosteriorHeuristics` with `long_target`: `dsq` is the window
    /// (unpadded), `oxf` and `oxb` its Forward and Backward parser matrices. `rp` is `None`
    /// with `--nonull2` (no reparameterisation). `om` is left in the mode and length it came
    /// in, but its Forward emissions may have moved to `rp.revert_rfv`.
    pub fn by_posterior_heuristics_long(
        &mut self,
        dsq: &[u8],
        om: &mut OProfile,
        oxf: &FMatrix,
        oxb: &FMatrix,
        mut rp: Option<&mut Reparam>,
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
                        if self.rescore_long(om, dsq, i2, j2, rp.as_deref_mut()) {
                            last_j2 = j2;
                        }
                    }
                    self.sp.reuse();
                    self.tr.reuse();
                } else {
                    self.nenvelopes += 1;
                    self.rescore_long(om, dsq, i0, j, rp.as_deref_mut());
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

    /// Forward, Backward, decoding and an optimal accuracy alignment of envelope i..j; the
    /// trace's residues are numbered in the window. False if decoding overflowed.
    fn envelope_alignment(
        &mut self,
        om: &OProfile,
        dsq: &[u8],
        i: usize,
        j: usize,
    ) -> Option<(f32, f32)> {
        let sub = &dsq[i - 1..j];
        let envsc = match forward(om, sub, &mut self.fwd, true) {
            Ok(s) => s,
            Err(_) => panic!("Forward failed on envelope {i}..{j} (HMMER aborts here)"),
        };
        if backward(om, sub, &self.fwd, &mut self.bck, true).is_err() {
            panic!("Backward failed on envelope {i}..{j} (HMMER aborts here)");
        }
        if decoding(om, &self.fwd, &mut self.bck).is_err() {
            return None;
        }
        let oasc = optimal_accuracy(om, &self.bck, &mut self.fwd);
        self.tr.reuse();
        oa_trace(om, &self.bck, &self.fwd, &mut self.tr);
        for v in self.tr.i.iter_mut() {
            if *v > 0 {
                *v += i as i32 - 1;
            }
        }
        Some((envsc, oasc))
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

    /// `rescore_isolated_domain` with `long_target`; true if a domain was added.
    fn rescore_long(
        &mut self,
        om: &mut OProfile,
        dsq: &[u8],
        mut i: usize,
        mut j: usize,
        mut rp: Option<&mut Reparam>,
    ) -> bool {
        const MAX_ENV_EXTRA: i64 = 20;
        let orig_l = om.l;
        om.reconfig_rest_length(j - i + 1);
        if let Some(r) = rp.as_deref() {
            r.apply(om, dsq, i, j - i + 1);
        }
        let Some((mut envsc, mut oasc)) = self.envelope_alignment(om, dsq, i, j) else {
            // numeric overflow: repetitive garbage. (HMMER leaves the model's length here.)
            if let Some(r) = rp.as_deref_mut() {
                r.revert(om);
            }
            self.tr.reuse();
            return false;
        };
        let (mut sqfrom, mut sqto, mut hmmfrom, mut hmmto) = self.trace_span();

        // trim an envelope that reaches far beyond its alignment, and score it again
        if (i as i64) < sqfrom as i64 - MAX_ENV_EXTRA || j as i64 > sqto as i64 + MAX_ENV_EXTRA {
            i = (i as i64).max(sqfrom as i64 - MAX_ENV_EXTRA) as usize;
            j = (j as i64).min(sqto as i64 + MAX_ENV_EXTRA) as usize;
            om.reconfig_rest_length(j - i + 1);
            if let Some(r) = rp.as_deref_mut() {
                r.revert(om);
                r.apply(om, dsq, i, j - i + 1);
            }
            let Some((e, o)) = self.envelope_alignment(om, dsq, i, j) else {
                if let Some(r) = rp.as_deref_mut() {
                    r.revert(om);
                }
                self.tr.reuse();
                return false;
            };
            (envsc, oasc) = (e, o);
            (sqfrom, sqto, hmmfrom, hmmto) = self.trace_span();
        }

        // the bias correction: what the score would have been without reparameterisation
        let mut domcorrection = envsc;
        if let Some(r) = rp {
            r.revert(om);
            domcorrection = match forward(om, &dsq[i - 1..j], &mut self.fwd, true) {
                Ok(s) => s,
                Err(_) => panic!("Forward failed on envelope {i}..{j} (HMMER aborts here)"),
            };
        }
        om.reconfig_rest_length(orig_l);
        if domcorrection < envsc {
            envsc = domcorrection;
        }
        self.tr.reuse();
        self.dcl.push(Domain {
            ienv: i,
            jenv: j,
            iali: sqfrom,
            jali: sqto,
            hmmfrom,
            hmmto,
            envsc,
            domcorrection: ftz(domcorrection - envsc),
            dombias: 0.0,
            oasc,
            bitscore: 0.0,
            lnp: 0.0,
            is_reported: false,
            is_included: false,
            tr: Trace::new(false),
        });
        true
    }
}
