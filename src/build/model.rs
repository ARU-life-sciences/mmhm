//! Model construction from an alignment, as HMMER 3.4's `p7_Builder` does it before
//! calibration: relative weights (`esl_msaweight.c`), fragment marking, the consensus columns
//! (`build.c`), counts collected from faux traces (`p7_trace.c`), the effective sequence number
//! (`eweight.c`), parameter estimation with Dirichlet priors (`p7_prior.c`), composition and
//! consensus (`p7_hmm.c`) and nhmmer's window length (`p7_Builder_MaxLength`).
//!
//! Every float/double conversion and every order of summation follows the C code, so that the
//! probabilities are bit-identical and the calibration that simulates from them agrees.
//!
//! [`Builder::build`](super::Builder::build) runs these steps in order; they are public for
//! callers who need one of them alone, such as [`pb_weights`] for position-based weights or
//! [`set_consensus`] for a model read without a consensus line. In order: [`validate`],
//! [`pb_weights`], [`fast_matassign`] or [`hand_matassign`], [`matassign2hmm`],
//! [`effective_seqnumber`], [`parameter_estimation`], [`set_composition`],
//! [`set_consensus`] and, for DNA and RNA, [`max_length`].
//!
//! # Examples
//!
//! Position-based weights: the third sequence, unlike the other two, gets the largest weight.
//!
//! ```
//! use mmhm::Alphabet;
//! use mmhm::build::{model, msa::MsaFile};
//!
//! let afa = b">a\nACGTACGT\n>b\nACGTACGA\n>c\nTTTTACGT\n".to_vec();
//! let mut msa = MsaFile::from_bytes(afa, None, None, Some(Alphabet::Dna))
//!     .unwrap()
//!     .read()
//!     .unwrap()
//!     .unwrap();
//! model::pb_weights(&mut msa, false).unwrap();
//! assert!((msa.wgt.iter().sum::<f64>() - 3.0).abs() < 1e-12); // they sum to nseq
//! assert!(msa.wgt[2] > msa.wgt[0]);
//! ```
#![allow(clippy::needless_range_loop)] // HMMER's loops over parallel arrays, kept as written

use super::msa::Msa;
use super::prior::Prior;
use super::vec::{fargmax, fnorm, frel_entropy, fscale, fsum, log};
use crate::alphabet::Alphabet;
use crate::bg::Bg;
use crate::float::ftz64;
use crate::hmm::{Cutoffs, Format, Hmm, tr};

// eslCONST_LOG2R: the same double as std's
const LOG2R: f64 = std::f64::consts::LOG2_E;

/// Relative weighting schemes: hmmbuild's `--wpb`, `--wnone` and `--wgiven`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Weighting {
    /// `--wpb` (the default): Henikoff position-based weights ([`pb_weights`]), summing to
    /// the number of sequences.
    Pb,
    /// `--wnone`: every sequence weighs 1.
    None,
    /// `--wgiven`: the weights as read ([`Msa::wgt`]): the file's `#=GS WT` lines, or 1 for
    /// every sequence if it has none.
    Given,
}

/// Effective sequence number schemes: hmmbuild's `--eent`, `--enone` and `--eset`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Effn {
    /// `--eent` (the default, `p7_EntropyWeight`): the effective sequence number is lowered
    /// until the mean relative entropy per match position reaches the target (see
    /// [`effective_seqnumber`]); it stays the number of sequences if the model is already at
    /// or below it.
    Entropy,
    /// `--enone`: the effective sequence number is the number of sequences.
    None,
    /// `--eset X`: the effective sequence number is `X`.
    Set(f64),
}

/// `validate_msa`: missing data (`~`) is allowed only at the ends of a sequence.
///
/// # Errors
///
/// hmmbuild's message naming the alignment and the first sequence with missing data between
/// residues.
pub fn validate(msa: &Msa) -> Result<(), String> {
    let missing = msa.abc.missing();
    for (i, s) in msa.ax.iter().enumerate() {
        let mut apos = 1;
        while apos <= msa.alen && s[apos] == missing {
            apos += 1;
        }
        while apos <= msa.alen && s[apos] != missing {
            apos += 1;
        }
        while apos <= msa.alen && s[apos] == missing {
            apos += 1;
        }
        if apos != msa.alen + 1 {
            return Err(format!(
                "msa {}; sequence {}\nhas missing data chars (~) other than at fragment edges",
                msa.name.as_deref().unwrap_or("(null)"),
                msa.sqname[i]
            ));
        }
    }
    Ok(())
}

/// `esl_msaweight_PB_adv` with hmmbuild's configuration (Easel's defaults, RF consensus
/// columns only with `--hand`). Alignments of more than 50,000 sequences, where Easel picks
/// the consensus columns from a random sample, are refused.
///
/// Sets [`Msa::wgt`]: Henikoff position-based weights over the consensus columns,
/// normalised to sum to the number of sequences. With `use_rf` and an RF line, the consensus
/// columns are those RF marks; otherwise the columns where fewer than half of the symbols are
/// gaps (the end gaps of fragments not counted), or every column if there are none. A single
/// sequence weighs 1.
///
/// # Errors
///
/// A message when the alignment has more than 50,000 sequences and the consensus columns do
/// not come from an RF line.
pub fn pb_weights(msa: &mut Msa, use_rf: bool) -> Result<(), String> {
    let nseq = msa.nseq();
    let alen = msa.alen;
    let abc = msa.abc;
    let (k, kp) = (abc.k(), abc.kp());
    if nseq == 1 {
        msa.wgt[0] = 1.0;
        return Ok(());
    }
    let mut conscols: Vec<usize> = Vec::new();
    if use_rf && let Some(rf) = &msa.rf {
        for apos in 1..=alen {
            if !is_gap_char(rf[apos - 1]) {
                conscols.push(apos);
            }
        }
    } else if nseq > 50_000 {
        return Err(format!(
            "alignment {} has {nseq} sequences: position-based weights for more than 50,000 \
             (HMMER's subsampled consensus) are not supported by mmhm",
            msa.name.as_deref().unwrap_or("")
        ));
    }
    // collect_counts: fragments (span < ceil(0.5 alen)) count only between their ends
    let minspan = (0.5f32 * alen as f32) as f64;
    let minspan = minspan.ceil() as i64;
    let mut ct = vec![0u32; (alen + 1) * kp];
    let ncons0 = conscols.len();
    for s in &msa.ax {
        let mut lpos = 1;
        while lpos <= alen && !abc.is_residue(s[lpos]) {
            lpos += 1;
        }
        let mut rpos = alen;
        while rpos >= 1 && !abc.is_residue(s[rpos]) {
            rpos -= 1;
        }
        if rpos as i64 - lpos as i64 + 1 >= minspan {
            lpos = 1;
            rpos = alen;
        }
        if ncons0 > 0 {
            for &apos in conscols.iter().take_while(|&&a| a <= rpos) {
                if apos < lpos {
                    continue;
                }
                ct[apos * kp + s[apos] as usize] += 1;
            }
        } else {
            for apos in lpos..=rpos {
                ct[apos * kp + s[apos] as usize] += 1;
            }
        }
    }
    if ncons0 == 0 {
        // consensus_by_all: residues / (residues + gaps) >= 0.5
        for apos in 1..=alen {
            let row = &ct[apos * kp..(apos + 1) * kp];
            let tot: u32 = row[..kp - 2].iter().sum();
            if (row[k] as f32 / tot as f32) < 0.5f32 {
                conscols.push(apos);
            }
        }
    }
    if conscols.is_empty() {
        conscols = (1..=alen).collect();
    }
    let r: Vec<u32> = conscols
        .iter()
        .map(|&apos| {
            ct[apos * kp..apos * kp + k]
                .iter()
                .filter(|&&c| c > 0)
                .count() as u32
        })
        .collect();
    for (idx, s) in msa.ax.iter().enumerate() {
        let mut w = 0.0f64;
        let mut rlen = 0u32;
        for (j, &apos) in conscols.iter().enumerate() {
            let a = s[apos] as usize;
            if a < k {
                w += 1.0 / (r[j] * ct[apos * kp + a]) as f64;
                rlen += 1;
            }
        }
        if rlen > 0 {
            w /= rlen as f64;
        }
        msa.wgt[idx] = w;
    }
    super::vec::dnorm(&mut msa.wgt);
    let n = nseq as f64;
    msa.wgt.iter_mut().for_each(|w| *w *= n);
    Ok(())
}

/// `esl_abc_CIsGap`: `-`, `.` and `_` are gaps in every alphabet.
fn is_gap_char(c: u8) -> bool {
    matches!(c, b'-' | b'.' | b'_')
}

/// `p7_Fastmodelmaker`'s column assignment: a column is a match column when its weighted
/// fraction of residues among residues and gaps is at least `symfrac` (missing data ignored).
/// The result is indexed by column, 1-based (`alen + 1` entries; entry 0 is unused).
pub fn fast_matassign(msa: &Msa, symfrac: f32) -> Vec<bool> {
    let abc = msa.abc;
    let mut m = vec![false; msa.alen + 1];
    for (apos, slot) in m.iter_mut().enumerate().skip(1) {
        let (mut r, mut totwgt) = (0.0f32, 0.0f32);
        for (s, &w) in msa.ax.iter().zip(&msa.wgt) {
            let x = s[apos];
            if abc.is_residue(x) {
                r = (r as f64 + w) as f32;
                totwgt = (totwgt as f64 + w) as f32;
            } else if x == abc.gap() {
                totwgt = (totwgt as f64 + w) as f32;
            }
        }
        *slot = r > 0.0 && r / totwgt >= symfrac;
    }
    m
}

/// `p7_Handmodelmaker`'s column assignment: the columns RF marks as consensus (any character
/// but `.`, `-` and `_`), indexed by column, 1-based (entry 0 unused). `None` if the alignment
/// has no RF line.
pub fn hand_matassign(msa: &Msa) -> Option<Vec<bool>> {
    let rf = msa.rf.as_ref()?;
    let mut m = vec![false; msa.alen + 1];
    for apos in 1..=msa.alen {
        m[apos] = !is_gap_char(rf[apos - 1]);
    }
    Some(m)
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum St {
    B,
    M,
    D,
    I,
    X,
    E,
}

#[derive(Clone, Copy, Debug)]
struct Step {
    st: St,
    k: usize,
    i: usize,
}

/// `p7_trace_FauxFromMSA` (MSA coordinates) for one sequence, then `p7_trace_Doctor`.
fn faux_trace(abc: Alphabet, s: &[u8], matassign: &[bool], tr: &mut Vec<Step>) {
    tr.clear();
    tr.push(Step {
        st: St::B,
        k: 0,
        i: 0,
    });
    let mut k = 0;
    let missing = abc.missing();
    let nonres = abc.nonresidue();
    for apos in 1..matassign.len() {
        let x = s[apos];
        let last_x = tr.last().unwrap().st == St::X;
        if matassign[apos] {
            k += 1;
            if abc.is_residue(x) || x == nonres {
                tr.push(Step {
                    st: St::M,
                    k,
                    i: apos,
                });
            } else if x == abc.gap() {
                tr.push(Step { st: St::D, k, i: 0 });
            } else if x == missing && !last_x {
                tr.push(Step {
                    st: St::X,
                    k: 0,
                    i: 0,
                });
            }
        } else if abc.is_residue(x) || x == nonres {
            tr.push(Step {
                st: St::I,
                k,
                i: apos,
            });
        } else if x == missing && !last_x {
            tr.push(Step {
                st: St::X,
                k: 0,
                i: 0,
            });
        }
    }
    tr.push(Step {
        st: St::E,
        k: 0,
        i: 0,
    });

    // p7_trace_Doctor: D->I and I->D become one M
    let n = tr.len();
    let (mut opos, mut npos) = (0, 0);
    while opos < n {
        let next = if opos + 1 < n {
            Some(tr[opos + 1])
        } else {
            None
        };
        let cur = tr[opos];
        match (cur.st, next.map(|s| s.st)) {
            (St::D, Some(St::I)) => {
                tr[npos] = Step {
                    st: St::M,
                    k: cur.k,
                    i: next.unwrap().i,
                };
                opos += 2;
            }
            (St::I, Some(St::D)) => {
                tr[npos] = Step {
                    st: St::M,
                    k: next.unwrap().k,
                    i: cur.i,
                };
                opos += 2;
            }
            _ => {
                tr[npos] = cur;
                opos += 1;
            }
        }
        npos += 1;
    }
    tr.truncate(npos);
}

/// `esl_abc_FCount` into `ct` (K counts).
fn fcount(abc: Alphabet, ct: &mut [f32], x: u8, wt: f32) {
    let k = abc.k();
    if (x as usize) < k {
        ct[x as usize] += wt;
    } else if x == abc.missing() || x == abc.nonresidue() || x == abc.gap() {
        // (a gap never reaches here from a trace)
    } else {
        let mask = abc.degeneracy(x);
        let nd = abc.ndegen(x) as f32;
        for (y, c) in ct.iter_mut().enumerate() {
            if mask & (1 << y) != 0 {
                *c += wt / nd;
            }
        }
    }
}

/// `p7_trace_Count`: adds a weighted trace's emissions and transitions to the counts.
fn trace_count(hmm: &mut Hmm, s: &[u8], wt: f32, trc: &[Step]) {
    let abc = hmm.alphabet;
    let kk = abc.k();
    let n = trc.len();
    let mut z1 = 0;
    let mut z2 = n - 1;
    if trc[0].st == St::B && trc[1].st == St::X {
        for z in 2..n - 1 {
            if trc[z].st == St::M {
                z1 = z;
                break;
            }
        }
    }
    if trc[n - 1].st == St::E && trc[n - 2].st == St::X {
        let mut z = n as isize - 3;
        while z > 0 {
            if trc[z as usize].st == St::M {
                z2 = z as usize;
                break;
            }
            z -= 1;
        }
    }
    for z in z1..z2 {
        let Step { st, k, i } = trc[z];
        if st == St::X {
            continue;
        }
        let Step { st: st2, k: k2, .. } = trc[z + 1];
        match st {
            St::M => fcount(abc, &mut hmm.mat[k * kk..(k + 1) * kk], s[i], wt),
            St::I => fcount(abc, &mut hmm.ins[k * kk..(k + 1) * kk], s[i], wt),
            _ => {}
        }
        if st2 == St::X {
            continue;
        }
        let t = &mut hmm.t;
        match st {
            St::B => {
                if st2 == St::M && k2 > 1 {
                    t[0][tr::MD] += wt;
                    let mut ktmp = 1;
                    while ktmp < k2 - 1 {
                        t[ktmp][tr::DD] += wt;
                        ktmp += 1;
                    }
                    t[ktmp][tr::DM] += wt;
                } else {
                    match st2 {
                        St::M => t[0][tr::MM] += wt,
                        St::I => t[0][tr::MI] += wt,
                        St::D => t[0][tr::MD] += wt,
                        _ => unreachable!("bad transition in trace"),
                    }
                }
            }
            St::M => match st2 {
                St::M | St::E => t[k][tr::MM] += wt,
                St::I => t[k][tr::MI] += wt,
                St::D => t[k][tr::MD] += wt,
                _ => unreachable!("bad transition in trace"),
            },
            St::I => match st2 {
                St::M | St::E => t[k][tr::IM] += wt,
                St::I => t[k][tr::II] += wt,
                _ => unreachable!("bad transition in trace"),
            },
            St::D => match st2 {
                St::M | St::E => t[k][tr::DM] += wt,
                St::D => t[k][tr::DD] += wt,
                _ => unreachable!("bad transition in trace"),
            },
            _ => {}
        }
    }
}

/// A zeroed model of `m` nodes (`p7_hmm_Create` then `p7_hmm_Zero`).
fn zero_hmm(abc: Alphabet, m: usize) -> Hmm {
    let k = abc.k();
    Hmm {
        format: Format::V3f,
        name: String::new(),
        acc: None,
        desc: None,
        alphabet: abc,
        m,
        mat: vec![0.0; (m + 1) * k],
        ins: vec![0.0; (m + 1) * k],
        t: vec![[0.0; 7]; m + 1],
        compo: None,
        evparams: None,
        cutoffs: Cutoffs::default(),
        max_length: None,
        nseq: None,
        eff_nseq: None,
        checksum: None,
        ctime: None,
        comlog: None,
        rf: None,
        mm: None,
        consensus: None,
        cs: None,
        map: None,
    }
}

/// `matassign2hmm`: the count model for the match columns `matassign` (1-based; index 0
/// unused). `None` if there are no match columns. Afterwards `msa.rf` marks the match
/// columns, as HMMER leaves it.
pub fn matassign2hmm(msa: &mut Msa, matassign: &[bool]) -> Option<Hmm> {
    let abc = msa.abc;
    let m = matassign.iter().skip(1).filter(|&&b| b).count();
    if m == 0 {
        return None;
    }
    let mut hmm = zero_hmm(abc, m);
    let mut trc = Vec::with_capacity(msa.alen + 2);
    for (s, &w) in msa.ax.iter().zip(&msa.wgt) {
        faux_trace(abc, s, matassign, &mut trc);
        trace_count(&mut hmm, s, w as f32, &trc);
    }
    hmm.nseq = Some(msa.nseq() as u32);
    hmm.eff_nseq = Some(msa.nseq() as f32);

    // annotate_model
    let cols: Vec<usize> = (1..=msa.alen).filter(|&a| matassign[a]).collect();
    let pick = |line: &Option<Vec<u8>>, f: fn(u8) -> u8| {
        line.as_ref().map(|l| {
            let mut v = vec![b' '];
            v.extend(cols.iter().map(|&a| f(l[a - 1])));
            v
        })
    };
    hmm.rf = pick(&msa.rf, |c| c);
    hmm.mm = pick(&msa.mm, |c| if c == b'.' { b'-' } else { c });
    hmm.cs = pick(&msa.ss_cons, |c| c);
    let mut map = vec![0u32];
    map.extend(cols.iter().map(|&a| a as u32));
    hmm.map = Some(map);

    let mut rf = vec![b'.'; msa.alen];
    for &a in &cols {
        rf[a - 1] = b'x';
    }
    msa.rf = Some(rf);
    Some(hmm)
}

/// `p7_hmm_Scale`: every count times `scale` (a float, as `esl_vec_FScale` takes it).
pub fn scale_counts(hmm: &mut Hmm, scale: f64) {
    let s = scale as f32;
    for t in hmm.t.iter_mut() {
        fscale(t, s);
    }
    fscale(&mut hmm.mat, s);
    fscale(&mut hmm.ins, s);
}

/// `p7_MeanMatchRelativeEntropy`: mean relative entropy of the match emissions to the
/// background, in bits.
pub fn mean_match_relative_entropy(hmm: &Hmm, bg: &Bg) -> f64 {
    let mut kl = 0.0f64;
    for k in 1..=hmm.m {
        kl += frel_entropy(hmm.mat(k), &bg.f) as f64;
    }
    kl / hmm.m as f64
}

/// `p7_EntropyWeight`: the effective sequence number that brings the mean match relative
/// entropy down to `etarget` (bisection on [0, nseq]); nseq if it is already below.
///
/// The target function scales and re-estimates only the match emissions: the entropy depends
/// on nothing else, so the result is HMMER's.
fn entropy_weight(hmm: &Hmm, bg: &Bg, pri: Option<&Prior>, etarget: f64) -> Result<f64, String> {
    let k = hmm.k();
    let m = hmm.m;
    let nseq = hmm.nseq.unwrap_or(0) as f64;
    let mut work = vec![0.0f32; k];
    let (mut c, mut p) = (vec![0.0f64; k], vec![0.0f64; k]);
    let mut f = |neff: f64| -> f64 {
        let scale = (neff / nseq) as f32;
        let mut kl = 0.0f64;
        for kk in 1..=m {
            work.copy_from_slice(hmm.mat(kk));
            fscale(&mut work, scale);
            match pri {
                Some(pri) => {
                    for (ci, &w) in c.iter_mut().zip(&work) {
                        *ci = w as f64;
                    }
                    pri.em.mp_parameters(&c, &mut p);
                    for (w, &pi) in work.iter_mut().zip(&p) {
                        *w = pi as f32;
                    }
                }
                None => fnorm(&mut work),
            }
            kl += frel_entropy(&work, &bg.f) as f64;
        }
        kl / m as f64 - etarget
    };
    let fx = f(nseq);
    // not > 0, NaN included
    if fx.is_nan() || fx <= 0.0 {
        return Ok(nseq);
    }
    // esl_root_Bisection with absolute tolerance 0.01, relative 1e-12, at most 100 iterations
    let (abs_tol, rel_tol) = (0.01f64, 1e-12f64);
    let (mut xl, mut xr) = (0.0f64, nseq);
    let mut fl = f(xl);
    let fr = fx;
    if fl * fr >= 0.0 {
        return Err("internal failure in entropy weighting algorithm".into());
    }
    let mut x;
    let mut iter = 0;
    loop {
        iter += 1;
        if iter > 100 {
            return Err("internal failure in entropy weighting algorithm".into());
        }
        x = (xl + xr) / 2.0;
        let fxv = f(x);
        let xmag = if xl < 0.0 && xr > 0.0 { 0.0 } else { x };
        if fxv == 0.0 {
            break;
        }
        if (xr - xl) < abs_tol + rel_tol * xmag || fxv.abs() < 0.0 {
            break;
        }
        if fl > 0.0 {
            if fxv > 0.0 {
                xl = x;
                fl = fxv;
            } else {
                xr = x;
            }
        } else if fxv < 0.0 {
            xl = x;
            fl = fxv;
        } else {
            xr = x;
        }
    }
    Ok(x)
}

/// `effective_seqnumber`: sets `hmm.eff_nseq` and scales the counts to it.
///
/// `hmm` is a count model ([`matassign2hmm`]) and `effn` the scheme. For [`Effn::Entropy`],
/// the target is `re_target` bits per match position (hmmbuild's `--ere`, by default 0.59 for
/// protein and 0.62 for DNA/RNA), raised to `(esigma - log2(2 / (M (M + 1)))) / M` if that is
/// larger; the match emissions are estimated with `pri` during the search, as they will be
/// afterwards, and measured against `bg`.
///
/// # Errors
///
/// HMMER's "internal failure in entropy weighting algorithm" when the bisection for
/// [`Effn::Entropy`] does not bracket or converge.
pub fn effective_seqnumber(
    hmm: &mut Hmm,
    bg: &Bg,
    pri: Option<&Prior>,
    effn: Effn,
    re_target: f64,
    esigma: f64,
) -> Result<(), String> {
    let nseq = hmm.nseq.unwrap_or(0);
    let eff = match effn {
        Effn::None => nseq as f32,
        Effn::Set(x) => x as f32,
        Effn::Entropy => {
            let m = hmm.m as f64;
            let etarget = (esigma - LOG2R * log(2.0 / (m * (m + 1.0)))) / m;
            // ESL_MAX(re_target, etarget)
            let etarget = if re_target > etarget {
                re_target
            } else {
                etarget
            };
            entropy_weight(hmm, bg, pri, etarget)? as f32
        }
    };
    hmm.eff_nseq = Some(eff);
    scale_counts(hmm, eff as f64 / nseq as f64);
    Ok(())
}

/// `p7_ParameterEstimation`: counts to probabilities, by the prior's posterior means (or
/// `p7_hmm_Renormalize` without one).
pub fn parameter_estimation(hmm: &mut Hmm, pri: Option<&Prior>) {
    let m = hmm.m;
    let k = hmm.k();
    let Some(pri) = pri else {
        renormalize(hmm);
        return;
    };
    let mut c = [0.0f64; 32];
    let mut p = [0.0f64; 32];
    let mut est = |d: &super::prior::MixDchlet, v: &mut [f32]| {
        let n = v.len();
        for (ci, &x) in c[..n].iter_mut().zip(v.iter()) {
            *ci = x as f64;
        }
        d.mp_parameters(&c[..n], &mut p[..n]);
        for (x, &pi) in v.iter_mut().zip(&p[..n]) {
            *x = pi as f32;
        }
    };
    for kk in 0..=m {
        est(&pri.tm, &mut hmm.t[kk][0..3]);
    }
    hmm.t[m][tr::MD] = 0.0;
    fnorm(&mut hmm.t[m][0..3]);
    for kk in 0..=m {
        est(&pri.ti, &mut hmm.t[kk][3..5]);
    }
    for kk in 1..m {
        est(&pri.td, &mut hmm.t[kk][5..7]);
    }
    hmm.t[0][tr::DM] = 1.0;
    hmm.t[m][tr::DM] = 1.0;
    hmm.t[0][tr::DD] = 0.0;
    hmm.t[m][tr::DD] = 0.0;
    for kk in 1..=m {
        est(&pri.em, &mut hmm.mat[kk * k..(kk + 1) * k]);
    }
    hmm.mat[..k].iter_mut().for_each(|x| *x = 0.0);
    hmm.mat[0] = 1.0;
    for kk in 0..=m {
        est(&pri.ei, &mut hmm.ins[kk * k..(kk + 1) * k]);
    }
}

/// `p7_hmm_Renormalize`.
fn renormalize(hmm: &mut Hmm) {
    let m = hmm.m;
    let k = hmm.k();
    for kk in 0..=m {
        fnorm(&mut hmm.mat[kk * k..(kk + 1) * k]);
        fnorm(&mut hmm.ins[kk * k..(kk + 1) * k]);
        fnorm(&mut hmm.t[kk][0..3]);
        fnorm(&mut hmm.t[kk][3..5]);
        fnorm(&mut hmm.t[kk][5..7]);
    }
    hmm.t[m][tr::DM] = 1.0;
    hmm.t[m][tr::DD] = 0.0;
    if hmm.t[m][tr::MD] > 0.0 {
        hmm.t[m][tr::MD] = 0.0;
        hmm.t[m][tr::MM] = 0.5;
        hmm.t[m][tr::MI] = 0.5;
    }
}

/// `p7_hmm_SetComposition`: the mean residue composition of the model's emissions, weighted
/// by state occupancy.
pub fn set_composition(hmm: &mut Hmm) {
    let m = hmm.m;
    let k = hmm.k();
    let t = &hmm.t;
    // p7_hmm_CalculateOccupancy
    let mut mocc = vec![0.0f32; m + 1];
    let mut iocc = vec![0.0f32; m + 1];
    mocc[1] = t[0][tr::MI] + t[0][tr::MM];
    for kk in 2..=m {
        let a = mocc[kk - 1] * (t[kk - 1][tr::MM] + t[kk - 1][tr::MI]);
        let b = (1.0 - mocc[kk - 1] as f64) * t[kk - 1][tr::DM] as f64;
        mocc[kk] = (a as f64 + b) as f32;
    }
    iocc[0] = t[0][tr::MI] / t[0][tr::IM];
    for kk in 1..=m {
        iocc[kk] = mocc[kk] * t[kk][tr::MI] / t[kk][tr::IM];
    }
    let mut compo = vec![0.0f32; k];
    let add = |compo: &mut [f32], v: &[f32], a: f32| {
        for (c, &x) in compo.iter_mut().zip(v) {
            *c += x * a;
        }
    };
    add(&mut compo, hmm.ins(0), iocc[0]);
    for kk in 1..=m {
        add(&mut compo, hmm.mat(kk), mocc[kk]);
        add(&mut compo, hmm.ins(kk), iocc[kk]);
    }
    fnorm(&mut compo);
    hmm.compo = Some(compo);
}

/// `p7_hmm_SetConsensus` (no sequence): the most probable residue of each match state,
/// upper case if its probability reaches 0.5 (protein) or 0.9 (DNA/RNA).
pub fn set_consensus(hmm: &mut Hmm) {
    let abc = hmm.alphabet;
    let mthresh: f32 = if abc == Alphabet::Amino { 0.5 } else { 0.9 };
    let mut cons = vec![b' '];
    for kk in 1..=hmm.m {
        let mat = hmm.mat(kk);
        let x = fargmax(mat);
        let sym = abc.symbols()[x];
        cons.push(if mat[x] >= mthresh {
            sym.to_ascii_uppercase()
        } else {
            sym.to_ascii_lowercase()
        });
    }
    hmm.consensus = Some(cons);
}

/// `p7_Builder_MaxLength`: the length at which the probability mass of longer hits falls
/// below `emit_thresh`, capped at max(M, min(20M, 100000)). Every product is flushed as
/// HMMER's FTZ/DAZ setting flushes subnormals: long models reach them.
///
/// The C code's cells, each the same double: a column's match and insert cells depend only on
/// the previous column, so they are computed in one vectorisable pass, then the delete chain
/// and the surviving mass in k order.
///
/// # Panics
///
/// If `hmm.t` does not have `hmm.m + 1` rows, or `hmm.m` is 0.
pub fn max_length(hmm: &Hmm, emit_thresh: f64) -> usize {
    let ml = hmm.m;
    if ml == 1 {
        return 1;
    }
    let length_bound = ml.max((20 * ml).min(100_000));
    let t = &hmm.t;
    let f = ftz64;
    // ftz64 of a value that is never negative (every cell is a sum of products of
    // probabilities). Only products need it: a sum of two flushed values that are never
    // negative is 0 or at least f64::MIN_POSITIVE, which ftz64 leaves as it is.
    #[inline(always)]
    fn fz(x: f64) -> f64 {
        if x < f64::MIN_POSITIVE { 0.0 } else { x }
    }
    // the transitions as doubles, by state k; (1 - t) is a float
    let tv = |x: usize| -> Vec<f64> { t.iter().map(|r| r[x] as f64).collect() };
    let (tmm, tdm, tim) = (tv(tr::MM), tv(tr::DM), tv(tr::IM));
    let (tmi, tii, tmd, tdd) = (tv(tr::MI), tv(tr::II), tv(tr::MD), tv(tr::DD));
    let omd: Vec<f64> = t.iter().map(|r| (1.0f32 - r[tr::MD]) as f64).collect();
    let odd: Vec<f64> = t.iter().map(|r| (1.0f32 - r[tr::DD]) as f64).collect();
    let n = ml + 1;
    assert!(t.len() == n);
    // columns 1 and 2, then the two alternate as the previous and the current column
    let mut prev = Col::new(n);
    let mut cur = Col::new(n);
    cur.m[1] = 1.0;
    cur.d[2] = tmd[1];
    for k in 3..=ml {
        cur.d[k] = f(tdd[k - 1] * cur.d[k - 1]);
    }
    prev.i[1] = f(tmi[1] * cur.m[1]);
    prev.m[2] = f(tmm[1] * cur.m[1]);
    for k in 3..=ml {
        prev.m[k] = f(tdm[k - 1] * cur.d[k - 1]);
        prev.d[k] = f(f(tmd[k - 1] * prev.m[k - 1]) + f(tdd[k - 1] * prev.d[k - 1]));
    }
    let mut p_sum = f(f(f(cur.m[ml] + prev.m[ml]) + cur.d[ml]) + prev.d[ml]);
    let (mut xa, mut xb) = (vec![0.0f64; n], vec![0.0f64; n]);
    for col in 3..=length_bound {
        cur.m[1] = 0.0;
        cur.d[1] = 0.0;
        cur.i[1] = f(tii[1] * prev.i[1]);
        // match cells (from state k - 1) and insert cells (state k) of the previous column
        for ((((((c, &a), &pm), &b), &pd), &e), &pi) in cur.m[2..]
            .iter_mut()
            .zip(&tmm[1..ml])
            .zip(&prev.m[1..ml])
            .zip(&tdm[1..ml])
            .zip(&prev.d[1..ml])
            .zip(&tim[1..ml])
            .zip(&prev.i[1..ml])
        {
            *c = (fz(a * pm) + fz(b * pd)) + fz(e * pi);
        }
        for ((((c, &a), &pm), &b), &pi) in cur.i[2..]
            .iter_mut()
            .zip(&tmi[2..])
            .zip(&prev.m[2..])
            .zip(&tii[2..])
            .zip(&prev.i[2..])
        {
            *c = fz(a * pm) + fz(b * pi);
        }
        // the delete cells' and the surviving mass's terms that don't depend on the delete
        // cells, then the delete chain along k and the surviving mass summed in k order
        for ((x, &a), &pm) in xa[2..].iter_mut().zip(&tmd[1..ml]).zip(&cur.m[1..ml]) {
            *x = fz(a * pm);
        }
        for (((x, &cm), &ci), &o) in xb[2..]
            .iter_mut()
            .zip(&cur.m[2..])
            .zip(&cur.i[2..])
            .zip(&omd[2..])
        {
            *x = ci + fz(cm * o);
        }
        let mut surv = f(0.0 + cur.i[1]);
        let mut d = cur.d[1];
        for k in 2..=ml {
            d = xa[k] + fz(tdd[k - 1] * d);
            cur.d[k] = d;
            surv += xb[k] + fz(d * odd[k]);
        }
        let tail = f(f(f(cur.m[ml] * tmd[ml]) + f(cur.d[ml] * tdd[ml])) - cur.i[ml]);
        surv = f(surv + tail);
        p_sum = f(p_sum + f(cur.m[ml] + cur.d[ml]));
        surv = f(surv / f(surv + p_sum));
        if surv < emit_thresh {
            return col;
        }
        std::mem::swap(&mut cur, &mut prev);
    }
    length_bound
}

/// One column of [`max_length`]'s table: match, insert and delete cells by state.
struct Col {
    m: Vec<f64>,
    i: Vec<f64>,
    d: Vec<f64>,
}

impl Col {
    fn new(n: usize) -> Col {
        Col {
            m: vec![0.0; n],
            i: vec![0.0; n],
            d: vec![0.0; n],
        }
    }
}

/// The sum of match emission counts in node `k`, as `esl_vec_FSum` gives it.
// unused (dead code kept public so that 0.1.x stays semver-compatible); not API
#[doc(hidden)]
#[allow(dead_code)]
pub fn mat_count(hmm: &Hmm, k: usize) -> f32 {
    fsum(hmm.mat(k))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::build::msa::MsaFile;

    #[test]
    fn doctor_merges_delete_insert() {
        let abc = Alphabet::Dna;
        // columns: M M I M ; sequence A - C A  -> B M D I M E -> B M M M E
        let s = [255, 0, 4, 1, 0, 255];
        let ma = [false, true, true, false, true];
        let mut trc = Vec::new();
        faux_trace(abc, &s, &ma, &mut trc);
        let sts: Vec<St> = trc.iter().map(|s| s.st).collect();
        assert_eq!(sts, [St::B, St::M, St::M, St::M, St::E]);
        assert_eq!((trc[2].k, trc[2].i), (2, 3));
    }

    #[test]
    fn pb_weights_sum_to_nseq() {
        let afa = b">a\nACGTACGT\n>b\nACGTACGA\n>c\nTTTTACGT\n".to_vec();
        let mut f = MsaFile::from_bytes(afa, None, None, Some(Alphabet::Dna)).unwrap();
        let mut m = f.read().unwrap().unwrap();
        pb_weights(&mut m, false).unwrap();
        assert!((m.wgt.iter().sum::<f64>() - 3.0).abs() < 1e-12);
        assert!(m.wgt[2] > m.wgt[0]);
    }
}
