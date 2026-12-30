//! Posterior decoding (`impl_sse/decoding.c`): from a Forward and Backward pair, the
//! posterior probability of each state at each residue ([`decoding`]), or only where domains
//! start and end ([`domain_decoding`]), which is how HMMER's domain definition finds regions.
//! [`crate::dp::optacc`] aligns from the posteriors.

use crate::dp::f4::F4;
use crate::dp::fwdback::{DpRange, FMatrix, xc};
use crate::float::{ftz, to_f32};
use crate::oprofile::{OProfile, nqf, oxs};
use crate::profile::xs;

#[inline(always)]
fn fm(a: f32, b: f32) -> f32 {
    ftz(a * b)
}

/// `p7_Decoding` as HMMER calls it, in place: the full Backward matrix `bck` becomes the
/// posterior probabilities of M and I (D zero), and of N, J and C in the special rows (E and B
/// zero; the scale column keeps Backward's factors, as HMMER's does).
///
/// `fwd` and `bck` are full matrices from [`crate::dp::fwdback::forward`] and
/// [`crate::dp::fwdback::backward`] on the same `om` and sequence.
///
/// # Errors
///
/// [`DpRange::Overflow`] if the posteriors overflow (the scale product is infinite), as
/// HMMER's `eslERANGE`; the matrix is then meaningless.
///
/// # Panics
///
/// If `fwd` or `bck` is not full, or they differ in sequence length or model size from each
/// other or from `om`.
pub fn decoding(om: &OProfile, fwd: &FMatrix, bck: &mut FMatrix) -> Result<(), DpRange> {
    let l = fwd.l;
    let nq = nqf(om.m);
    assert!(fwd.full && bck.full && bck.l == l && bck.q == nq);
    let xf = &om.xf;
    let mut sp: f32 = to_f32(1.0 / bck.xmx[0][xc::N] as f64);
    for q in 0..nq {
        let c = bck.at(0, q);
        bck.dp[c..c + 3].fill(F4::zero());
    }
    for v in &mut bck.xmx[0][..5] {
        *v = 0.0;
    }
    for i in 1..=l {
        let totr = F4::splat(fm(sp, fwd.xmx[i][xc::SCALE]));
        for q in 0..nq {
            let c = bck.at(i, q);
            bck.dp[c] = fwd.dp[c].mul_ftz(bck.dp[c]).mul_ftz(totr);
            bck.dp[c + 1] = F4::zero();
            bck.dp[c + 2] = fwd.dp[c + 2].mul_ftz(bck.dp[c + 2]).mul_ftz(totr);
        }
        let (f0, b) = (&fwd.xmx[i - 1], &mut bck.xmx[i]);
        let post = |s: usize, t: usize, b: &[f32; 6]| fm(fm(fm(f0[s], b[s]), xf[t][oxs::LOOP]), sp);
        let (n, j, c) = (
            post(xc::N, xs::N, b),
            post(xc::J, xs::J, b),
            post(xc::C, xs::C, b),
        );
        b[xc::E] = 0.0;
        b[xc::N] = n;
        b[xc::J] = j;
        b[xc::C] = c;
        b[xc::B] = 0.0;
        if bck.has_own_scales {
            sp = fm(sp, ftz(fwd.xmx[i][xc::SCALE] / bck.xmx[i][xc::SCALE]));
        }
    }
    if sp.is_infinite() {
        Err(DpRange::Overflow)
    } else {
        Ok(())
    }
}

/// `p7_DomainDecoding`: from the special rows of Forward and Backward (parsers suffice), the
/// cumulative expected domain starts `btot[i]` and ends `etot[i]` at or before i, and the
/// probability `mocc[i]` that residue i is in a domain. Each has L+1 values; the vectors are
/// cleared and refilled.
///
/// # Errors
///
/// [`DpRange::Overflow`] if the scale product overflows, as HMMER's `eslERANGE`.
///
/// # Examples
///
/// ```
/// use mmhm::dp::decoding::domain_decoding;
/// use mmhm::dp::fwdback::{FMatrix, backward, forward};
/// use mmhm::{Bg, HmmReader, Mode, OProfile, Profile, seqfile};
///
/// # let (hmm_path, fasta) = ("tests/data/models/globins4.hmm", "tests/data/seqs/globins45.fa");
/// let hmm = HmmReader::open(hmm_path)?.read()?.unwrap();
/// let seq = &seqfile::read_fasta(fasta, hmm.alphabet)?[0];
/// let gm = Profile::config(&hmm, &Bg::new(hmm.alphabet), 100, Mode::Local);
/// let mut om = OProfile::convert(&gm);
/// om.reconfig_length(seq.dsq.len());
/// let (mut fwd, mut bck) = (FMatrix::new(), FMatrix::new());
/// forward(&om, &seq.dsq, &mut fwd, false).unwrap();
/// backward(&om, &seq.dsq, &fwd, &mut bck, false).unwrap();
/// let (mut btot, mut etot, mut mocc) = (Vec::new(), Vec::new(), Vec::new());
/// domain_decoding(&om, &fwd, &bck, &mut btot, &mut etot, &mut mocc).unwrap();
/// let l = seq.dsq.len();
/// // one globin domain: about one expected start and one end over the whole sequence
/// assert!((btot[l] - 1.0).abs() < 0.05 && (etot[l] - 1.0).abs() < 0.05);
/// assert!(mocc[l / 2] > 0.99);
/// # Ok::<(), mmhm::Error>(())
/// ```
pub fn domain_decoding(
    om: &OProfile,
    fwd: &FMatrix,
    bck: &FMatrix,
    btot: &mut Vec<f32>,
    etot: &mut Vec<f32>,
    mocc: &mut Vec<f32>,
) -> Result<(), DpRange> {
    let l = fwd.l;
    let xf = &om.xf;
    let (f, b) = (&fwd.xmx, &bck.xmx);
    let mut sp: f32 = to_f32(1.0 / b[0][xc::N] as f64);
    for v in [&mut *btot, &mut *etot, &mut *mocc] {
        v.clear();
        v.resize(l + 1, 0.0);
    }
    for i in 1..=l {
        btot[i] = btot[i - 1]
            + fm(
                fm(fm(f[i - 1][xc::B], b[i - 1][xc::B]), f[i - 1][xc::SCALE]),
                sp,
            );
        if bck.has_own_scales {
            sp = fm(sp, ftz(f[i - 1][xc::SCALE] / b[i - 1][xc::SCALE]));
        }
        etot[i] = etot[i - 1] + fm(fm(fm(f[i][xc::E], b[i][xc::E]), f[i][xc::SCALE]), sp);
        let mut njcp = fm(
            fm(fm(f[i - 1][xc::N], b[i][xc::N]), xf[xs::N][oxs::LOOP]),
            sp,
        );
        njcp += fm(
            fm(fm(f[i - 1][xc::J], b[i][xc::J]), xf[xs::J][oxs::LOOP]),
            sp,
        );
        njcp += fm(
            fm(fm(f[i - 1][xc::C], b[i][xc::C]), xf[xs::C][oxs::LOOP]),
            sp,
        );
        mocc[i] = to_f32(1.0 - njcp as f64);
    }
    if sp.is_infinite() {
        Err(DpRange::Overflow)
    } else {
        Ok(())
    }
}
