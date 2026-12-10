//! The null2 model (`impl_sse/null2.c`): residue odds f'(x)/f(x) of the composition a domain's
//! alignment used, for the bias correction.

use crate::dp::f4::F4;
use crate::dp::fwdback::{FMatrix, rvec, xc};
use crate::float::ftz;
use crate::oprofile::{OProfile, nqf};
use crate::trace::{St, Trace};

/// Expected state usage: M and I per segment, and N, C, J (as frequencies after `finish`).
/// `i` empty: no I usage (a trace counts its I residues with M).
struct Usage<'a> {
    m: &'a mut [F4],
    i: &'a mut [F4],
    n: f32,
    c: f32,
    j: f32,
}

impl Usage<'_> {
    /// Divide by the residue count, then the odds for every residue code, into `null2`
    /// (`used` is room for the segments a trace used).
    fn finish(self, om: &OProfile, ld: usize, used: &mut Vec<usize>, null2: &mut Vec<f32>) {
        let norm = (1.0 / ld as f32 as f64) as f32;
        let sv = F4::splat(norm);
        for v in self.m.iter_mut().chain(self.i.iter_mut()) {
            *v = v.mul_ftz(sv);
        }
        let n = ftz(self.n * norm);
        let c = ftz(self.c * norm);
        let j = ftz(self.j * norm);
        let xfactor = n + c + j;
        let abc = om.abc;
        let (k, kp) = (abc.k(), abc.kp());
        null2.clear();
        null2.resize(kp, 0.0);
        if self.i.is_empty() {
            // Only the segments a trace used: every other term is m = +0 times finite odds,
            // and the sum (never -0: every term is +0 or more) is unchanged by adding +0.
            used.clear();
            used.extend((0..self.m.len()).filter(|&q| self.m[q].to_array() != [0.0; 4]));
            for (x, out) in null2.iter_mut().enumerate().take(k) {
                let mut sv = F4::zero();
                for &q in used.iter() {
                    sv = sv.plus(self.m[q].mul_ftz(rvec(om, x as u8, q)));
                }
                *out = sv.hsum() + xfactor;
            }
        } else {
            for (x, out) in null2.iter_mut().enumerate().take(k) {
                let mut sv = F4::zero();
                for q in 0..self.m.len() {
                    sv = sv.plus(self.m[q].mul_ftz(rvec(om, x as u8, q)));
                    sv = sv.plus(self.i[q]); // insert odds implicitly 1.0
                }
                *out = sv.hsum() + xfactor;
            }
        }
        // esl_abc_FAvgScVec: degenerate codes get the mean over the residues they stand for
        for x in k + 1..=kp - 3 {
            let mask = abc.degeneracy(x as u8);
            let mut r = 0f32;
            for (y, &v) in null2.iter().enumerate().take(k) {
                if mask & (1 << y) != 0 {
                    r += v;
                }
            }
            null2[x] = ftz(r / abc.ndegen(x as u8) as f32);
        }
        null2[k] = 1.0;
        null2[kp - 2] = 1.0;
        null2[kp - 1] = 1.0;
    }
}

/// Room for [`null2_by_trace_into`], kept between calls: domain definition computes null2 for
/// every domain of every sampled trace (200 samples a region), so allocating it each time was
/// most of what nhmmer allocated.
#[derive(Clone, Debug, Default)]
pub struct Null2Work {
    counts: Vec<[f32; 4]>,
    m: Vec<F4>,
    used: Vec<usize>,
    null2: Vec<f32>,
}

/// `p7_Null2_ByExpectation`: from a posterior matrix (as `decoding` leaves it), weighting each
/// emission vector by its expected use over the domain's residues.
pub fn null2_by_expectation(om: &OProfile, pp: &FMatrix) -> Vec<f32> {
    let (l, nq) = (pp.l, nqf(om.m));
    let row = |i: usize, s: usize| -> Vec<F4> { (0..nq).map(|q| pp.dp[pp.at(i, q) + s]).collect() };
    let (mut m, mut ins) = (row(1, 0), row(1, 2));
    let (mut n, mut c, mut j) = (pp.xmx[1][xc::N], pp.xmx[1][xc::C], pp.xmx[1][xc::J]);
    for i in 2..=l {
        for q in 0..nq {
            let a = pp.at(i, q);
            m[q] = pp.dp[a].plus(m[q]);
            ins[q] = pp.dp[a + 2].plus(ins[q]);
        }
        n += pp.xmx[i][xc::N];
        c += pp.xmx[i][xc::C];
        j += pp.xmx[i][xc::J];
    }
    let u = Usage {
        m: &mut m,
        i: &mut ins,
        n,
        c,
        j,
    };
    let mut null2 = Vec::new();
    u.finish(om, l, &mut Vec::new(), &mut null2);
    null2
}

/// `p7_Null2_ByTrace`: from the states one sampled trace used between trace positions
/// `zstart..=zend`. As in HMMER, residues emitted by I_k are counted with M_k.
pub fn null2_by_trace(om: &OProfile, tr: &Trace, zstart: usize, zend: usize) -> Vec<f32> {
    let mut w = Null2Work::default();
    null2_by_trace_into(om, tr, zstart, zend, &mut w);
    w.null2
}

/// [`null2_by_trace`] in `w`'s room, which it keeps for the next call: the odds, `w`'s until
/// then.
pub fn null2_by_trace_into<'w>(
    om: &OProfile,
    tr: &Trace,
    zstart: usize,
    zend: usize,
    w: &'w mut Null2Work,
) -> &'w [f32] {
    let nq = nqf(om.m);
    w.counts.clear();
    w.counts.resize(nq, [0f32; 4]);
    let (mut n, mut c, mut j) = (0f32, 0f32, 0f32);
    let mut ld = 0usize;
    for z in zstart..=zend {
        if tr.i[z] == 0 {
            continue;
        }
        ld += 1;
        if tr.k[z] > 0 {
            let k = tr.k[z] as usize;
            w.counts[(k - 1) % nq][(k - 1) / nq] += 1.0;
        } else {
            match tr.st[z] {
                St::N => n += 1.0,
                St::C => c += 1.0,
                St::J => j += 1.0,
                _ => {}
            }
        }
    }
    w.m.clear();
    w.m.extend(w.counts.iter().map(|&a| F4::from_array(a)));
    let u = Usage {
        m: &mut w.m,
        i: &mut [],
        n,
        c,
        j,
    };
    u.finish(om, ld, &mut w.used, &mut w.null2);
    &w.null2
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::fwdback::{FMatrix, forward};
    use crate::dp::stotrace::stochastic_trace;
    use crate::rng::Rng;
    use crate::seqfile::read_fasta;
    use crate::{Bg, HmmReader, Mode, Profile};

    /// `p7_Null2_ByTrace` as written before the sums skipped unused segments: every segment,
    /// and the zero I usage added in.
    fn by_trace_all(om: &OProfile, tr: &Trace, zstart: usize, zend: usize) -> Vec<f32> {
        let nq = nqf(om.m);
        let mut m = vec![[0f32; 4]; nq];
        let (mut n, mut c, mut j) = (0f32, 0f32, 0f32);
        let mut ld = 0usize;
        for z in zstart..=zend {
            if tr.i[z] == 0 {
                continue;
            }
            ld += 1;
            if tr.k[z] > 0 {
                let k = tr.k[z] as usize;
                m[(k - 1) % nq][(k - 1) / nq] += 1.0;
            } else {
                match tr.st[z] {
                    St::N => n += 1.0,
                    St::C => c += 1.0,
                    St::J => j += 1.0,
                    _ => {}
                }
            }
        }
        let mut m: Vec<F4> = m.into_iter().map(F4::from_array).collect();
        let u = Usage {
            m: &mut m,
            i: &mut vec![F4::zero(); nq],
            n,
            c,
            j,
        };
        let mut null2 = Vec::new();
        u.finish(om, ld, &mut Vec::new(), &mut null2);
        null2
    }

    /// The sums over used segments give the full sums' bits, on sampled traces of real
    /// targets (whole traces and each domain); so does one [`Null2Work`] reused across all
    /// of them, models of 80 to 800 nodes, protein and DNA (nothing of a call stays in it).
    #[test]
    fn by_trace_skips_unused_segments_exactly() {
        let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let mut rng = Rng::new(7);
        let mut n = 0;
        let mut w = Null2Work::default();
        for (mp, sp) in [
            ("models/globins4.hmm", "seqs/globins45.fa"),
            ("models/Pkinase.hmm", "seqs/7LESS_DROME.fa"),
            ("models/te_hat42.hmm", "seqs/te_subnormal.fa"),
            ("models/MADE1.hmm", "seqs/dna_target.fa"),
        ] {
            for hmm in HmmReader::open(data.join(mp)).unwrap().read_all().unwrap() {
                let bg = Bg::new(hmm.alphabet);
                let gm = Profile::config(&hmm, &bg, 100, Mode::Local);
                let mut om = OProfile::convert(&gm);
                let seqs = read_fasta(data.join(sp).to_str().unwrap(), hmm.alphabet).unwrap();
                for s in seqs.iter().take(6) {
                    let dsq = &s.dsq[..s.dsq.len().min(800)];
                    om.reconfig_multihit(dsq.len());
                    let mut fwd = FMatrix::new();
                    if forward(&om, dsq, &mut fwd, true).is_err() {
                        continue;
                    }
                    for _ in 0..5 {
                        let mut tr = Trace::new(false);
                        stochastic_trace(&mut rng, &om, &fwd, &mut tr);
                        tr.index();
                        let mut spans = vec![(0, tr.st.len() - 1)];
                        spans.extend((0..tr.ndom).map(|d| (tr.tfrom[d], tr.tto[d])));
                        for (a, b) in spans {
                            let want = by_trace_all(&om, &tr, a, b);
                            let bits =
                                |v: &[f32]| v.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
                            let got = null2_by_trace(&om, &tr, a, b);
                            assert_eq!(bits(&want), bits(&got), "{} {}", hmm.name, s.name);
                            let reused = null2_by_trace_into(&om, &tr, a, b, &mut w);
                            assert_eq!(bits(&want), bits(reused), "reused {} {}", hmm.name, s.name);
                            n += 1;
                        }
                    }
                }
            }
        }
        assert!(n > 100, "{n}");
    }
}
