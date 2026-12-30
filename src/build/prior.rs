//! HMMER's Dirichlet priors for parameter estimation (`p7_prior.c`) and Easel's mixture
//! Dirichlet posterior mean estimates (`esl_mixdchlet_MPParameters`).
//!
//! The log-Gamma terms that don't depend on the counts are computed once per prior; the
//! values and the order in which they are summed are the C code's, so the estimates are
//! bit-identical.
//!
//! [`Prior`] holds one [`MixDchlet`] per parameter group; [`Prior::default_for`] gives
//! hmmbuild's default for an alphabet, which
//! [`model::parameter_estimation`](super::model::parameter_estimation) applies to a count model.
//!
//! # Examples
//!
//! ```
//! use mmhm::build::prior::Prior;
//!
//! // posterior mean match emissions for a DNA column with 5 A, 1 G and no C or T
//! let pri = Prior::nucleic();
//! let mut p = [0.0; 4];
//! pri.em.mp_parameters(&[5.0, 0.0, 1.0, 0.0], &mut p);
//! assert!((p.iter().sum::<f64>() - 1.0).abs() < 1e-12);
//! assert!(p[0] > p[2] && p[2] > p[1]);
//! ```

use super::vec::{dlog_norm, dnorm, dsum, log, log_gamma, log_gamma_n};
use crate::alphabet::Alphabet;

/// A mixture Dirichlet (`ESL_MIXDCHLET`), with the count-independent terms cached.
///
/// The mixtures in use are the ones [`Prior`]'s constructors make; there is no public
/// constructor for others.
#[derive(Clone, Debug)]
pub struct MixDchlet {
    /// The number of probabilities each component covers: the alphabet size for emissions,
    /// 3 for match transitions and 2 for insert and delete transitions.
    pub k: usize,
    q: Vec<f64>,
    alpha: Vec<Vec<f64>>,
    /// `log(q[c])`.
    logq: Vec<f64>,
    /// `esl_vec_DSum(alpha[c])` (Kahan), for the posterior means.
    totalpha: Vec<f64>,
    /// `LogGamma(alpha[c][a])`.
    lg_alpha: Vec<Vec<f64>>,
    /// `LogGamma(sum2)`, with sum2 the plain running sum of `alpha[c]`.
    lg_sum2: Vec<f64>,
    /// `LogGamma(1)`, the count term of a zero count.
    lg1: f64,
}

impl MixDchlet {
    fn new(q: &[f64], alpha: &[&[f64]]) -> MixDchlet {
        let k = alpha[0].len();
        let alpha: Vec<Vec<f64>> = alpha.iter().map(|a| a.to_vec()).collect();
        MixDchlet {
            k,
            q: q.to_vec(),
            logq: q
                .iter()
                .map(|&x| if x > 0.0 { log(x) } else { f64::NEG_INFINITY })
                .collect(),
            totalpha: alpha.iter().map(|a| dsum(a)).collect(),
            lg_alpha: alpha
                .iter()
                .map(|a| a.iter().map(|&x| log_gamma(x)).collect())
                .collect(),
            lg_sum2: alpha
                .iter()
                .map(|a| log_gamma(a.iter().fold(0.0, |s, &x| s + x)))
                .collect(),
            lg1: log_gamma(1.0),
            alpha,
        }
    }

    fn single(alpha: &[f64]) -> MixDchlet {
        MixDchlet::new(&[1.0], &[alpha])
    }

    /// `esl_mixdchlet_MPParameters`: the posterior mean probabilities `p` given counts `c`.
    ///
    /// `c` and `p` both hold [`MixDchlet::k`] values; `p` sums to 1.
    ///
    /// # Panics
    ///
    /// If `c` has fewer than `k` values (for a mixture of more than one component).
    pub fn mp_parameters(&self, c: &[f64], p: &mut [f64]) {
        let k = self.k;
        debug_assert!(c.len() == k && p.len() == k);
        let nq = self.q.len();
        let mut postq = [0.0f64; 16];
        let postq = &mut postq[..nq];
        if nq == 1 {
            // a one-component mixture's posterior is exactly 1 (log-normalising one finite value)
            postq[0] = 1.0;
        } else {
            // esl_dirichlet_logpdf_c for each component. A zero count (most residues in most
            // columns) needs no LogGamma: LogGamma(0 + 1) is one constant and LogGamma(alpha +
            // 0) the cached LogGamma(alpha). The others are computed in one batch, each the
            // double the C code computes, and summed in the C code's order.
            const MAXK: usize = 32;
            const NX: usize = 16 * (MAXK + 1) + MAXK + 1;
            assert!(k <= MAXK);
            let mut nz = [0usize; MAXK];
            let mut nnz = 0;
            let mut sum3 = 0.0f64;
            for (a, &ca) in c.iter().enumerate() {
                sum3 += ca;
                if ca != 0.0 {
                    nz[nnz] = a;
                    nnz += 1;
                }
            }
            let nz = &nz[..nnz];
            // xs: the count terms and sum3 + 1, then per component its alpha + count terms and
            // its sum1
            let mut xs = [0.0f64; NX];
            for (x, &a) in xs.iter_mut().zip(nz) {
                *x = c[a] + 1.0;
            }
            xs[nnz] = sum3 + 1.0;
            // each component's sum1, summed over a in order; the components side by side
            let mut sum1 = [0.0f64; 16];
            for a in 0..k {
                for (s, al) in sum1.iter_mut().zip(&self.alpha) {
                    *s += c[a] + al[a];
                }
            }
            let mut nx = nnz + 1;
            for j in 0..nq {
                if self.q[j] > 0.0 {
                    let alpha = &self.alpha[j];
                    for (x, &a) in xs[nx..].iter_mut().zip(nz) {
                        *x = alpha[a] + c[a];
                    }
                    xs[nx + nnz] = sum1[j];
                    nx += nnz + 1;
                }
            }
            let mut lg = [0.0f64; NX];
            log_gamma_n(&xs[..nx], &mut lg);
            let mut lg_c1 = [self.lg1; MAXK];
            for (m, &a) in nz.iter().enumerate() {
                lg_c1[a] = lg[m];
            }
            let lg_sum3 = lg[nnz];
            let mut off = nnz + 1;
            for j in 0..nq {
                if self.q[j] > 0.0 {
                    let lga = &self.lg_alpha[j];
                    let mut a1 = [0.0f64; MAXK];
                    a1[..k].copy_from_slice(lga);
                    for (m, &a) in nz.iter().enumerate() {
                        a1[a] = lg[off + m];
                    }
                    let mut logp = 0.0f64;
                    for a in 0..k {
                        logp += a1[a] - lg_c1[a] - lga[a];
                    }
                    logp += self.lg_sum2[j] + lg_sum3 - lg[off + nnz];
                    postq[j] = self.logq[j] + logp;
                    off += nnz + 1;
                } else {
                    postq[j] = f64::NEG_INFINITY;
                }
            }
            dlog_norm(postq);
        }
        let totc = dsum(c);
        p.iter_mut().for_each(|x| *x = 0.0);
        for j in 0..nq {
            let denom = totc + self.totalpha[j];
            let pq = postq[j];
            for ((pa, &ca), &al) in p.iter_mut().zip(c).zip(&self.alpha[j]) {
                *pa += pq * (ca + al) / denom;
            }
        }
        dnorm(p);
    }
}

/// A `P7_PRIOR`: priors on match transitions, insert transitions, delete transitions, match
/// emissions and insert emissions.
///
/// [`Builder`](super::Builder) chooses one from [`BuildOpts::prior`](super::BuildOpts::prior).
#[derive(Clone, Debug)]
pub struct Prior {
    /// The prior on each node's match transitions (M->M, M->I, M->D).
    pub tm: MixDchlet,
    /// The prior on each node's insert transitions (I->M, I->I).
    pub ti: MixDchlet,
    /// The prior on each node's delete transitions (D->M, D->D).
    pub td: MixDchlet,
    /// The prior on match emissions: a 9-component mixture for protein, 4 components for
    /// DNA and RNA.
    pub em: MixDchlet,
    /// The prior on insert emissions.
    pub ei: MixDchlet,
}

const AMINO_MQ: [f64; 9] = [
    0.178091, 0.056591, 0.0960191, 0.0781233, 0.0834977, 0.0904123, 0.114468, 0.0682132, 0.234585,
];

const AMINO_M: [[f64; 20]; 9] = [
    [
        0.270671, 0.039848, 0.017576, 0.016415, 0.014268, 0.131916, 0.012391, 0.022599, 0.020358,
        0.030727, 0.015315, 0.048298, 0.053803, 0.020662, 0.023612, 0.216147, 0.147226, 0.065438,
        0.003758, 0.009621,
    ],
    [
        0.021465, 0.010300, 0.011741, 0.010883, 0.385651, 0.016416, 0.076196, 0.035329, 0.013921,
        0.093517, 0.022034, 0.028593, 0.013086, 0.023011, 0.018866, 0.029156, 0.018153, 0.036100,
        0.071770, 0.419641,
    ],
    [
        0.561459, 0.045448, 0.438366, 0.764167, 0.087364, 0.259114, 0.214940, 0.145928, 0.762204,
        0.247320, 0.118662, 0.441564, 0.174822, 0.530840, 0.465529, 0.583402, 0.445586, 0.227050,
        0.029510, 0.121090,
    ],
    [
        0.070143, 0.011140, 0.019479, 0.094657, 0.013162, 0.048038, 0.077000, 0.032939, 0.576639,
        0.072293, 0.028240, 0.080372, 0.037661, 0.185037, 0.506783, 0.073732, 0.071587, 0.042532,
        0.011254, 0.028723,
    ],
    [
        0.041103, 0.014794, 0.005610, 0.010216, 0.153602, 0.007797, 0.007175, 0.299635, 0.010849,
        0.999446, 0.210189, 0.006127, 0.013021, 0.019798, 0.014509, 0.012049, 0.035799, 0.180085,
        0.012744, 0.026466,
    ],
    [
        0.115607, 0.037381, 0.012414, 0.018179, 0.051778, 0.017255, 0.004911, 0.796882, 0.017074,
        0.285858, 0.075811, 0.014548, 0.015092, 0.011382, 0.012696, 0.027535, 0.088333, 0.944340,
        0.004373, 0.016741,
    ],
    [
        0.093461, 0.004737, 0.387252, 0.347841, 0.010822, 0.105877, 0.049776, 0.014963, 0.094276,
        0.027761, 0.010040, 0.187869, 0.050018, 0.110039, 0.038668, 0.119471, 0.065802, 0.025430,
        0.003215, 0.018742,
    ],
    [
        0.452171, 0.114613, 0.062460, 0.115702, 0.284246, 0.140204, 0.100358, 0.550230, 0.143995,
        0.700649, 0.276580, 0.118569, 0.097470, 0.126673, 0.143634, 0.278983, 0.358482, 0.661750,
        0.061533, 0.199373,
    ],
    [
        0.005193, 0.004039, 0.006722, 0.006121, 0.003468, 0.016931, 0.003647, 0.002184, 0.005019,
        0.005990, 0.001473, 0.004158, 0.009055, 0.003630, 0.006583, 0.003172, 0.003690, 0.002967,
        0.002772, 0.002686,
    ],
];

const AMINO_EI: [f64; 20] = [
    681., 120., 623., 651., 313., 902., 241., 371., 687., 676., 143., 548., 647., 415., 551., 926.,
    623., 505., 102., 269.,
];

const NUCLEIC_MQ: [f64; 4] = [0.24, 0.26, 0.08, 0.42];
const NUCLEIC_M: [[f64; 4]; 4] = [
    [0.16, 0.45, 0.12, 0.39],
    [0.09, 0.03, 0.09, 0.04],
    [1.29, 0.40, 6.58, 0.51],
    [1.74, 1.49, 1.57, 1.95],
];

impl Prior {
    /// `p7_prior_CreateAmino`: hmmbuild's default prior for protein, with a 9-component
    /// mixture on the match emissions.
    pub fn amino() -> Prior {
        let m: Vec<&[f64]> = AMINO_M.iter().map(|r| &r[..]).collect();
        Prior {
            tm: MixDchlet::single(&[0.7939, 0.0278, 0.0135]),
            ti: MixDchlet::single(&[0.1551, 0.1331]),
            td: MixDchlet::single(&[0.9002, 0.5630]),
            em: MixDchlet::new(&AMINO_MQ, &m),
            ei: MixDchlet::single(&AMINO_EI),
        }
    }

    /// `p7_prior_CreateNucleic`: hmmbuild's default prior for DNA and RNA, with a 4-component
    /// mixture on the match emissions.
    pub fn nucleic() -> Prior {
        let m: Vec<&[f64]> = NUCLEIC_M.iter().map(|r| &r[..]).collect();
        Prior {
            tm: MixDchlet::single(&[2.0, 0.1, 0.1]),
            ti: MixDchlet::single(&[0.12, 0.4]),
            td: MixDchlet::single(&[0.5, 1.0]),
            em: MixDchlet::new(&NUCLEIC_MQ, &m),
            ei: MixDchlet::single(&[1.0; 4]),
        }
    }

    /// `p7_prior_CreateLaplace`: one pseudocount on every parameter (hmmbuild's `--plaplace`).
    pub fn laplace(abc: Alphabet) -> Prior {
        let k = abc.k();
        Prior {
            tm: MixDchlet::single(&[1.0; 3]),
            ti: MixDchlet::single(&[1.0; 2]),
            td: MixDchlet::single(&[1.0; 2]),
            em: MixDchlet::single(&vec![1.0; k]),
            ei: MixDchlet::single(&vec![1.0; k]),
        }
    }

    /// The default prior for `abc`: [`Prior::amino`] for protein, [`Prior::nucleic`] for DNA
    /// and RNA.
    pub fn default_for(abc: Alphabet) -> Prior {
        match abc {
            Alphabet::Amino => Prior::amino(),
            Alphabet::Dna | Alphabet::Rna => Prior::nucleic(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn posterior_means_are_distributions() {
        let pri = Prior::amino();
        let c = [
            3.0, 0.0, 1.0, 0.5, 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 2., 0., 0., 0., 0.,
        ];
        let mut p = [0.0; 20];
        pri.em.mp_parameters(&c, &mut p);
        assert!((p.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        assert!(p[0] > p[15] && p[15] > p[1]);
    }
}
