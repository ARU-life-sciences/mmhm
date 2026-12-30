//! The null model (`p7_bg.c`): background residue frequencies, the null1 length model, and the
//! two-state "bias filter" HMM that scores a target's composition against the query's.
//!
//! Every value is computed with HMMER's types and order of operations: where the C code mixes
//! float and double (`(float) L * log(p1)`), so does this, and float results are flushed as
//! HMMER's FTZ/DAZ setting flushes them.
//!
//! A search makes one [`Bg`] per query alphabet, configures a [`crate::Profile`] against it,
//! and calls [`Bg::set_length`] and [`Bg::null_one`] for each target: a score in bits is
//! `(score_nats - null_one) / ln 2`. [`FilterHmm`] is the bias filter, set up by
//! [`Bg::set_filter`] and scored by [`Bg::filter_score`].

use crate::alphabet::Alphabet;
use crate::float::{ftz, log, logf, to_f32};

/// `p7_AminoFrequencies`: the background amino-acid frequencies (A C D E F G H I K L M N P Q R S
/// T V W Y), written in C as double literals and stored as floats.
const AMINO_FREQ: [f64; 20] = [
    0.0787945, 0.0151600, 0.0535222, 0.0668298, 0.0397062, 0.0695071, 0.0229198, 0.0590092,
    0.0594422, 0.0963728, 0.0237718, 0.0414386, 0.0482904, 0.0395639, 0.0540978, 0.0683364,
    0.0540687, 0.0673417, 0.0114135, 0.0304133,
];

/// The null model (HMMER's `P7_BG`): i.i.d. residues at background frequencies, with a
/// geometric length distribution (null1), and the bias filter's two-state HMM.
///
/// # Examples
///
/// ```
/// use mmhm::{Alphabet, Bg};
///
/// let mut bg = Bg::new(Alphabet::Dna);
/// assert_eq!(bg.f, [0.25; 4]);
/// bg.set_length(1000);
/// assert_eq!(bg.p1, 1000.0 / 1001.0);
/// // null1's log-likelihood of a 1000-residue target, in nats
/// let null = bg.null_one(1000);
/// assert!((null - -7.909).abs() < 1e-3);
/// ```
#[derive(Clone, Debug)]
pub struct Bg {
    /// The alphabet the frequencies are over.
    pub abc: Alphabet,
    /// Background frequencies of the K canonical residues.
    pub f: Vec<f32>,
    /// null1's self-transition probability, set from the target length by [`Bg::set_length`]:
    /// `L / (L + 1)`. [`Bg::new`] sets it to 350/351.
    pub p1: f32,
    /// Prior on the null2/null3 corrections: 1/256, as `p7_bg_Create` sets it.
    pub omega: f32,
    /// The bias-filter HMM.
    pub fhmm: FilterHmm,
}

/// The bias filter's two-state HMM (state 0: background composition; state 1: the query's).
#[derive(Clone, Debug)]
pub struct FilterHmm {
    /// `t[s]` = transitions from state `s` to state 0, state 1 and the end.
    pub t: [[f32; 3]; 2],
    /// Initial distribution over the two states.
    pub pi: [f32; 2],
    /// Emission odds ratios `eo[x][s]` for every digital code `x` (Kp of them).
    pub eo: Vec<[f32; 2]>,
}

impl Bg {
    /// `p7_bg_Create`: the null model for `abc`. Amino acids get HMMER's background
    /// frequencies (`p7_AminoFrequencies`); DNA and RNA get 1/4 each. The bias filter is
    /// left unset until [`Bg::set_filter`] is called.
    pub fn new(abc: Alphabet) -> Bg {
        let k = abc.k();
        let f = if abc == Alphabet::Amino {
            AMINO_FREQ.iter().map(|&v| v as f32).collect()
        } else {
            vec![(1.0 / (k as f32) as f64) as f32; k]
        };
        Bg {
            abc,
            f,
            p1: (350.0 / 351.0) as f32,
            omega: (1.0 / 256.0) as f32,
            fhmm: FilterHmm {
                t: [[0.0; 3]; 2],
                pi: [0.0; 2],
                eo: vec![[0.0; 2]; abc.kp()],
            },
        }
    }

    /// `p7_bg_SetLength`: configure null1 (and the filter HMM's background state) for a target
    /// of length `l`.
    pub fn set_length(&mut self, l: usize) {
        self.p1 = ftz(l as i32 as f32 / (l as i32 + 1) as f32);
        self.fhmm.t[0][0] = self.p1;
        self.fhmm.t[0][1] = 1.0 - self.p1;
    }

    /// `p7_bg_NullOne`: the null1 log-likelihood of a length-`l` target, in nats, with the
    /// `p1` that [`Bg::set_length`] set (HMMER calls it with the same length first).
    pub fn null_one(&self, l: usize) -> f32 {
        let p1 = self.p1 as f64;
        to_f32((l as i32 as f32) as f64 * log(p1) + log(1.0 - p1))
    }

    // indices mirror esl_hmm_Configure's loops
    #[allow(clippy::needless_range_loop)]
    /// `p7_bg_SetFilter`: set up the bias filter for a query of length `m` with mean match
    /// composition `compo` (the model's COMPO line, [`crate::Hmm::compo`]).
    ///
    /// # Panics
    ///
    /// If `compo` has fewer than K values.
    pub fn set_filter(&mut self, m: usize, compo: &[f32]) {
        let k = self.abc.k();
        let l0: f32 = 400.0;
        let l1: f32 = ((m as i32 as f32) as f64 / 8.0) as f32;
        let h = &mut self.fhmm;
        h.t[0] = [ftz(l0 / (l0 + 1.0)), ftz(1.0 / (l0 + 1.0)), 1.0];
        h.t[1] = [ftz(1.0 / (l1 + 1.0)), ftz(l1 / (l1 + 1.0)), 1.0];
        h.pi = [0.999f64 as f32, 0.001f64 as f32];

        // esl_hmm_Configure(fhmm, bg->f): e[0] = f, e[1] = compo
        let f = &self.f;
        let e = |s: usize, y: usize| if s == 0 { f[y] } else { compo[y] };
        let kp = self.abc.kp();
        for x in 0..k {
            for s in 0..2 {
                h.eo[x][s] = ftz(e(s, x) / f[x]);
            }
        }
        h.eo[k] = [1.0; 2]; // gap
        h.eo[kp - 2] = [1.0; 2]; // nonresidue
        h.eo[kp - 1] = [1.0; 2]; // missing data
        for x in k + 1..=kp - 3 {
            let mask = self.abc.degeneracy(x as u8);
            for s in 0..2 {
                let mut num = 0.0f32;
                let mut denom = 0.0f32;
                for y in 0..k {
                    if mask & (1 << y) != 0 {
                        num = ftz(num + e(s, y));
                        denom = ftz(denom + f[y]);
                    }
                }
                h.eo[x][s] = if denom > 0.0 { ftz(num / denom) } else { 0.0 };
            }
        }
    }

    /// `p7_bg_FilterScore`: the bias filter's log-likelihood of `dsq` (digital residues, no
    /// sentinels), with null1's length distribution imposed, in nats. HMMER skips empty
    /// targets before this is called, and so must the caller.
    ///
    /// # Panics
    ///
    /// If `dsq` is empty or holds a code that is not of the alphabet.
    pub fn filter_score(&self, dsq: &[u8]) -> f32 {
        debug_assert!(!dsq.is_empty());
        let nullsc = self.fhmm.forward(dsq);
        let l = dsq.len() as i32 as f32;
        let a = ftz(nullsc + ftz(l * logf(self.p1)));
        ftz(a + logf(to_f32(1.0 - self.p1 as f64)))
    }
}

impl FilterHmm {
    /// `esl_hmm_Forward` for the two-state filter HMM: the log-likelihood in nats, summed in
    /// float over the per-row scale factors exactly as Easel sums them.
    ///
    /// # Panics
    ///
    /// If `dsq` is empty or holds a code that is not of the alphabet.
    pub fn forward(&self, dsq: &[u8]) -> f32 {
        let t = &self.t;
        let x = dsq[0] as usize;
        let mut dp = [
            ftz(self.eo[x][0] * self.pi[0]),
            ftz(self.eo[x][1] * self.pi[1]),
        ];
        let mut max = 0.0f32;
        for &d in &dp {
            max = if d > max { d } else { max };
        }
        dp = [ftz(dp[0] / max), ftz(dp[1] / max)];
        let mut logsc = to_f32(log(max as f64));
        for &r in &dsq[1..] {
            let eo = &self.eo[r as usize];
            let mut cur = [0.0f32; 2];
            let mut max = 0.0f32;
            for k in 0..2 {
                let mut v = 0.0f32;
                v = ftz(v + ftz(dp[0] * t[0][k]));
                v = ftz(v + ftz(dp[1] * t[1][k]));
                v = ftz(v * eo[k]);
                cur[k] = v;
                max = if v > max { v } else { max };
            }
            dp = [ftz(cur[0] / max), ftz(cur[1] / max)];
            logsc = ftz(logsc + to_f32(log(max as f64)));
        }
        let mut end = 0.0f32;
        end = ftz(end + ftz(dp[0] * t[0][2]));
        end = ftz(end + ftz(dp[1] * t[1][2]));
        ftz(logsc + to_f32(log(end as f64)))
    }
}
