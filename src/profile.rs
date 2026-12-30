//! The search profile (`P7_PROFILE`, `modelconfig.c`): an HMM's probabilities turned into log-odds
//! scores, configured for a search mode and a target length.
//!
//! Layouts follow HMMER's, so values can be compared with it directly: `tsc[k]` holds the eight
//! transition scores out of node `k` (index [`ts`]; `BM` is stored off by one, `tsc[k-1][BM]` being
//! the entry into `M_k`), and `rsc` the match and insert emission scores of every digital code.
//!
//! [`Profile::config`] builds a [`Profile`] from a [`crate::Hmm`] and a [`crate::Bg`]; the
//! vector filters and Forward/Backward need it striped, as [`crate::OProfile::convert`] makes
//! it. All scores are natural-log odds (nats); `-inf` marks an impossible transition or
//! emission.

use crate::alphabet::Alphabet;
use crate::bg::Bg;
use crate::float::{NEG_LN2_F32, ftz, log, logf_via_double, to_f32};
use crate::hmm::{Hmm, tr};

/// Indices into a [`Profile::tsc`] row (`p7p_tsc_e`).
pub mod ts {
    /// M_k to M_k+1 (`p7P_MM`).
    pub const MM: usize = 0;
    /// I_k to M_k+1 (`p7P_IM`).
    pub const IM: usize = 1;
    /// D_k to M_k+1 (`p7P_DM`).
    pub const DM: usize = 2;
    /// B to M_k+1, stored in row k (`p7P_BM`): `tsc[k-1][BM]` is the entry into M_k.
    pub const BM: usize = 3;
    /// M_k to D_k+1 (`p7P_MD`).
    pub const MD: usize = 4;
    /// D_k to D_k+1 (`p7P_DD`).
    pub const DD: usize = 5;
    /// M_k to I_k (`p7P_MI`).
    pub const MI: usize = 6;
    /// I_k to I_k (`p7P_II`).
    pub const II: usize = 7;
}

/// Special states, the first index of [`Profile::xsc`] (`p7p_xstates_e`).
pub mod xs {
    /// The end state E (`p7P_E`).
    pub const E: usize = 0;
    /// The N state, which emits unaligned residues before the first domain (`p7P_N`).
    pub const N: usize = 1;
    /// The J state, which emits residues between domains (`p7P_J`).
    pub const J: usize = 2;
    /// The C state, which emits unaligned residues after the last domain (`p7P_C`).
    pub const C: usize = 3;
    /// Second index: the special state's self-loop (`p7P_LOOP`): E to J, N to N, J to J, C to C.
    pub const LOOP: usize = 0;
    /// Second index: the special state's move onward (`p7P_MOVE`): E to C, N to B, J to B,
    /// C to T.
    pub const MOVE: usize = 1;
}

/// Alignment mode (`p7_LOCAL` and friends).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    /// Multihit local: hmmsearch, hmmscan.
    Local,
    /// Multihit glocal.
    Glocal,
    /// Unihit local: nhmmer's per-window scoring.
    UniLocal,
    /// Unihit glocal.
    UniGlocal,
}

impl Mode {
    /// True for the local modes ([`Mode::Local`], [`Mode::UniLocal`]): alignments may start
    /// and end anywhere in the model.
    pub fn is_local(self) -> bool {
        matches!(self, Mode::Local | Mode::UniLocal)
    }
    /// True for the multihit modes ([`Mode::Local`], [`Mode::Glocal`]): the J state allows
    /// more than one domain per target.
    pub fn is_multihit(self) -> bool {
        matches!(self, Mode::Local | Mode::Glocal)
    }
}

/// A configured profile (HMMER's `P7_PROFILE`): log-odds scores in nats for one mode and one
/// target length.
///
/// # Examples
///
/// ```
/// use mmhm::{Bg, HmmReader, Mode, Profile};
/// use mmhm::profile::xs;
///
/// # let path = "tests/data/models/globins4.hmm";
/// let hmm = HmmReader::open(path)?.read()?.unwrap();
/// let bg = Bg::new(hmm.alphabet);
/// let mut gm = Profile::config(&hmm, &bg, 100, Mode::Local);
/// assert_eq!((gm.m, gm.l, gm.nj), (149, 100, 1.0));
/// // multihit: E moves to C or loops to J with probability 1/2 each
/// assert_eq!(gm.xsc[xs::E], [-std::f32::consts::LN_2; 2]);
/// gm.reconfig_length(300);
/// assert_eq!(gm.l, 300);
/// # Ok::<(), mmhm::Error>(())
/// ```
#[derive(Clone, Debug)]
pub struct Profile {
    /// The alphabet.
    pub abc: Alphabet,
    /// Number of match states (model length).
    pub m: usize,
    /// The alignment mode.
    pub mode: Mode,
    /// The target length the N, C and J transitions are configured for.
    pub l: usize,
    /// Expected uses of J: 1 for multihit, 0 for unihit.
    pub nj: f32,
    /// Upper bound on the length of a hit, the model's `MAXL` ([`crate::Hmm::max_length`]).
    pub max_length: Option<usize>,
    /// Transition scores, nodes 0..M-1 (node 0 has only its `BM`).
    pub tsc: Vec<[f32; 8]>,
    /// Emission scores `[x][k][0 = match, 1 = insert]` for every digital code x and node 0..=M.
    pub rsc: Vec<f32>,
    /// Special-state scores `[E, N, J, C][LOOP, MOVE]`.
    pub xsc: [[f32; 2]; 4],
}

impl Profile {
    /// Match emission score of code `x` at node `k`.
    ///
    /// # Panics
    ///
    /// If `k > M` or `x` is not a code of the alphabet.
    #[inline]
    pub fn msc(&self, k: usize, x: usize) -> f32 {
        self.rsc[(x * (self.m + 1) + k) * 2]
    }

    /// Insert emission score of code `x` at node `k`.
    ///
    /// # Panics
    ///
    /// If `k > M` or `x` is not a code of the alphabet.
    #[inline]
    pub fn isc(&self, k: usize, x: usize) -> f32 {
        self.rsc[(x * (self.m + 1) + k) * 2 + 1]
    }

    /// `p7_ProfileConfig`: configure `hmm` against the null model `bg` for mode `mode` and target
    /// length `l`. hmmsearch uses `l = 100` (a placeholder until each target sets its length).
    /// Degenerate residues score the background-weighted mean of the residues they stand for.
    ///
    /// # Panics
    ///
    /// If `hmm` is inconsistent (`m` is 0, or its arrays are shorter than `m` implies), or `bg`
    /// has fewer residues than `hmm`'s alphabet.
    pub fn config(hmm: &Hmm, bg: &Bg, l: usize, mode: Mode) -> Profile {
        let m = hmm.m;
        let abc = hmm.alphabet;
        let (k, kp) = (abc.k(), abc.kp());
        let t = &hmm.t;
        let mut tsc = vec![[f32::NEG_INFINITY; 8]; m];

        // entry scores
        if mode.is_local() {
            // occ[k] / sum_i occ[i] * (M-i+1), log taken in double
            let occ = occupancy(hmm);
            let mut z = 0.0f32;
            for (kk, &o) in occ.iter().enumerate().skip(1) {
                z = ftz(z + ftz(o * (m - kk + 1) as i32 as f32));
            }
            for kk in 1..=m {
                tsc[kk - 1][ts::BM] = logf_via_double(ftz(occ[kk] / z));
            }
        } else {
            // glocal: left wing retraction, in log space; z is a float
            let mut z = to_f32(log(t[0][tr::MD] as f64));
            tsc[0][ts::BM] = to_f32(log(1.0 - t[0][tr::MD] as f64));
            for kk in 1..m {
                tsc[kk][ts::BM] = to_f32(z as f64 + log(t[kk][tr::DM] as f64));
                z = to_f32(z as f64 + log(t[kk][tr::DD] as f64));
            }
        }

        // transitions
        for kk in 1..m {
            let tp = &mut tsc[kk];
            let tk = &t[kk];
            tp[ts::MM] = logf_via_double(tk[tr::MM]);
            tp[ts::MI] = logf_via_double(tk[tr::MI]);
            tp[ts::MD] = logf_via_double(tk[tr::MD]);
            tp[ts::IM] = logf_via_double(tk[tr::IM]);
            tp[ts::II] = logf_via_double(tk[tr::II]);
            tp[ts::DM] = logf_via_double(tk[tr::DM]);
            tp[ts::DD] = logf_via_double(tk[tr::DD]);
        }

        // match emissions, with degenerate codes scored as expectations (esl_abc_FExpectScVec)
        let mut rsc = vec![f32::NEG_INFINITY; kp * (m + 1) * 2];
        let at = |x: usize, kk: usize| (x * (m + 1) + kk) * 2;
        let mut sc = vec![f32::NEG_INFINITY; kp];
        for kk in 1..=m {
            let mat = hmm.mat(kk);
            for x in 0..k {
                sc[x] = to_f32(log(ftz(mat[x]) as f64 / bg.f[x] as f64));
            }
            for x in k + 1..=kp - 3 {
                let mask = abc.degeneracy(x as u8);
                let mut result = 0.0f32;
                let mut denom = 0.0f32;
                for y in 0..k {
                    if mask & (1 << y) != 0 {
                        result = ftz(result + ftz(sc[y] * bg.f[y]));
                        denom = ftz(denom + bg.f[y]);
                    }
                }
                sc[x] = ftz(result / denom);
            }
            for (x, &v) in sc.iter().enumerate() {
                rsc[at(x, kk)] = v;
            }
        }

        // insert emissions: zero (background) for real residues at nodes 1..M-1
        for x in 0..kp {
            for kk in 1..m {
                rsc[at(x, kk) + 1] = 0.0;
            }
            rsc[at(x, m) + 1] = f32::NEG_INFINITY;
        }
        for kk in 1..=m {
            for x in [k, kp - 2, kp - 1] {
                rsc[at(x, kk) + 1] = f32::NEG_INFINITY;
            }
        }

        let mut p = Profile {
            abc,
            m,
            mode,
            l: 0,
            nj: 0.0,
            max_length: hmm.max_length,
            tsc,
            rsc,
            xsc: [[0.0; 2]; 4],
        };
        if mode.is_multihit() {
            p.set_multihit();
        } else {
            p.set_unihit();
        }
        p.reconfig_length(l);
        p
    }

    fn set_multihit(&mut self) {
        self.xsc[xs::E] = [NEG_LN2_F32, NEG_LN2_F32];
        self.nj = 1.0;
    }

    fn set_unihit(&mut self) {
        self.xsc[xs::E][xs::MOVE] = 0.0;
        self.xsc[xs::E][xs::LOOP] = f32::NEG_INFINITY;
        self.nj = 0.0;
    }

    /// `p7_ReconfigLength`: set the N, C and J transitions so they account for a target of
    /// length `l`.
    pub fn reconfig_length(&mut self, l: usize) {
        let (pmove, ploop) = length_probs(self.nj, l);
        let (lp, mv) = (logf_via_double(ploop), logf_via_double(pmove));
        for s in [xs::N, xs::C, xs::J] {
            self.xsc[s] = [lp, mv];
        }
        self.l = l;
    }

    /// `p7_ReconfigMultihit`: switch to multihit (E to C and E to J at 1/2 each, `nj` = 1)
    /// and reconfigure for target length `l`.
    pub fn reconfig_multihit(&mut self, l: usize) {
        self.set_multihit();
        self.reconfig_length(l);
    }

    /// `p7_ReconfigUnihit`: switch to unihit (E to C only, `nj` = 0) and reconfigure for
    /// target length `l`.
    pub fn reconfig_unihit(&mut self, l: usize) {
        self.set_unihit();
        self.reconfig_length(l);
    }
}

/// The N/C/J move and loop probabilities for target length `l`: `(2+nj) / (L+2+nj)` and its
/// complement, in float.
#[inline]
pub(crate) fn length_probs(nj: f32, l: usize) -> (f32, f32) {
    let pmove = ftz((2.0 + nj) / ((l as i32 as f32 + 2.0) + nj));
    (pmove, 1.0 - pmove)
}

/// `p7_hmm_CalculateOccupancy`: the probability of using each match state, nodes 0..=M. Each
/// step mixes float and double exactly as the C expression does.
fn occupancy(hmm: &Hmm) -> Vec<f32> {
    let t = &hmm.t;
    let mut occ = vec![0.0f32; hmm.m + 1];
    occ[1] = ftz(t[0][tr::MI] + t[0][tr::MM]);
    for k in 2..=hmm.m {
        let prev = occ[k - 1];
        let a = ftz(prev * ftz(t[k - 1][tr::MM] + t[k - 1][tr::MI]));
        let b = (1.0 - prev as f64) * t[k - 1][tr::DM] as f64;
        occ[k] = to_f32(a as f64 + b);
    }
    occ
}
