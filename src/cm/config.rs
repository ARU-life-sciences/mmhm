//! Configuring a model for search: local or glocal mode and the log-odds score tables, as
//! `cm_Configure()` (`cm_modelconfig.c`) and `CMLogoddsify()` (`cm.c`) compute them.
//!
//! [`configure`] turns a [`Cm`] as read into a [`Configured`] model for a search in a given
//! [`Mode`]; every search function takes both.
//!
//! Infernal keeps two copies of every score: float bits for CYK and integers scaled by
//! [`INTSCALE`] for Inside. Both are made here with Infernal's float/double arithmetic, so the
//! tables are bit-identical (checked with `dev/ref/cmref.c`). Loops index arrays as the C
//! does, and Infernal's truncated constants (`1.44269504` for log2(e)) are kept as written.

#![allow(clippy::needless_range_loop, clippy::approx_constant)]

use super::file::fsum;
use super::{Cm, IMPOSSIBLE, IMPOSSIBLE_D, INTSCALE, MAXCONNECT, NEG_INFTY, nd, st};
use crate::alphabet::Alphabet;
use crate::error::{Error, Result};

/// Size of the digital RNA alphabet with its special codes (Easel's `Kp`): the 4 residues, the
/// gap, 11 degenerate codes, the nonresidue `*` and the missing-data symbol `~`.
pub const KP: usize = 18;
const K: usize = 4;
const ABC: Alphabet = Alphabet::Rna;

/// Search mode: glocal (the whole model aligns to each hit) or local (hits may begin and end
/// inside the model).
///
/// Local is cmsearch's default; glocal is its `-g`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    /// The whole model aligns to each hit, with no local begins or ends (cmsearch `-g`).
    Glocal,
    /// Local begins and ends: a hit may cover part of the model (cmsearch's default).
    Local,
}

/// A model configured for search (Infernal's `CM_t` after `cm_Configure()`): the model,
/// localised in local mode, and its log-odds score tables.
///
/// Every score comes twice: in bits as `f32` (for CYK), and in bits times [`INTSCALE`],
/// rounded, as `i32` (the fields with an `i` prefix, for Inside). Impossible scores are
/// [`IMPOSSIBLE`] and [`NEG_INFTY`]. Per-state vectors are indexed by state, `0..cm.m`.
/// Made by [`configure`].
#[derive(Clone, Debug)]
pub struct Configured {
    /// The model; in local mode its transitions are rescaled for local ends.
    pub cm: Cm,
    /// The mode the model was configured for.
    pub mode: Mode,
    /// Maximum hit length in residues (the model's `W`).
    pub w: usize,
    /// Local begin probabilities (all 0 in glocal mode).
    pub begin: Vec<f32>,
    /// Local end probabilities (all 0 in glocal mode).
    pub end: Vec<f32>,
    /// Score in bits of the local-end state's self transition: the model's
    /// [`Cm::el_selfsc`], raised if needed so that `W` of them stay above [`IMPOSSIBLE`].
    pub el_selfsc: f32,
    /// `el_selfsc` as a scaled integer.
    pub iel_selfsc: i32,
    /// Transition scores in bits (log2 of the probabilities), `cnum` of them per state.
    pub tsc: Vec<[f32; MAXCONNECT]>,
    /// Transition scores as scaled integers.
    pub itsc: Vec<[i32; MAXCONNECT]>,
    /// Emission log-odds scores in bits: 4 for singlets, 16 (left*4+right) for pairs.
    pub esc: Vec<[f32; 16]>,
    /// Emission log-odds scores as scaled integers.
    pub iesc: Vec<[i32; 16]>,
    /// Emission scores for every digital residue (`oesc`): `KP` per singlet state, `KP*KP`
    /// (left*KP+right) per pair state, none for other states.
    pub oesc: Vec<Vec<f32>>,
    /// `oesc` as scaled integers.
    pub ioesc: Vec<Vec<i32>>,
    /// Marginal left emission scores in bits for every digital residue, used by truncated
    /// alignment: a pair state's left residue summed over the right one.
    pub lmesc: Vec<[f32; KP]>,
    /// Marginal right emission scores in bits for every digital residue, used by truncated
    /// alignment.
    pub rmesc: Vec<[f32; KP]>,
    /// `lmesc` as scaled integers.
    pub ilmesc: Vec<[i32; KP]>,
    /// `rmesc` as scaled integers.
    pub irmesc: Vec<[i32; KP]>,
    /// Local begin scores in bits, from the root into each state ([`IMPOSSIBLE`] where there
    /// is none, and everywhere in glocal mode).
    pub beginsc: Vec<f32>,
    /// Local end scores in bits, from each state into the local end state.
    pub endsc: Vec<f32>,
    /// `beginsc` as scaled integers.
    pub ibeginsc: Vec<i32>,
    /// `endsc` as scaled integers.
    pub iendsc: Vec<i32>,
}

impl Configured {
    /// True in local mode (`CMH_LOCAL_BEGIN`).
    pub fn local(&self) -> bool {
        self.mode == Mode::Local
    }
}

/// `sreLOG2`: log2 in double, `IMPOSSIBLE` for zero.
#[inline]
pub fn sre_log2(x: f64) -> f64 {
    if x > 0.0 {
        x.ln() * 1.44269504
    } else {
        IMPOSSIBLE_D
    }
}

/// `sreEXP2`.
#[inline]
pub fn sre_exp2(x: f64) -> f64 {
    (x * 0.69314718).exp()
}

/// `Prob2Score`: a probability to a scaled integer log-odds score, rounded to nearest.
#[inline]
pub fn prob2score(p: f32, null: f32) -> i32 {
    if p == 0.0 {
        NEG_INFTY
    } else {
        (0.5 + INTSCALE as f64 * sre_log2((p / null) as f64)).floor() as i32
    }
}

/// `Scorify`: a scaled integer score back to bits.
#[inline]
pub fn scorify(sc: i32) -> f32 {
    if sc == NEG_INFTY {
        IMPOSSIBLE
    } else {
        sc as f32 / INTSCALE
    }
}

/// `esl_abc_FExpectScore`: expected score of degenerate residue `x`.
fn fexpect(x: u8, sc: &[f32], p: &[f32; 4]) -> f32 {
    if !ABC.is_residue(x) {
        return 0.0;
    }
    let mask = ABC.degeneracy(x);
    let mut result = 0.0f32;
    let mut denom = 0.0f32;
    for i in 0..K {
        if mask & (1 << i) != 0 {
            result += sc[i] * p[i];
            denom += p[i];
        }
    }
    result / denom
}

/// `esl_abc_IExpectScore`.
pub(crate) fn iexpect(x: u8, sc: &[i32], p: &[f32; 4]) -> i32 {
    if !ABC.is_residue(x) {
        return 0;
    }
    let mask = ABC.degeneracy(x);
    let mut result = 0.0f32;
    let mut denom = 0.0f32;
    for i in 0..K {
        if mask & (1 << i) != 0 {
            result += sc[i] as f32 * p[i];
            denom += p[i];
        }
    }
    result /= denom;
    if result < 0.0 {
        (result as f64 - 0.5) as i32
    } else {
        (result as f64 + 0.5) as i32
    }
}

/// `esl_abc_FAvgScore`: mean score over the residues `x` stands for.
pub(crate) fn favg(x: u8, sc: &[f32]) -> f32 {
    if !ABC.is_residue(x) {
        return 0.0;
    }
    let mask = ABC.degeneracy(x);
    let mut result = 0.0f32;
    for i in 0..K {
        if mask & (1 << i) != 0 {
            result += sc[i];
        }
    }
    result / ABC.ndegen(x) as f32
}

/// `esl_abc_FCount(abc, ct, x, 1.)` into a zeroed vector.
pub(crate) fn fcount(x: u8) -> [f32; 4] {
    let mut ct = [0.0f32; 4];
    if ABC.is_canonical(x) {
        ct[x as usize] += 1.0;
    } else if x == ABC.gap() || x == ABC.missing() || x == ABC.nonresidue() {
    } else {
        let mask = ABC.degeneracy(x);
        let w = 1.0f32 / ABC.ndegen(x) as f32;
        for y in 0..K {
            if mask & (1 << y) != 0 {
                ct[y] += w;
            }
        }
    }
    ct
}

/// `cm_CalculateLocalBeginProbs` and `cm_localize`: local begins and ends.
fn localize(cm: &mut Cm, begin: &mut [f32], end: &mut [f32]) {
    let p_start = cm.pbegin;
    let p_exit = cm.pend;
    let starts = |t: u8| matches!(t, nd::MATP | nd::MATL | nd::MATR | nd::BIF);
    let nstarts = (2..cm.nodes).filter(|&n| starts(cm.ndtype[n])).count();
    begin.iter_mut().for_each(|b| *b = 0.0);
    begin[cm.nodemap[1]] = (1.0 - p_start as f64) as f32;
    let p = p_start / nstarts as f32;
    for n in 2..cm.nodes {
        if starts(cm.ndtype[n]) {
            begin[cm.nodemap[n]] = p;
        }
    }
    let n0 = cm.cnum[0] as usize;
    cm.t[0][..n0].iter_mut().for_each(|x| *x = 0.0);

    let exits = |n: usize| {
        matches!(
            cm.ndtype[n],
            nd::MATP | nd::MATL | nd::MATR | nd::BEGL | nd::BEGR
        ) && cm.ndtype[n + 1] != nd::END
    };
    let nexits = (1..cm.nodes).filter(|&n| exits(n)).count();
    end.iter_mut().for_each(|e| *e = 0.0);
    for n in 1..cm.nodes {
        if exits(n) {
            let v = cm.nodemap[n];
            end[v] = p_exit / nexits as f32;
            let c = cm.cnum[v] as usize;
            let mut denom = fsum(&cm.t[v][..c]);
            denom += end[v];
            let scale = (1.0 / denom as f64) as f32;
            cm.t[v][..c].iter_mut().for_each(|x| *x *= scale);
        }
    }
}

/// Configures `cm` for a search in `mode`, as `cm_Configure()` does: in local mode, local
/// begins and ends (`pbegin`, `pend`), then the log-odds score tables in bits and scaled
/// integers.
///
/// The CP9 HMM for HMM bands and the truncated-begin penalties, which `cm_Configure()` also
/// makes, are made by the search from the model as read ([`crate::cm::search`]). `betas`, if
/// given, are the CYK filter's and the final stage's query-dependent band betas the search
/// needs (`--fbeta`, `--beta`; cmsearch `--nohmm` needs `(1e-7, 1e-15)`): the bands stored in
/// the file must have been computed with them, as they are not recomputed. The model itself
/// is cloned, not changed.
///
/// # Errors
///
/// [`Error::Input`] if `betas` differ from the betas of the bands stored with the model
/// ([`Cm::beta1`], [`Cm::beta2`]).
///
/// # Examples
///
/// ```
/// use mmhm::cm::{Mode, config::configure, read_cms};
///
/// # fn main() -> mmhm::Result<()> {
/// # let path = "tests/data/cm/tRNA.c.cm";
/// let cm = read_cms(path)?.remove(0);
/// let c = configure(&cm, Mode::Local, None)?;
/// assert!(c.local());
/// assert_eq!(c.tsc.len(), cm.m);
///
/// // the file's bands were computed with beta 1e-7 and 1e-15, as cmsearch --nohmm needs
/// assert!(configure(&cm, Mode::Glocal, Some((1e-7, 1e-15))).is_ok());
/// assert!(configure(&cm, Mode::Glocal, Some((1e-6, 1e-15))).is_err());
/// # Ok(())
/// # }
/// ```
pub fn configure(cm: &Cm, mode: Mode, betas: Option<(f64, f64)>) -> Result<Configured> {
    if let Some((b1, b2)) = betas
        && ((cm.beta1 - b1).abs() > 1e-20 || (cm.beta2 - b2).abs() > 1e-20)
    {
        {
            return Err(Error::Input(format!(
                "model {}: its bands were computed with beta {:e} and {:e}, not {b1:e} and {b2:e}; recomputing bands is not supported yet",
                cm.name, cm.beta1, cm.beta2
            )));
        }
    }
    let mut cm = cm.clone();
    let m = cm.m;
    let mut begin = vec![0.0f32; m];
    let mut end = vec![0.0f32; m];
    if mode == Mode::Local {
        localize(&mut cm, &mut begin, &mut end);
    }
    let w = cm.w;
    let mut el_selfsc = cm.el_selfsc;
    if ((el_selfsc * w as f32) as f64) < IMPOSSIBLE_D {
        el_selfsc = (IMPOSSIBLE_D / (w + 1) as f64) as f32;
    }

    // CMLogoddsify
    let null = cm.null;
    let mut tsc = vec![[0.0f32; MAXCONNECT]; m];
    let mut itsc = vec![[0i32; MAXCONNECT]; m];
    let mut esc = vec![[0.0f32; 16]; m];
    let mut iesc = vec![[0i32; 16]; m];
    let mut lmesc = vec![[0.0f32; KP]; m];
    let mut rmesc = vec![[0.0f32; KP]; m];
    let mut ilmesc = vec![[0i32; KP]; m];
    let mut irmesc = vec![[0i32; KP]; m];
    let mut beginsc = vec![0.0f32; m];
    let mut endsc = vec![0.0f32; m];
    let mut ibeginsc = vec![0i32; m];
    let mut iendsc = vec![0i32; m];
    let (gap, nonres, missing) = (K, KP - 2, KP - 1);
    for v in 0..m {
        for i in [gap, nonres, missing] {
            lmesc[v][i] = IMPOSSIBLE;
            rmesc[v][i] = IMPOSSIBLE;
            ilmesc[v][i] = NEG_INFTY;
            irmesc[v][i] = NEG_INFTY;
        }
        let t = cm.sttype[v];
        if t != st::B && t != st::E {
            for x in 0..cm.cnum[v] as usize {
                tsc[v][x] = sre_log2(cm.t[v][x] as f64) as f32;
                itsc[v][x] = prob2score(cm.t[v][x], 1.0);
            }
        }
        match t {
            st::MP => {
                for x in 0..K {
                    for y in 0..K {
                        let p = cm.e[v][x * K + y];
                        let nxy = null[x] * null[y];
                        esc[v][x * K + y] = sre_log2((p / nxy) as f64) as f32;
                        iesc[v][x * K + y] = prob2score(p, nxy);
                        lmesc[v][x] += p;
                        rmesc[v][y] += p;
                    }
                }
                for x in 0..K {
                    ilmesc[v][x] = prob2score(lmesc[v][x], null[x]);
                    irmesc[v][x] = prob2score(rmesc[v][x], null[x]);
                    lmesc[v][x] = sre_log2((lmesc[v][x] / null[x]) as f64) as f32;
                    rmesc[v][x] = sre_log2((rmesc[v][x] / null[x]) as f64) as f32;
                }
                expect_vecs(&mut lmesc[v], &mut ilmesc[v], &null);
                expect_vecs(&mut rmesc[v], &mut irmesc[v], &null);
            }
            st::ML | st::MR | st::IL | st::IR => {
                for x in 0..K {
                    esc[v][x] = sre_log2((cm.e[v][x] / null[x]) as f64) as f32;
                    iesc[v][x] = prob2score(cm.e[v][x], null[x]);
                }
                let left = matches!(t, st::ML | st::IL);
                for x in 0..K {
                    if left {
                        lmesc[v][x] = esc[v][x];
                        ilmesc[v][x] = iesc[v][x];
                        rmesc[v][x] = 0.0;
                        irmesc[v][x] = 0;
                    } else {
                        lmesc[v][x] = 0.0;
                        ilmesc[v][x] = 0;
                        rmesc[v][x] = esc[v][x];
                        irmesc[v][x] = iesc[v][x];
                    }
                }
                let (sc, isc, zero, izero) = if left {
                    (&mut lmesc[v], &mut ilmesc[v], &mut rmesc[v], &mut irmesc[v])
                } else {
                    (&mut rmesc[v], &mut irmesc[v], &mut lmesc[v], &mut ilmesc[v])
                };
                expect_vecs(sc, isc, &null);
                for x in K + 1..=KP - 3 {
                    zero[x] = 0.0;
                    izero[x] = 0;
                }
            }
            _ => {}
        }
        beginsc[v] = sre_log2(begin[v] as f64) as f32;
        ibeginsc[v] = prob2score(begin[v], 1.0);
        endsc[v] = sre_log2(end[v] as f64) as f32;
        iendsc[v] = prob2score(end[v], 1.0);
    }
    let iel_selfsc = prob2score(sre_exp2(el_selfsc as f64) as f32, 1.0);

    // FCalcOptimizedEmitScores and ICopyOptimizedEmitScoresFromFloats
    let counts: Vec<[f32; 4]> = (0..KP as u8).map(fcount).collect();
    let mut oesc = vec![Vec::new(); m];
    let mut ioesc = vec![Vec::new(); m];
    let round = |x: f32| (0.5 + (INTSCALE * x) as f64).floor() as i32;
    for v in 0..m {
        match cm.sttype[v] {
            st::IL | st::ML | st::IR | st::MR => {
                let mut o = vec![0.0f32; KP];
                let mut io = vec![0i32; KP];
                o[..K].copy_from_slice(&esc[v][..K]);
                io[..K].copy_from_slice(&iesc[v][..K]);
                o[gap] = IMPOSSIBLE;
                io[gap] = NEG_INFTY;
                for a in K + 1..KP - 1 {
                    o[a] = favg(a as u8, &esc[v][..K]);
                    io[a] = round(o[a]);
                }
                o[missing] = IMPOSSIBLE;
                io[missing] = NEG_INFTY;
                oesc[v] = o;
                ioesc[v] = io;
            }
            st::MP => {
                let e = &esc[v];
                let mut o = vec![IMPOSSIBLE; KP * KP];
                let mut io = vec![NEG_INFTY; KP * KP];
                for a in 0..K {
                    for b in 0..K {
                        o[a * KP + b] = e[a * K + b];
                        io[a * KP + b] = iesc[v][a * K + b];
                    }
                }
                for a in K + 1..KP - 1 {
                    let left = &counts[a];
                    for b in 0..K {
                        let mut sc = 0.0f32;
                        for l in 0..K {
                            sc += e[l * K + b] * left[l];
                        }
                        o[a * KP + b] = sc;
                    }
                }
                for a in 0..K {
                    for b in K + 1..KP - 1 {
                        let right = &counts[b];
                        let mut sc = 0.0f32;
                        for r in 0..K {
                            sc += e[a * K + r] * right[r];
                        }
                        o[a * KP + b] = sc;
                    }
                }
                for a in K + 1..KP - 1 {
                    for b in K + 1..KP - 1 {
                        let (left, right) = (&counts[a], &counts[b]);
                        let mut sc = 0.0f32;
                        for l in 0..K {
                            for r in 0..K {
                                sc += e[l * K + r] * left[l] * right[r];
                            }
                        }
                        o[a * KP + b] = sc;
                    }
                }
                for a in 0..KP - 1 {
                    for b in 0..KP - 1 {
                        let canon = a < K && b < K;
                        let degen = a != K && b != K;
                        if !canon && degen {
                            io[a * KP + b] = round(o[a * KP + b]);
                        }
                    }
                }
                oesc[v] = o;
                ioesc[v] = io;
            }
            _ => {}
        }
    }

    Ok(Configured {
        cm,
        mode,
        w,
        begin,
        end,
        el_selfsc,
        iel_selfsc,
        tsc,
        itsc,
        esc,
        iesc,
        oesc,
        ioesc,
        lmesc,
        rmesc,
        ilmesc,
        irmesc,
        beginsc,
        endsc,
        ibeginsc,
        iendsc,
    })
}

/// `esl_abc_FExpectScVec` and `esl_abc_IExpectScVec`: fill the degenerate residues' scores.
fn expect_vecs(sc: &mut [f32; KP], isc: &mut [i32; KP], null: &[f32; 4]) {
    for x in K + 1..=KP - 3 {
        sc[x] = fexpect(x as u8, &sc[..], null);
    }
    for x in K + 1..=KP - 3 {
        isc[x] = iexpect(x as u8, &isc[..], null);
    }
}
