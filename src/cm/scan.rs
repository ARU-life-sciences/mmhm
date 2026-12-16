//! Scanning a sequence with a CM: Infernal's `FastCYKScan()` and `FastIInsideScan()`
//! (`cm_dpsearch.c`), with either set of query-dependent bands or none, null3 score
//! correction and greedy hit reporting (`ReportHitsGreedily()`, `cm_mx.c`).
//!
//! Both scanners are one routine here, generic over the score semiring: CYK takes the maximum
//! of float scores, Inside the log-sum of scaled integer scores (`ILogsum`). Each cell combines
//! its terms in Infernal's order, case by case, because the integer log-sum is not associative.
//! The matrix rolls as Infernal's does (two rows of `alpha`, `W+1` rows for BEGL_S states), and
//! cells outside a state's bands keep whatever an earlier row left there, as in Infernal: the
//! bands of a state and its children need not agree, and such cells are read.

#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use std::collections::BTreeMap;
use std::sync::OnceLock;

use super::config::{Configured, KP, scorify, sre_exp2, sre_log2};
use super::file::fnorm;
use super::{IMPOSSIBLE, INTSCALE, MAXCONNECT, NEG_INFTY, not_impossible, sid, st};
use super::{state_delta, state_right_delta};
use crate::alphabet::Alphabet;

/// Size of the log-sum tables (`LOGSUM_TBL`).
const LOGSUM_TBL: usize = 23000;

fn ilogsum_table() -> &'static [i32] {
    static T: OnceLock<Vec<i32>> = OnceLock::new();
    T.get_or_init(|| {
        (0..LOGSUM_TBL)
            .map(|i| {
                let x = sre_log2(1.0 + sre_exp2(-(i as f64) / INTSCALE as f64));
                (INTSCALE as f64 * x).round_ties_even() as i32
            })
            .collect()
    })
}

fn flogsum_table() -> &'static [f32] {
    static T: OnceLock<Vec<f32>> = OnceLock::new();
    T.get_or_init(|| {
        (0..LOGSUM_TBL)
            .map(|i| sre_log2(1.0 + sre_exp2(-(i as f64) / INTSCALE as f64)) as f32)
            .collect()
    })
}

/// `ILogsum`: log2(2^a + 2^b) in scaled integers, from a table.
#[inline]
pub fn ilogsum(s1: i32, s2: i32) -> i32 {
    let max = NEG_INFTY.max(s1.max(s2));
    let min = s1.min(s2);
    if min <= NEG_INFTY {
        return max;
    }
    let diff = max.wrapping_sub(min);
    if !(0..LOGSUM_TBL as i32).contains(&diff) {
        max
    } else {
        max + ilogsum_table()[diff as usize]
    }
}

/// `LogSum2`: log2(2^a + 2^b) in floats, from a table.
#[inline]
pub fn logsum2(s1: f32, s2: f32) -> f32 {
    let max = if s1 > s2 { s1 } else { s2 };
    let min = if s1 < s2 { s1 } else { s2 };
    if min == f32::NEG_INFINITY || (max - min) >= 23.0 {
        max
    } else {
        max + flogsum_table()[((max - min) * INTSCALE) as i32 as usize]
    }
}

/// `ScoreCorrectionNull3`: the null3 bit-score correction for a hit of length `len` with
/// residue composition `comp`.
pub fn null3_correction(null: &[f32; 4], comp: &[f32; 4], len: usize, omega: f32) -> f32 {
    let mut score = 0.0f32;
    for a in 0..4 {
        let t = sre_log2((comp[a] / null[a]) as f64) * comp[a] as f64 * len as f64;
        score = (score as f64 + t) as f32;
    }
    score = (score as f64 + sre_log2(omega as f64)) as f32;
    logsum2(0.0, score)
}

/// `ScoreCorrectionNull3CompUnknown`: null3 for the residues `dsq` (digital).
pub fn null3_of_seq(null: &[f32; 4], dsq: &[u8], omega: f32) -> f32 {
    let mut freq = [0.0f32; 4];
    for &x in dsq {
        fcount(&mut freq, x);
    }
    fnorm(&mut freq);
    null3_correction(null, &freq, dsq.len(), omega)
}

/// `esl_abc_FCount(abc, ct, x, 1.)` for a nucleic residue (not a gap).
pub fn fcount(ct: &mut [f32; 4], x: u8) {
    let abc = Alphabet::Rna;
    if abc.is_canonical(x) {
        ct[x as usize] += 1.0;
    } else if x != abc.missing() && x != abc.nonresidue() && x != abc.gap() {
        let mask = abc.degeneracy(x);
        let w = 1.0f32 / abc.ndegen(x) as f32;
        for y in 0..4 {
            if mask & (1 << y) != 0 {
                ct[y] += w;
            }
        }
    }
}

/// `esl_abc_DCount(abc, ct, x, 1.)` for a nucleic residue (not a gap).
fn dcount(ct: &mut [f64; 4], x: u8) {
    let abc = Alphabet::Rna;
    if abc.is_canonical(x) {
        ct[x as usize] += 1.0;
    } else if x != abc.missing() && x != abc.nonresidue() && x != abc.gap() {
        let mask = abc.degeneracy(x);
        let w = 1.0f64 / abc.ndegen(x) as f64;
        for y in 0..4 {
            if mask & (1 << y) != 0 {
                ct[y] += w;
            }
        }
    }
}

/// Which bands a scan uses (`SMX_NOQDB`, `SMX_QDB1_TIGHT`, `SMX_QDB2_LOOSE`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bands {
    None = 0,
    Tight = 1,
    Loose = 2,
}

/// Per-model scan data (`CM_SCAN_MX` without its matrices): the d bands of every state for
/// end positions 1..=W (`dnAAA`/`dxAAA`) and the initial cell scores (`FCalcInitDPScores`,
/// `ICalcInitDPScores`).
pub struct ScanModel {
    /// `smx->W`, the model's window.
    pub w: usize,
    m: usize,
    /// `[bands][j * m + v]` for j in 0..=W (row 0 unused).
    dn: [Vec<i32>; 3],
    dx: [Vec<i32>; 3],
    finit: Vec<f32>,
    iinit: Vec<i32>,
    /// Each BEGL_S state's slot in the BEGL matrix.
    begl_slot: Vec<usize>,
    nbegl: usize,
}

impl ScanModel {
    pub fn new(c: &Configured) -> ScanModel {
        let cm = &c.cm;
        let (m, w) = (cm.m, c.w);
        let wi = w as i32;
        let mut dn: [Vec<i32>; 3] = Default::default();
        let mut dx: [Vec<i32>; 3] = Default::default();
        for b in 0..3 {
            dn[b] = vec![0; (w + 1) * m];
            dx[b] = vec![0; (w + 1) * m];
        }
        for j in 1..=w {
            for v in 0..m {
                let lo = if cm.sttype[v] == st::MP { 2 } else { 1 };
                let k = j * m + v;
                dn[0][k] = lo.min(wi);
                dn[1][k] = cm.dmin1[v].max(lo).min(wi);
                dn[2][k] = cm.dmin2[v].max(lo).min(wi);
                dx[0][k] = j as i32;
                dx[1][k] = (j as i32).min(cm.dmax1[v].min(wi));
                dx[2][k] = (j as i32).min(cm.dmax2[v].min(wi));
            }
        }
        let mut finit = vec![IMPOSSIBLE; m * (w + 1)];
        let mut iinit = vec![NEG_INFTY; m * (w + 1)];
        for v in 0..m {
            if not_impossible(c.endsc[v]) {
                for d in 0..=w {
                    finit[v * (w + 1) + d] = c.el_selfsc * d as f32 + c.endsc[v];
                }
            }
            if c.iendsc[v] != NEG_INFTY {
                for d in 0..=w {
                    iinit[v * (w + 1) + d] = c
                        .iel_selfsc
                        .wrapping_mul(d as i32)
                        .wrapping_add(c.iendsc[v]);
                }
            }
        }
        let mut begl_slot = vec![usize::MAX; m];
        let mut nbegl = 0;
        for v in 0..m {
            if cm.stid[v] == sid::BEGL_S {
                begl_slot[v] = nbegl;
                nbegl += 1;
            }
        }
        ScanModel {
            w,
            m,
            dn,
            dx,
            finit,
            iinit,
            begl_slot,
            nbegl,
        }
    }
}

/// A hit found by a scan, in the scanned sequence's coordinates (1-based, start <= stop).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ScanHit {
    pub start: i64,
    pub stop: i64,
    /// Root state of the best parse: 0, or the state of a local begin.
    pub root: i32,
    pub score: f32,
}

/// What a scan found: hits with overlaps removed, best first, and the best score of any
/// subsequence (`ret_sc`, before null3).
#[derive(Clone, Debug)]
pub struct Scan {
    pub hits: Vec<ScanHit>,
    pub best: f32,
}

/// Options of one scan.
#[derive(Clone, Copy, Debug)]
pub struct ScanOpts {
    pub bands: Bands,
    /// Report hits scoring at least this (bits, after null3).
    pub cutoff: f32,
    pub null3: bool,
}

/// The score semiring of a scanner.
trait Semiring {
    type T: Copy + PartialOrd + std::fmt::Debug;
    const IMP: Self::T;
    const ZERO: Self::T;
    /// Combine two path scores: max for CYK, log-sum for Inside.
    fn plus(a: Self::T, b: Self::T) -> Self::T;
    fn add(a: Self::T, b: Self::T) -> Self::T;
    #[inline(always)]
    fn max(a: Self::T, b: Self::T) -> Self::T {
        if a > b { a } else { b }
    }
    fn bits(x: Self::T) -> f32;
    fn tsc(c: &Configured, v: usize) -> &[Self::T; MAXCONNECT];
    fn esc(c: &Configured, v: usize) -> &[Self::T];
    fn has_begin(c: &Configured, v: usize) -> bool;
    fn beginsc(c: &Configured, v: usize) -> Self::T;
    fn endsc(c: &Configured, v: usize) -> Self::T;
    fn init(sm: &ScanModel) -> &[Self::T];
}

struct Cyk;
struct Inside;

impl Semiring for Cyk {
    type T = f32;
    const IMP: f32 = IMPOSSIBLE;
    const ZERO: f32 = 0.0;
    #[inline(always)]
    fn plus(a: f32, b: f32) -> f32 {
        if a > b { a } else { b }
    }
    #[inline(always)]
    fn add(a: f32, b: f32) -> f32 {
        a + b
    }
    fn bits(x: f32) -> f32 {
        x
    }
    #[inline(always)]
    fn tsc(c: &Configured, v: usize) -> &[f32; MAXCONNECT] {
        &c.tsc[v]
    }
    #[inline(always)]
    fn esc(c: &Configured, v: usize) -> &[f32] {
        &c.oesc[v]
    }
    fn has_begin(c: &Configured, v: usize) -> bool {
        not_impossible(c.beginsc[v])
    }
    fn beginsc(c: &Configured, v: usize) -> f32 {
        c.beginsc[v]
    }
    fn endsc(c: &Configured, v: usize) -> f32 {
        c.endsc[v]
    }
    fn init(sm: &ScanModel) -> &[f32] {
        &sm.finit
    }
}

impl Semiring for Inside {
    type T = i32;
    const IMP: i32 = NEG_INFTY;
    const ZERO: i32 = 0;
    #[inline(always)]
    fn plus(a: i32, b: i32) -> i32 {
        ilogsum(a, b)
    }
    #[inline(always)]
    fn add(a: i32, b: i32) -> i32 {
        a.wrapping_add(b)
    }
    fn bits(x: i32) -> f32 {
        scorify(x)
    }
    #[inline(always)]
    fn tsc(c: &Configured, v: usize) -> &[i32; MAXCONNECT] {
        &c.itsc[v]
    }
    #[inline(always)]
    fn esc(c: &Configured, v: usize) -> &[i32] {
        &c.ioesc[v]
    }
    fn has_begin(c: &Configured, v: usize) -> bool {
        c.ibeginsc[v] != NEG_INFTY
    }
    fn beginsc(c: &Configured, v: usize) -> i32 {
        c.ibeginsc[v]
    }
    fn endsc(c: &Configured, v: usize) -> i32 {
        c.iendsc[v]
    }
    fn init(sm: &ScanModel) -> &[i32] {
        &sm.iinit
    }
}

/// CYK scan of residues `i0..=j0` (1-based) of `dsq` (digital, residue p at `dsq[p-1]`).
pub fn cyk_scan(
    c: &Configured,
    sm: &ScanModel,
    dsq: &[u8],
    i0: i64,
    j0: i64,
    o: &ScanOpts,
) -> Scan {
    scan::<Cyk>(c, sm, dsq, i0, j0, o)
}

/// Inside scan; see [`cyk_scan`].
pub fn inside_scan(
    c: &Configured,
    sm: &ScanModel,
    dsq: &[u8],
    i0: i64,
    j0: i64,
    o: &ScanOpts,
) -> Scan {
    scan::<Inside>(c, sm, dsq, i0, j0, o)
}

/// One cell's sum over a state's children and its initial (local end) score, in the order of
/// Infernal's `switch (cnum)`; `None` for child counts it has no case for. `a(k)` is the
/// child `k` term (alpha + transition).
#[inline(always)]
fn children<S: Semiring>(cnum: usize, a: impl Fn(usize) -> S::T, iv: S::T) -> Option<S::T> {
    let p = S::plus;
    Some(match cnum {
        3 => p(p(p(a(2), a(1)), iv), a(0)),
        6 => p(p(p(p(p(p(a(5), iv), a(4)), a(3)), a(2)), a(1)), a(0)),
        4 => p(p(p(p(a(3), a(2)), iv), a(1)), a(0)),
        5 => p(p(p(p(p(a(4), a(3)), iv), a(1)), a(2)), a(0)),
        2 => p(p(a(1), iv), a(0)),
        _ => return None,
    })
}

fn scan<S: Semiring>(
    c: &Configured,
    sm: &ScanModel,
    dsq: &[u8],
    i0: i64,
    j0: i64,
    o: &ScanOpts,
) -> Scan {
    if j0 < i0 {
        return Scan {
            hits: Vec::new(),
            best: IMPOSSIBLE,
        };
    }
    let cm = &c.cm;
    let m = sm.m;
    let swl = sm.w; // smx->W
    let w1 = swl + 1; // row width of the matrices
    let l = (j0 - i0 + 1) as usize;
    let w = swl.min(l); // W
    let bi = o.bands as usize;
    let (dmin, dmax): (&[i32], &[i32]) = match o.bands {
        Bands::None => (&[], &[]),
        Bands::Tight => (&cm.dmin1, &cm.dmax1),
        Bands::Loose => (&cm.dmin2, &cm.dmax2),
    };
    let banded = o.bands != Bands::None;
    let init = S::init(sm);
    let res = |p: i64| dsq[(p - 1) as usize] as usize;
    let nbegl = sm.nbegl;
    let ax = |row: usize, v: usize| (row * m + v) * w1;
    let bx = |row: usize, slot: usize| (row * nbegl + slot) * w1;

    // cm_scan_mx_InitializeFloats / InitializeIntegers
    let mut alpha = vec![S::IMP; 2 * m * w1];
    let mut begl = vec![S::IMP; w1 * nbegl * w1];
    for v in (0..m).rev() {
        let t = cm.sttype[v];
        let y = cm.cfirst[v] as usize;
        let tsc = S::tsc(c, v);
        if cm.stid[v] != sid::BEGL_S {
            if t == st::E {
                alpha[ax(0, v)] = S::ZERO;
                alpha[ax(1, v)] = S::ZERO;
            } else if t == st::S || t == st::D {
                let mut x = S::endsc(c, v);
                for k in 0..cm.cnum[v] as usize {
                    x = S::max(x, S::add(alpha[ax(0, y + k)], tsc[k]));
                }
                alpha[ax(0, v)] = S::max(x, S::IMP);
            } else if t == st::B {
                let (wv, yv) = (y, cm.cnum[v] as usize);
                alpha[ax(0, v)] = S::add(begl[bx(0, sm.begl_slot[wv])], alpha[ax(0, yv)]);
            }
            alpha[ax(1, v)] = alpha[ax(0, v)];
        } else {
            let mut x = S::endsc(c, v);
            for k in 0..cm.cnum[v] as usize {
                x = S::max(x, S::add(alpha[ax(0, y + k)], tsc[k]));
            }
            let x = S::max(x, S::IMP);
            for j in 0..=swl {
                begl[bx(j, sm.begl_slot[v])] = x;
            }
        }
    }

    let mut sc_v = vec![S::IMP; w + 1];
    let mut jp_wa = vec![usize::MAX; w + 1];
    let mut bestsc = vec![IMPOSSIBLE; w + 1];
    let mut bestr = vec![0i32; w + 1];
    let mut act = if o.null3 {
        vec![[0.0f64; 4]; w + 1]
    } else {
        Vec::new()
    };
    let mut tmp: Vec<ScanHit> = Vec::new();
    let mut best = IMPOSSIBLE;

    for j in i0..=j0 {
        let jp_g = (j - i0 + 1) as usize;
        let cur = (j % 2) as usize;
        let prv = ((j - 1) % 2) as usize;
        let row = jp_g.min(w);
        let dna = &sm.dn[bi][row * m..(row + 1) * m];
        let dxa = &sm.dx[bi][row * m..(row + 1) * m];
        for d in 0..=w {
            let x = j - d as i64;
            jp_wa[d] = if x >= 0 {
                (x as usize) % (w + 1)
            } else {
                usize::MAX
            };
        }
        if o.null3 {
            let prev = act[(jp_g - 1) % (w + 1)];
            let a = &mut act[jp_g % (w + 1)];
            *a = prev;
            dcount(a, res(j) as u8);
        }
        let dj = res(j);
        for v in (1..m).rev() {
            let t = cm.sttype[v];
            if t == st::E {
                continue;
            }
            let is_begl = cm.stid[v] == sid::BEGL_S;
            let jp_v = if is_begl { (j as usize) % (w + 1) } else { cur };
            let jp_y = if state_right_delta(t) > 0 { prv } else { cur };
            let sd = state_delta(t);
            let cnum = cm.cnum[v] as usize;
            let (dn, dx) = (dna[v], dxa[v]);
            if dn > dx {
                continue;
            }
            let (dn, dx) = (dn as usize, dx as usize);
            let esc_v = S::esc(c, v);
            let tsc = S::tsc(c, v);
            let iv = &init[v * w1..(v + 1) * w1];
            let y = cm.cfirst[v] as usize;
            if t == st::B {
                let (wv, yv) = (y, cm.cnum[v] as usize);
                let slot = sm.begl_slot[wv];
                let ay = ax(jp_y, yv);
                let vb = ax(jp_v, v);
                for d in dn..=dx {
                    let (kmin, kmax) = if banded {
                        let dn_y = dmin[yv].min(swl as i32);
                        let dx_y = dmax[yv].min(swl as i32);
                        let dn_w = dmin[wv].min(swl as i32);
                        let dx_w = dmax[wv].min(swl as i32);
                        (0.max(dn_y.max(d as i32 - dx_w)), dx_y.min(d as i32 - dn_w))
                    } else {
                        (0, d as i32)
                    };
                    let mut sc = iv[d - sd];
                    for k in kmin..=kmax {
                        let k = k as usize;
                        let l = begl[bx(jp_wa[k], slot) + d - k];
                        sc = S::plus(sc, S::add(l, alpha[ay + k]));
                    }
                    alpha[vb + d] = sc;
                }
            } else if is_begl {
                let slot = sm.begl_slot[v];
                let ay = ax(jp_y, y);
                let vb = bx(jp_v, slot);
                for d in dn..=dx {
                    let mut sc = iv[d - sd];
                    for k in 0..cnum {
                        sc = S::plus(sc, S::add(alpha[ay + k * w1 + d - sd], tsc[k]));
                    }
                    begl[vb + d] = sc;
                }
            } else if t == st::IL || t == st::IR {
                // computed and stored d by d: an IL state is its own first child, and reads
                // its cell at d-1 of this row
                let ay = ax(jp_y, y);
                let vb = ax(jp_v, v);
                let esc_j = esc_v[dj];
                for d in dn..=dx {
                    let dp = d - sd;
                    let a = |k: usize| S::add(alpha[ay + k * w1 + dp], tsc[k]);
                    if let Some(sc) = children::<S>(cnum, a, iv[dp]) {
                        let e = if t == st::IL {
                            esc_v[res(j - d as i64 + 1)]
                        } else {
                            esc_j
                        };
                        alpha[vb + d] = S::add(sc, e);
                    }
                }
            } else {
                let ay = ax(jp_y, y);
                for d in dn..=dx {
                    let dp = d - sd;
                    let a = |k: usize| S::add(alpha[ay + k * w1 + dp], tsc[k]);
                    // a child count without a case leaves sc_v[d] as the last state set it
                    if let Some(sc) = children::<S>(cnum, a, iv[dp]) {
                        sc_v[d] = sc;
                    }
                }
                let vb = ax(jp_v, v);
                match t {
                    st::ML => {
                        for d in dn..=dx {
                            alpha[vb + d] = S::add(sc_v[d], esc_v[res(j - d as i64 + 1)]);
                        }
                    }
                    st::MR => {
                        let esc_j = esc_v[dj];
                        for d in dn..=dx {
                            alpha[vb + d] = S::add(sc_v[d], esc_j);
                        }
                    }
                    st::MP => {
                        for d in dn..=dx {
                            let i = res(j - d as i64 + 1);
                            alpha[vb + d] = S::add(sc_v[d], esc_v[i * KP + dj]);
                        }
                    }
                    _ => alpha[vb + dn..=vb + dx].copy_from_slice(&sc_v[dn..=dx]),
                }
            }
        }

        // ROOT_S, then local begins
        bestr.iter_mut().for_each(|r| *r = -1);
        bestsc.iter_mut().for_each(|s| *s = IMPOSSIBLE);
        let (dn0, dx0) = (dna[0], dxa[0]);
        let rb = ax(cur, 0);
        if dn0 <= dx0 {
            let tsc = S::tsc(c, 0);
            let y0 = cm.cfirst[0] as usize;
            for d in dn0 as usize..=dx0 as usize {
                bestr[d] = 0;
                let mut x = S::max(S::IMP, S::add(alpha[ax(cur, y0) + d], tsc[0]));
                for k in 1..cm.cnum[0] as usize {
                    x = S::plus(x, S::add(alpha[ax(cur, y0 + k) + d], tsc[k]));
                }
                alpha[rb + d] = x;
            }
        }
        if c.local() {
            for y in 1..m {
                if !S::has_begin(c, y) {
                    continue;
                }
                let dn = dn0.max(dna[y]);
                let dx = dx0.min(dxa[y]);
                if dn > dx {
                    continue;
                }
                let bsc = S::beginsc(c, y);
                let yb = if cm.stid[y] == sid::BEGL_S {
                    bx(jp_wa[0], sm.begl_slot[y])
                } else {
                    ax(cur, y)
                };
                let from_begl = cm.stid[y] == sid::BEGL_S;
                for d in dn as usize..=dx as usize {
                    let cell = if from_begl {
                        begl[yb + d]
                    } else {
                        alpha[yb + d]
                    };
                    let cand = S::add(cell, bsc);
                    if alpha[rb + d] < cand {
                        alpha[rb + d] = cand;
                        bestr[d] = y as i32;
                    }
                }
            }
        }
        if dn0 <= dx0 {
            for d in dn0 as usize..=dx0 as usize {
                bestsc[d] = S::bits(alpha[rb + d]);
                if bestsc[d] > best {
                    best = bestsc[d];
                }
            }
        }
        report_greedily(c, j, dn0, dx0, &bestsc, &bestr, w, &act, i0, o, &mut tmp);
    }

    Scan {
        hits: remove_overlaps(tmp),
        best,
    }
}

/// `ReportHitsGreedily()`: for each hit length d whose best parse ends at `j`, a hit if it
/// scores above every shorter one reported at `j` (after null3) and at least the cutoff.
fn report_greedily(
    c: &Configured,
    j: i64,
    dmin: i32,
    dmax: i32,
    bestsc: &[f32],
    bestr: &[i32],
    w: usize,
    act: &[[f64; 4]],
    i0: i64,
    o: &ScanOpts,
    out: &mut Vec<ScanHit>,
) {
    if dmin > dmax {
        return;
    }
    let mut max_reported = IMPOSSIBLE;
    for d in dmin.max(1)..=dmax {
        let i = j - d as i64 + 1;
        let mut sc = bestsc[d as usize];
        if !(sc > max_reported && sc >= o.cutoff && not_impossible(sc)) {
            continue;
        }
        if o.null3 {
            let ip = (i - i0 + 1) as usize;
            let jp = (j - i0 + 1) as usize;
            let (hi, lo) = (&act[jp % (w + 1)], &act[(ip - 1) % (w + 1)]);
            let mut comp = [0.0f32; 4];
            for a in 0..4 {
                comp[a] = (hi[a] - lo[a]) as f32;
            }
            fnorm(&mut comp);
            sc -= null3_correction(&c.cm.null, &comp, d as usize, c.cm.null3_omega);
            if !(sc > max_reported && sc >= o.cutoff) {
                continue;
            }
        }
        out.push(ScanHit {
            start: i,
            stop: j,
            root: bestr[d as usize],
            score: sc,
        });
        max_reported = sc;
    }
}

/// Infernal's greedy overlap removal for hits of one model, sequence and strand
/// (`cm_tophits_SortForOverlapRemoval()` then `cm_tophits_RemoveOrMarkOverlaps()`): best
/// score first, then lowest start (a stable sort, as glibc's qsort is for these lists); a hit
/// is kept unless it overlaps one kept before it. Returns the kept hits in that order.
pub fn remove_overlaps(mut hits: Vec<ScanHit>) -> Vec<ScanHit> {
    hits.sort_by(|a, b| {
        b.score
            .partial_cmp(&a.score)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.start.cmp(&b.start))
    });
    // kept intervals are disjoint: start -> stop
    let mut kept: BTreeMap<i64, i64> = BTreeMap::new();
    let mut out = Vec::with_capacity(hits.len());
    for h in hits {
        let (lo, hi) = (h.start.min(h.stop), h.start.max(h.stop));
        let overlaps = kept.range(..=hi).next_back().is_some_and(|(_, &e)| e >= lo);
        if !overlaps {
            kept.insert(lo, hi);
            out.push(h);
        }
    }
    out
}
