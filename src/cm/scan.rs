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

// public for tests/cm_ref.rs, examples/cmdump.rs and dev/cmdump*_fmt.rs, not API
#![doc(hidden)]
#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use std::collections::BTreeMap;
use std::sync::OnceLock;

use super::config::{Configured, KP, scorify, sre_exp2, sre_log2};
use super::file::fnorm;
use super::{IMPOSSIBLE, INTSCALE, MAXCONNECT, NEG_INFTY, not_impossible, sid, st};
use super::{state_delta, state_right_delta};
use crate::alphabet::Alphabet;

/// Size of the log-sum tables (`LOGSUM_TBL`).
pub(crate) const LOGSUM_TBL: usize = 23000;

/// `ilogsum_lookup`: entries are 0 to 1000, so u16 holds them exactly, in half the cache.
fn ilogsum_table() -> &'static [u16; LOGSUM_TBL] {
    static T: OnceLock<Box<[u16; LOGSUM_TBL]>> = OnceLock::new();
    T.get_or_init(|| {
        let mut t = Box::new([0u16; LOGSUM_TBL]);
        for (i, e) in t.iter_mut().enumerate() {
            let x = sre_log2(1.0 + sre_exp2(-(i as f64) / INTSCALE as f64));
            *e = (INTSCALE as f64 * x).round_ties_even() as u16;
        }
        t
    })
}

/// The table of [`logsum2`]. Hot loops take it once and call [`logsum2_t`], which saves the
/// check that it is initialised on every call.
pub(crate) fn flogsum_table() -> &'static [f32; LOGSUM_TBL] {
    static T: OnceLock<Box<[f32; LOGSUM_TBL]>> = OnceLock::new();
    T.get_or_init(|| {
        let mut t = Box::new([0.0f32; LOGSUM_TBL]);
        for (i, e) in t.iter_mut().enumerate() {
            *e = sre_log2(1.0 + sre_exp2(-(i as f64) / INTSCALE as f64)) as f32;
        }
        t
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
        max + ilogsum_table()[diff as usize] as i32
    }
}

/// `LogSum2`: log2(2^a + 2^b) in floats, from a table.
#[inline]
pub fn logsum2(s1: f32, s2: f32) -> f32 {
    logsum2_t(flogsum_table(), s1, s2)
}

/// [`logsum2`] with its table `t` ([`flogsum_table`]).
#[inline(always)]
pub(crate) fn logsum2_t(t: &[f32; LOGSUM_TBL], s1: f32, s2: f32) -> f32 {
    let max = if s1 > s2 { s1 } else { s2 };
    let min = if s1 < s2 { s1 } else { s2 };
    if min == f32::NEG_INFINITY || (max - min) >= 23.0 {
        max
    } else {
        // (max - min) * INTSCALE < 23000, so the clamp (which lets the bounds check go) never
        // changes the index
        max + t[(((max - min) * INTSCALE) as i32 as usize).min(LOGSUM_TBL - 1)]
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
pub(crate) fn dcount(ct: &mut [f64; 4], x: u8) {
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
    /// Truncation mode of the best parse (`TRMODE_J` but in truncated scans).
    pub mode: u8,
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

/// The cells `out[i]` of a state with `cnum` children, from the children's cells
/// `alpha[base + k * w1 + i]` and the initial scores `iv[i]`, combined as [`children`] does;
/// false, with nothing written, for a child count Infernal has no case for. One loop per
/// count, over slices, so that the CYK loops vectorise.
#[inline(always)]
fn fill<S: Semiring>(
    cnum: usize,
    alpha: &[S::T],
    base: usize,
    w1: usize,
    tsc: &[S::T; MAXCONNECT],
    iv: &[S::T],
    out: &mut [S::T],
) -> bool {
    let n = out.len();
    let iv = &iv[..n];
    let r = |k: usize| &alpha[base + k * w1..base + k * w1 + n];
    let (p, a) = (S::plus, S::add);
    match cnum {
        3 => {
            let (r0, r1, r2) = (r(0), r(1), r(2));
            let (t0, t1, t2) = (tsc[0], tsc[1], tsc[2]);
            for i in 0..n {
                out[i] = p(p(p(a(r2[i], t2), a(r1[i], t1)), iv[i]), a(r0[i], t0));
            }
        }
        6 => {
            let (r0, r1, r2, r3, r4, r5) = (r(0), r(1), r(2), r(3), r(4), r(5));
            let (t0, t1, t2, t3, t4, t5) = (tsc[0], tsc[1], tsc[2], tsc[3], tsc[4], tsc[5]);
            for i in 0..n {
                let x = p(p(a(r5[i], t5), iv[i]), a(r4[i], t4));
                out[i] = p(
                    p(p(p(x, a(r3[i], t3)), a(r2[i], t2)), a(r1[i], t1)),
                    a(r0[i], t0),
                );
            }
        }
        4 => {
            let (r0, r1, r2, r3) = (r(0), r(1), r(2), r(3));
            let (t0, t1, t2, t3) = (tsc[0], tsc[1], tsc[2], tsc[3]);
            for i in 0..n {
                let x = p(p(a(r3[i], t3), a(r2[i], t2)), iv[i]);
                out[i] = p(p(x, a(r1[i], t1)), a(r0[i], t0));
            }
        }
        5 => {
            let (r0, r1, r2, r3, r4) = (r(0), r(1), r(2), r(3), r(4));
            let (t0, t1, t2, t3, t4) = (tsc[0], tsc[1], tsc[2], tsc[3], tsc[4]);
            for i in 0..n {
                let x = p(p(a(r4[i], t4), a(r3[i], t3)), iv[i]);
                out[i] = p(p(p(x, a(r1[i], t1)), a(r2[i], t2)), a(r0[i], t0));
            }
        }
        2 => {
            let (r0, r1) = (r(0), r(1));
            let (t0, t1) = (tsc[0], tsc[1]);
            for i in 0..n {
                out[i] = p(p(a(r1[i], t1), iv[i]), a(r0[i], t0));
            }
        }
        _ => return false,
    }
    true
}

/// A bifurcation state's cells `out[d]`, d = dn..=dx, at one end position j: `iv[d]` summed,
/// in ascending k over `kr(d)` (k, the right fragment's length; the range is empty if its
/// ends cross, and neither end decreases as d grows), with the BEGL_S cell (end j-k, length
/// d-k), at `begl[brow[d] + soff + d - k]`, plus the BEGR_S cell `arow[k]`.
///
/// Four lengths go at a time over the k they share, each still summed in ascending k: the
/// same operations in the same order as one length at a time, as four independent chains.
#[inline(always)]
fn bif_cells<S: Semiring>(
    out: &mut [S::T],
    arow: &[S::T],
    begl: &[S::T],
    brow: &[usize],
    soff: usize,
    iv: &[S::T],
    dn: usize,
    dx: usize,
    kr: impl Fn(usize) -> (i32, i32),
) {
    // the BEGL_S cells for k = k0..=k1: one row, backwards
    let lrow = |d: usize, k0: usize, k1: usize| {
        let b = brow[d] + soff + d;
        &begl[b - k1..=b - k0]
    };
    // one length's sum over k = k0..=k1, ascending, onto sc
    let fold = |mut sc: S::T, d: usize, k0: i32, k1: i32| {
        if k0 <= k1 {
            let (k0, k1) = (k0 as usize, k1 as usize);
            for (&r, &l) in arow[k0..=k1].iter().zip(lrow(d, k0, k1).iter().rev()) {
                sc = S::plus(sc, S::add(l, r));
            }
        }
        sc
    };
    let mut d = dn;
    while d + 3 <= dx {
        let r = [kr(d), kr(d + 1), kr(d + 2), kr(d + 3)];
        let (c0, c1) = (r[3].0, r[0].1);
        if c0 > c1 {
            break;
        }
        let mut sc = [iv[d], iv[d + 1], iv[d + 2], iv[d + 3]];
        for i in 0..4 {
            sc[i] = fold(sc[i], d + i, r[i].0, c0 - 1);
        }
        let (k0, k1) = (c0 as usize, c1 as usize);
        let n = k1 - k0 + 1;
        let a = &arow[k0..=k1];
        let (l0, l1, l2, l3) = (
            lrow(d, k0, k1),
            lrow(d + 1, k0, k1),
            lrow(d + 2, k0, k1),
            lrow(d + 3, k0, k1),
        );
        let (l0, l1, l2, l3) = (&l0[..n], &l1[..n], &l2[..n], &l3[..n]);
        let [mut s0, mut s1, mut s2, mut s3] = sc;
        for t in 0..n {
            let (x, u) = (a[t], n - 1 - t);
            s0 = S::plus(s0, S::add(l0[u], x));
            s1 = S::plus(s1, S::add(l1[u], x));
            s2 = S::plus(s2, S::add(l2[u], x));
            s3 = S::plus(s3, S::add(l3[u], x));
        }
        let sc = [s0, s1, s2, s3];
        for i in 0..4 {
            out[d + i] = fold(sc[i], d + i, c1 + 1, r[i].1);
        }
        d += 4;
    }
    for d in d..=dx {
        let (k0, k1) = kr(d);
        out[d] = fold(iv[d], d, k0, k1);
    }
}

/// An IL state's cells, one by one: the state is its own first child, so each cell reads the
/// one before it. `e(d)` is the emission score of cell d.
#[inline(always)]
fn insert_cells<S: Semiring, const C: usize>(
    alpha: &mut [S::T],
    ay: usize,
    vb: usize,
    w1: usize,
    dn: usize,
    dx: usize,
    tsc: &[S::T; MAXCONNECT],
    iv: &[S::T],
    e: impl Fn(usize) -> S::T,
) {
    for d in dn..=dx {
        let dp = d - 1;
        let sc = children::<S>(C, |k| S::add(alpha[ay + k * w1 + dp], tsc[k]), iv[dp]);
        if let Some(sc) = sc {
            alpha[vb + d] = S::add(sc, e(d));
        }
    }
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
    // IR cells are made here, not in sc_v: Infernal's IL/IR loop leaves sc_v alone
    let mut sc_ins = vec![S::IMP; w + 1];
    let wl1 = w + 1; // rows of the BEGL deck and of act in use
    let mut bestsc = vec![IMPOSSIBLE; w + 1];
    let mut bestr = vec![0i32; w + 1];
    let mut act = if o.null3 {
        vec![[0.0f64; 4]; w + 1]
    } else {
        Vec::new()
    };
    let mut tmp: Vec<ScanHit> = Vec::new();
    let mut best = IMPOSSIBLE;
    // BEGL_S cells sit in the deck by start position, not end: cell (end j, length d) of a
    // BEGL_S state is in row (j - d + 1) % (W + 1). Infernal rolls the deck by end position;
    // every cell a scan reads was written in the same scan at that end and length (or is a
    // length 0 cell, set in every row at the start), so the two hold the same values, and a
    // bifurcation's inner loop reads one row instead of one cell from each of d rows.
    let mut brow = vec![0usize; w + 1];

    for j in i0..=j0 {
        let jp_g = (j - i0 + 1) as usize;
        let cur = (j % 2) as usize;
        let prv = ((j - 1) % 2) as usize;
        let row = jp_g.min(w);
        let dna = &sm.dn[bi][row * m..(row + 1) * m];
        let dxa = &sm.dx[bi][row * m..(row + 1) * m];
        if o.null3 {
            let prev = act[(jp_g - 1) % wl1];
            let a = &mut act[jp_g % wl1];
            *a = prev;
            dcount(a, res(j) as u8);
        }
        // brow[d]: where the deck's row for cells starting at j-d+1 begins
        for (d, b) in brow.iter_mut().enumerate() {
            *b = (j + 1 - d as i64).rem_euclid(wl1 as i64) as usize * nbegl * w1;
        }
        let dj = res(j);
        for v in (1..m).rev() {
            let t = cm.sttype[v];
            if t == st::E {
                continue;
            }
            let is_begl = cm.stid[v] == sid::BEGL_S;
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
                let lim = swl as i32;
                let (dn_y, dx_y, dn_w, dx_w) = if banded {
                    (
                        dmin[yv].min(lim),
                        dmax[yv].min(lim),
                        dmin[wv].min(lim),
                        dmax[wv].min(lim),
                    )
                } else {
                    (0, 0, 0, 0)
                };
                // v's row and its BEGR_S child's are in the same half of alpha, v's first
                debug_assert!(yv > v);
                let (lo, hi) = alpha.split_at_mut(ax(cur, yv));
                let out = &mut lo[ax(cur, v)..ax(cur, v) + w1];
                let arow = &hi[..w1];
                let soff = slot * w1;
                let kr = |d: usize| -> (i32, i32) {
                    let di = d as i32;
                    if banded {
                        (0.max(dn_y.max(di - dx_w)), dx_y.min(di - dn_w))
                    } else {
                        (0, di)
                    }
                };
                bif_cells::<S>(out, arow, &begl, &brow, soff, iv, dn, dx, kr);
            } else if is_begl {
                let slot = sm.begl_slot[v];
                let ay = ax(jp_y, y);
                for d in dn..=dx {
                    let mut sc = iv[d - sd];
                    for k in 0..cnum {
                        sc = S::plus(sc, S::add(alpha[ay + k * w1 + d - sd], tsc[k]));
                    }
                    begl[brow[d] + slot * w1 + d] = sc;
                }
            } else if t == st::IL {
                // an IL state is its own first child, and reads its cell at d-1 of this row
                let (ay, vb) = (ax(jp_y, y), ax(cur, v));
                let e = |d: usize| esc_v[res(j - d as i64 + 1)];
                let a = &mut alpha[..];
                match cnum {
                    2 => insert_cells::<S, 2>(a, ay, vb, w1, dn, dx, tsc, iv, e),
                    3 => insert_cells::<S, 3>(a, ay, vb, w1, dn, dx, tsc, iv, e),
                    4 => insert_cells::<S, 4>(a, ay, vb, w1, dn, dx, tsc, iv, e),
                    5 => insert_cells::<S, 5>(a, ay, vb, w1, dn, dx, tsc, iv, e),
                    6 => insert_cells::<S, 6>(a, ay, vb, w1, dn, dx, tsc, iv, e),
                    _ => {} // Infernal has no case for it: nothing is written
                }
            } else if t == st::IR {
                // reads the previous row only, so no cell depends on another of this row
                let n = dx - dn + 1;
                let base = ax(jp_y, y) + dn - sd;
                let out = &mut sc_ins[dn..=dx];
                if fill::<S>(cnum, &alpha, base, w1, tsc, &iv[dn - sd..dn - sd + n], out) {
                    let esc_j = esc_v[dj];
                    let vb = ax(cur, v);
                    for (o, &x) in alpha[vb + dn..=vb + dx].iter_mut().zip(out.iter()) {
                        *o = S::add(x, esc_j);
                    }
                }
            } else {
                let n = dx - dn + 1;
                let base = ax(jp_y, y) + dn - sd;
                // a child count without a case leaves sc_v as the last state set it
                fill::<S>(
                    cnum,
                    &alpha,
                    base,
                    w1,
                    tsc,
                    &iv[dn - sd..dn - sd + n],
                    &mut sc_v[dn..=dx],
                );
                let vb = ax(cur, v);
                let out = &mut alpha[vb + dn..=vb + dx];
                let scs = &sc_v[dn..=dx];
                // residue i = j-d+1 for d = dn..=dx, i.e. dsq[j-d], read backwards
                let left = || {
                    dsq[(j - dx as i64) as usize..=(j - dn as i64) as usize]
                        .iter()
                        .rev()
                };
                match t {
                    st::ML => {
                        for ((o, &x), &r) in out.iter_mut().zip(scs).zip(left()) {
                            *o = S::add(x, esc_v[r as usize]);
                        }
                    }
                    st::MR => {
                        let esc_j = esc_v[dj];
                        for (o, &x) in out.iter_mut().zip(scs) {
                            *o = S::add(x, esc_j);
                        }
                    }
                    st::MP => {
                        let col = &esc_v[dj..];
                        for ((o, &x), &r) in out.iter_mut().zip(scs).zip(left()) {
                            *o = S::add(x, col[r as usize * KP]);
                        }
                    }
                    _ => out.copy_from_slice(scs),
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
                let from_begl = cm.stid[y] == sid::BEGL_S;
                for d in dn as usize..=dx as usize {
                    let cell = if from_begl {
                        begl[brow[d] + sm.begl_slot[y] * w1 + d]
                    } else {
                        alpha[ax(cur, y) + d]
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
pub(crate) fn report_greedily(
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
            mode: super::trunc::trmode::J,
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

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }

    /// The interleaved bifurcation kernel against one length at a time, k ascending, on
    /// random cells (some impossible) and random bands; scores compared bit for bit.
    fn bif_matches_naive<S: Semiring>(cell: impl Fn(&mut Rng) -> S::T) {
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
        let mut ncells = 0;
        for _ in 0..3000 {
            let w = 1 + rng.below(120) as usize;
            let w1 = w + 1;
            let nrows = w1;
            let soff = w1 * rng.below(2) as usize;
            let begl: Vec<S::T> = (0..nrows * 2 * w1).map(|_| cell(&mut rng)).collect();
            let arow: Vec<S::T> = (0..w1).map(|_| cell(&mut rng)).collect();
            let iv: Vec<S::T> = (0..w1).map(|_| cell(&mut rng)).collect();
            let brow: Vec<usize> = (0..w1)
                .map(|_| rng.below(nrows as u64) as usize * 2 * w1)
                .collect();
            let banded = rng.below(3) > 0;
            let b = |r: &mut Rng| r.below(w as u64 + 2) as i32;
            let (dn_y, dx_y, dn_w, dx_w) = (b(&mut rng), b(&mut rng), b(&mut rng), b(&mut rng));
            let kr = |d: usize| -> (i32, i32) {
                let di = d as i32;
                if banded {
                    (0.max(dn_y.max(di - dx_w)), dx_y.min(di - dn_w).min(di))
                } else {
                    (0, di)
                }
            };
            let dn = rng.below(w as u64 + 1) as usize;
            let dx = dn + rng.below((w - dn) as u64 + 1) as usize;
            let mut got = vec![S::IMP; w1];
            bif_cells::<S>(&mut got, &arow, &begl, &brow, soff, &iv, dn, dx, kr);
            for d in dn..=dx {
                let (k0, k1) = kr(d);
                let mut sc = iv[d];
                for k in k0.max(0)..=k1 {
                    let k = k as usize;
                    sc = S::plus(sc, S::add(begl[brow[d] + soff + d - k], arow[k]));
                }
                assert_eq!(
                    S::bits(got[d]).to_bits(),
                    S::bits(sc).to_bits(),
                    "w {w} d {d} in {dn}..={dx}, banded {banded}"
                );
                ncells += 1;
            }
        }
        assert!(ncells > 10_000);
    }

    /// `ilogsum` against Infernal's `ILogsum`, written as it is.
    #[test]
    fn ilogsum_matches_infernal() {
        assert_eq!(ilogsum_table()[LOGSUM_TBL - 1], 0);
        let reference = |s1: i32, s2: i32| -> i32 {
            let max = NEG_INFTY.max(s1.max(s2));
            let min = s1.min(s2);
            if min <= NEG_INFTY || max - min >= LOGSUM_TBL as i32 {
                max
            } else {
                max + ilogsum_table()[(max - min) as usize] as i32
            }
        };
        let mut rng = Rng(12345);
        let edges = [
            NEG_INFTY - 7000,
            NEG_INFTY,
            NEG_INFTY + 1,
            NEG_INFTY + 1500,
            -23001,
            -23000,
            -22999,
            -1,
            0,
            1,
            22999,
            23000,
            23001,
            150_000,
        ];
        for &a in &edges {
            for &b in &edges {
                assert_eq!(ilogsum(a, b), reference(a, b), "{a} {b}");
            }
        }
        for _ in 0..1_000_000 {
            let a = rng.below(400_000) as i32 - 300_000;
            let b = a + rng.below(60_000) as i32 - 30_000;
            assert_eq!(ilogsum(a, b), reference(a, b), "{a} {b}");
        }
    }

    #[test]
    fn bifurcation_kernel_matches_one_length_at_a_time() {
        bif_matches_naive::<Cyk>(|r| {
            if r.below(10) == 0 {
                IMPOSSIBLE
            } else {
                (r.below(4000) as f32 - 3000.0) / 97.0
            }
        });
        bif_matches_naive::<Inside>(|r| {
            if r.below(10) == 0 {
                NEG_INFTY
            } else {
                r.below(60_000) as i32 - 50_000
            }
        });
    }
}
