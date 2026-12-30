//! CYK alignment of a CM to a sequence in small memory: Infernal 1.1.5's divide and conquer
//! (`CYKDivideAndConquer()` and its splitters and engines in `cm_dpsmall.c`, after Eddy 2002).
//!
//! cmsearch aligns every hit this way with `--nohmm` (within the final stage's query-dependent
//! bands, `dmin2`/`dmax2`) and with `--max` (without bands). The port keeps Infernal's loop
//! orders, tie-breaking and float arithmetic, so parse trees and scores are identical; the deck
//! pool is emulated too (last released, first reused).
//!
//! Infernal has a banded (`*_b`) and an unbanded copy of every routine. The unbanded one is the
//! banded one with `dmin[v]` the number of residues state `v` emits and no `dmax`, except in
//! two places, kept here behind `Dnc::nonbanded`: the generic splitter's search for a local
//! end takes the longest of equal-scoring spans, and Outside sets local-begin scores outside
//! the bands.

// an engine module of cm::search, public but not API
#![doc(hidden)]
#![allow(
    clippy::needless_range_loop,
    clippy::manual_memcpy,
    clippy::collapsible_match
)]

use super::config::{Configured, favg, fcount};
use super::parsetree::{LEFT, Parsetree, RIGHT};
use super::{IMPOSSIBLE, not_impossible, st, state_delta};
use crate::alphabet::Alphabet;

const ABC: Alphabet = Alphabet::Rna;

const USED_LOCAL_BEGIN: i8 = 101;
const USED_EL: i8 = 102;
/// `dmax` for every state without bands.
const NO_DMAX: i32 = 1 << 28;

type Deck = Vec<f32>;

/// The deck pool (`deckpool_s`): released decks, reused last in, first out.
#[derive(Default)]
struct Pool(Vec<Deck>);

impl Pool {
    fn get(&mut self, size: usize) -> Deck {
        match self.0.pop() {
            Some(d) => d,
            None => vec![IMPOSSIBLE; size],
        }
    }
    fn put(&mut self, d: Option<Deck>) {
        if let Some(d) = d {
            self.0.push(d);
        }
    }
}

/// One deck per state, and the local-end (EL) deck at index M.
struct Mx(Vec<Option<Deck>>);

impl Mx {
    fn new(m: usize) -> Mx {
        Mx((0..=m).map(|_| None).collect())
    }
    #[inline]
    fn at(&self, v: usize) -> &Deck {
        self.0[v].as_ref().expect("deck released too early")
    }
}

/// A `vjd` deck for the subsequence `i0..j0`: cells `(j, d)` for `j` in `i0-1..=j0` and
/// `d` in `0..=j-i0+1`.
#[derive(Clone, Copy)]
struct Vjd {
    i0: i64,
    w: i64,
}

impl Vjd {
    fn size(self) -> usize {
        ((self.w + 1) * (self.w + 2) / 2) as usize
    }
    #[inline]
    fn ix(self, j: i64, d: i64) -> usize {
        let jp = j - self.i0 + 1;
        debug_assert!(jp >= 0 && jp <= self.w && d >= 0 && d <= jp);
        (jp * (jp + 1) / 2 + d) as usize
    }
}

/// A `vji` deck for a V problem: cells `(jp, ip)` for `j = j1+jp` in `j1..=j0` and
/// `i = i0+ip` in `i0..=i1`.
#[derive(Clone, Copy)]
struct Vji {
    nj: i64,
    ni: i64,
}

impl Vji {
    fn size(self) -> usize {
        (self.nj * self.ni) as usize
    }
    #[inline]
    fn ix(self, jp: i64, ip: i64) -> usize {
        debug_assert!(jp >= 0 && jp < self.nj && ip >= 0 && ip < self.ni);
        (jp * self.ni + ip) as usize
    }
}

enum Shadow {
    None,
    Y(Vec<i8>),
    K(Vec<i32>),
}

/// `DegeneratePairScore` with the canonical case first, as the callers write it.
#[inline]
fn pair_sc(esc: &[f32; 16], a: u8, b: u8) -> f32 {
    if a < 4 && b < 4 {
        return esc[a as usize * 4 + b as usize];
    }
    if a == ABC.gap() || b == ABC.gap() || a == ABC.missing() || b == ABC.missing() {
        return IMPOSSIBLE;
    }
    let l = fcount(a);
    let r = fcount(b);
    let mut sc = 0.0f32;
    for x in 0..4 {
        for y in 0..4 {
            sc += esc[x * 4 + y] * l[x] * r[y];
        }
    }
    sc
}

/// A singlet emission score, `esl_abc_FAvgScore` for degenerate residues.
#[inline]
fn single_sc(esc: &[f32; 16], a: u8) -> f32 {
    if a < 4 {
        esc[a as usize]
    } else {
        favg(a, &esc[..4])
    }
}

/// One divide-and-conquer alignment.
pub struct Dnc<'a> {
    c: &'a Configured,
    /// The sequence, 1-based: `dsq[1..=l]`, with sentinels at 0 and `l+1`.
    dsq: &'a [u8],
    l: i64,
    m: usize,
    dmin: Vec<i32>,
    dmax: Vec<i32>,
    /// Infernal's unbanded routines (`--max`).
    nonbanded: bool,
    local_begin: bool,
    local_end: bool,
    tr: Parsetree,
}

/// `CYKDivideAndConquer(cm, dsq, L, 0, 1, L, &tr, dmin, dmax)`: the CYK parse tree of the whole
/// of `seq` (digital residues, 0-based) and its score, within `bands` (`dmin2`/`dmax2` for
/// `--nohmm`) or unbanded (`None`, for `--max`).
pub fn cyk_align(c: &Configured, seq: &[u8], bands: Option<(&[i32], &[i32])>) -> (f32, Parsetree) {
    let l = seq.len();
    let mut dsq = Vec::with_capacity(l + 2);
    dsq.push(4u8);
    dsq.extend_from_slice(seq);
    dsq.push(4u8);
    let m = c.cm.m;
    let (dmin, dmax, nonbanded) = match bands {
        Some((a, b)) => (a.to_vec(), b.to_vec(), false),
        None => (
            (0..m).map(|v| state_delta(c.cm.sttype[v]) as i32).collect(),
            vec![NO_DMAX; m],
            true,
        ),
    };
    let mut x = Dnc {
        c,
        dsq: &dsq,
        l: l as i64,
        m,
        dmin,
        dmax,
        nonbanded,
        local_begin: c.local(),
        local_end: c.local(),
        tr: Parsetree::default(),
    };
    x.tr.insert(-1, LEFT, 1, l as i32, 0);
    let z = m - 1;
    let sc = x.generic_splitter(0, z, 1, l as i64);
    (sc, x.tr)
}

impl Dnc<'_> {
    #[inline]
    fn sttype(&self, v: usize) -> u8 {
        self.c.cm.sttype[v]
    }
    #[inline]
    fn cfirst(&self, v: usize) -> usize {
        self.c.cm.cfirst[v] as usize
    }
    #[inline]
    fn cnum(&self, v: usize) -> usize {
        self.c.cm.cnum[v] as usize
    }
    #[inline]
    fn node(&self, v: usize) -> usize {
        self.c.cm.ndidx[v]
    }
    #[inline]
    fn x(&self, i: i64) -> u8 {
        self.dsq[i as usize]
    }
    /// Parents of `v`, in Infernal's order (last first).
    fn parents(&self, v: usize) -> impl Iterator<Item = usize> {
        let plast = self.c.cm.plast[v];
        let pnum = self.c.cm.pnum[v];
        ((plast - pnum + 1)..=plast).rev().map(|y| y as usize)
    }
    fn subtree_end(&self, mut r: usize) -> usize {
        let mut open = 1;
        while open > 0 {
            match self.sttype(r) {
                st::B => open += 1,
                st::E => open -= 1,
                _ => {}
            }
            r += 1;
        }
        r - 1
    }
    fn subtree_count_e(&self, mut v: usize) -> i32 {
        let mut open = 1;
        let mut n = 0;
        while open > 0 {
            match self.sttype(v) {
                st::B => open += 1,
                st::E => {
                    open -= 1;
                    n += 1;
                }
                _ => {}
            }
            v += 1;
        }
        n
    }
    fn el(&self, n: i64) -> f32 {
        self.c.el_selfsc * n as f32
    }

    // ---------------------------------------------------------------- the splitters

    fn generic_splitter(&mut self, r: usize, z: usize, i0: i64, j0: i64) -> f32 {
        let mut v = r;
        while (v as i64) <= z as i64 - 5 {
            if self.sttype(v) == st::B {
                break;
            }
            v += 1;
        }
        if v as i64 > z as i64 - 5 {
            return self.wedge_splitter(r, z, i0, j0);
        }
        let w = self.cfirst(v);
        let y = self.cnum(v);
        let (wend, yend) = if w < y { (y - 1, z) } else { (z, w - 1) };
        let a = self.inside(w, wend, i0, j0, None, None, false, r == 0);
        let (b1, b1_sc) = (a.b, a.bsc);
        let a = self.inside(y, yend, i0, j0, Some(a.alpha), Some(a.pool), false, r == 0);
        let (b2, b2_sc) = (a.b, a.bsc);
        let (mx, _) = self.outside(r, v, i0, j0, Some(a.alpha), Some(a.pool));
        let g = Vjd { i0, w: j0 - i0 + 1 };
        let ww = j0 - i0 + 1;
        let mut best_sc = IMPOSSIBLE;
        let (mut best_k, mut best_j, mut best_d) = (0i64, 0i64, 0i64);
        {
            let (aw, ay, bv) = (mx.at(w), mx.at(y), mx.at(v));
            let (dmin, dmax) = (self.dmin[v] as i64, self.dmax[v] as i64);
            for jp in 0..=ww {
                let j = i0 - 1 + jp;
                let mut d = dmin;
                while d <= dmax && d <= jp {
                    for k in 0..=d {
                        let sc = aw[g.ix(j - k, d - k)] + ay[g.ix(j, k)] + bv[g.ix(j, d)];
                        if sc > best_sc {
                            best_sc = sc;
                            best_k = k;
                            best_j = j;
                            best_d = d;
                        }
                    }
                    d += 1;
                }
            }
        }
        if self.local_end {
            let el = mx.at(self.m);
            for jp in 0..=ww {
                let j = i0 - 1 + jp;
                let mut consider = |d: i64, best_sc: &mut f32| {
                    let sc = el[g.ix(j, d)];
                    if sc > *best_sc {
                        *best_sc = sc;
                        best_k = -1;
                        best_j = j;
                        best_d = d;
                    }
                };
                if self.nonbanded {
                    for d in (0..=jp).rev() {
                        consider(d, &mut best_sc);
                    }
                } else {
                    for d in 0..=jp {
                        consider(d, &mut best_sc);
                    }
                }
            }
        }
        if r == 0 && self.local_begin {
            if b1_sc > best_sc {
                best_sc = b1_sc;
                best_k = -2;
                best_j = j0;
                best_d = ww;
            }
            if b2_sc > best_sc {
                best_sc = b2_sc;
                best_k = -3;
                best_j = j0;
                best_d = ww;
            }
        }
        drop(mx);
        if best_k == -1 {
            self.v_splitter(r, v, i0, best_j - best_d + 1, best_j, j0, true);
            return best_sc;
        }
        if best_k == -2 || best_k == -3 {
            let b = if best_k == -2 { b1 } else { b2 } as usize;
            let n = self.tr.n() as i32 - 1;
            self.tr.insert(n, LEFT, i0 as i32, j0 as i32, b as i32);
            let z = self.subtree_end(b);
            self.generic_splitter(b, z, i0, j0);
            return best_sc;
        }
        self.v_splitter(r, v, i0, best_j - best_d + 1, best_j, j0, false);
        let tv = self.tr.n() as i32 - 1;
        let (il, jl) = (best_j - best_d + 1, best_j - best_k);
        self.tr.insert(tv, LEFT, il as i32, jl as i32, w as i32);
        self.generic_splitter(w, wend, il, jl);
        let (ir, jr) = (best_j - best_k + 1, best_j);
        self.tr.insert(tv, RIGHT, ir as i32, jr as i32, y as i32);
        self.generic_splitter(y, yend, ir, jr);
        best_sc
    }

    fn wedge_splitter(&mut self, r: usize, z: usize, i0: i64, j0: i64) -> f32 {
        // RAMLIMIT is 0 in Infernal's build, so only the one-node case is solved directly.
        if self.node(z) == self.node(r) + 1 {
            return self.inside_t(r, z, i0, j0, r == 0);
        }
        let midnode = self.node(r) + (self.node(z) - self.node(r)) / 2;
        let w = self.c.cm.nodemap[midnode];
        let y = self.cfirst(w) - 1;
        let a = self.inside(w, z, i0, j0, None, None, false, r == 0);
        let (b, bsc) = (a.b, a.bsc);
        let alpha = a.alpha;
        let (beta, _) = self.outside(r, y, i0, j0, None, Some(a.pool));
        let g = Vjd { i0, w: j0 - i0 + 1 };
        let ww = j0 - i0 + 1;
        let mut best_sc = IMPOSSIBLE;
        let (mut best_v, mut best_j, mut best_d) = (0i64, 0i64, 0i64);
        for v in w..=y {
            let (av, bv) = (alpha.at(v), beta.at(v));
            let (dmin, dmax) = (self.dmin[v] as i64, self.dmax[v] as i64);
            for jp in 0..=ww {
                let j = i0 - 1 + jp;
                let mut d = dmin;
                while d <= dmax && d <= jp {
                    let sc = av[g.ix(j, d)] + bv[g.ix(j, d)];
                    if sc > best_sc {
                        best_sc = sc;
                        best_v = v as i64;
                        best_d = d;
                        best_j = j;
                    }
                    d += 1;
                }
            }
        }
        if self.local_end {
            let el = beta.at(self.m);
            for jp in 0..=ww {
                let j = i0 - 1 + jp;
                for d in 0..=jp {
                    let sc = el[g.ix(j, d)];
                    if sc > best_sc {
                        best_sc = sc;
                        best_v = -1;
                        best_j = j;
                        best_d = d;
                    }
                }
            }
        }
        if r == 0 && self.local_begin && bsc > best_sc {
            best_sc = bsc;
            best_v = -2;
            best_j = j0;
            best_d = ww;
        }
        drop(alpha);
        drop(beta);
        if best_v == -1 {
            self.v_splitter(r, w, i0, best_j - best_d + 1, best_j, j0, true);
            return best_sc;
        }
        if best_v == -2 {
            let n = self.tr.n() as i32 - 1;
            self.tr.insert(n, LEFT, i0 as i32, j0 as i32, b);
            self.wedge_splitter(b as usize, z, i0, j0);
            return best_sc;
        }
        let bv = best_v as usize;
        self.v_splitter(r, bv, i0, best_j - best_d + 1, best_j, j0, false);
        self.wedge_splitter(bv, z, best_j - best_d + 1, best_j);
        best_sc
    }

    #[allow(clippy::too_many_arguments)]
    fn v_splitter(&mut self, r: usize, z: usize, i0: i64, i1: i64, j1: i64, j0: i64, use_el: bool) {
        if self.node(z) == self.node(r) + 1 || r == z {
            self.vinside_t(r, z, i0, i1, j1, j0, use_el, r == 0);
            return;
        }
        let midnode = self.node(r) + (self.node(z) - self.node(r)) / 2;
        let w = self.c.cm.nodemap[midnode];
        let y = self.cfirst(w) - 1;
        let a = self.vinside(w, z, i0, i1, j1, j0, use_el, false, r == 0);
        let (b, bsc) = (a.b, a.bsc);
        let alpha = a.alpha;
        let (beta, _) = self.voutside(r, y, i0, i1, j1, j0, use_el, Some(a.pool));
        let g = Vji {
            nj: j0 - j1 + 1,
            ni: i1 - i0 + 1,
        };
        let mut best_sc = IMPOSSIBLE;
        let (mut best_v, mut best_i, mut best_j) = (0i64, 0i64, 0i64);
        for v in w..=y {
            let imin = j1 - i0 - self.dmax[v] as i64 + 1;
            let imax = j1 - i0 - self.dmin[v] as i64 + 1;
            let (av, bv) = (alpha.at(v), beta.at(v));
            for jp in 0..=(j0 - j1) {
                let mut ip = (imin + jp).max(0);
                while ip <= imax + jp && ip <= i1 - i0 {
                    let sc = av[g.ix(jp, ip)] + bv[g.ix(jp, ip)];
                    if sc > best_sc {
                        best_sc = sc;
                        best_v = v as i64;
                        best_i = ip + i0;
                        best_j = jp + j1;
                    }
                    ip += 1;
                }
            }
        }
        if use_el && self.local_end {
            let el = beta.at(self.m);
            for ip in 0..=(i1 - i0) {
                for jp in 0..=(j0 - j1) {
                    let sc = el[g.ix(jp, ip)];
                    if sc > best_sc {
                        best_sc = sc;
                        best_v = -1;
                        best_i = ip + i0;
                        best_j = jp + j1;
                    }
                }
            }
        }
        if r == 0 && self.local_begin && bsc > best_sc {
            best_v = -2;
            best_i = i0;
            best_j = j0;
        }
        drop(alpha);
        drop(beta);
        if best_v == -1 {
            self.v_splitter(r, w, i0, best_i, best_j, j0, true);
            return;
        }
        if best_v == -2 {
            if b as usize != z {
                let n = self.tr.n() as i32 - 1;
                self.tr.insert(n, LEFT, i0 as i32, j0 as i32, b);
            }
            self.v_splitter(b as usize, z, i0, i1, j1, j0, use_el);
            return;
        }
        let bv = best_v as usize;
        self.v_splitter(r, bv, i0, best_i, best_j, j0, false);
        self.v_splitter(bv, z, best_i, i1, j1, best_j, use_el);
    }

    // ---------------------------------------------------------------- the engines

    /// `inside_b()`: Inside (CYK) over the subgraph `vroot..=vend` and subsequence `i0..j0`.
    #[allow(clippy::too_many_arguments)]
    fn inside(
        &self,
        vroot: usize,
        vend: usize,
        i0: i64,
        j0: i64,
        alpha: Option<Mx>,
        pool: Option<Pool>,
        want_shadow: bool,
        allow_begin: bool,
    ) -> InsideOut {
        let c = self.c;
        let ww = j0 - i0 + 1;
        let g = Vjd { i0, w: ww };
        let size = g.size();
        let mut pool = pool.unwrap_or_default();
        let mut b = -1i32;
        let mut bsc = IMPOSSIBLE;
        let mut end = Some(pool.get(size));
        {
            let e = end.as_mut().unwrap();
            for jp in 0..=ww {
                let j = i0 + jp - 1;
                e[g.ix(j, 0)] = 0.0;
                for d in 1..=jp {
                    e[g.ix(j, d)] = IMPOSSIBLE;
                }
            }
        }
        let mut nends = self.subtree_count_e(vroot);
        let mut alpha = alpha.unwrap_or_else(|| Mx::new(self.m));
        let mut touch = vec![0i32; self.m];
        for v in vroot..=vend {
            touch[v] = c.cm.pnum[v];
        }
        let mut shadow: Vec<Shadow> = if want_shadow {
            (0..self.m).map(|_| Shadow::None).collect()
        } else {
            Vec::new()
        };
        for v in (vroot..=vend).rev() {
            let t = self.sttype(v);
            if t == st::E {
                continue;
            }
            let mut cur = pool.get(size);
            let mut ysh: Vec<i8> = Vec::new();
            let mut ksh: Vec<i32> = Vec::new();
            if want_shadow {
                if t == st::B {
                    ksh = vec![0; size];
                } else {
                    ysh = vec![0; size];
                }
            }
            let dmin = self.dmin[v] as i64;
            let dmax = self.dmax[v] as i64;
            for jp in 0..=ww {
                let j = i0 - 1 + jp;
                let mut d = 0;
                while d < dmin && d <= jp {
                    cur[g.ix(j, d)] = IMPOSSIBLE;
                    d += 1;
                }
                let mut d = dmax + 1;
                while d <= jp {
                    cur[g.ix(j, d)] = IMPOSSIBLE;
                    d += 1;
                }
            }
            // read child deck `y` (the current deck for a self transition, the end deck for E)
            macro_rules! rd {
                ($y:expr, $ix:expr) => {{
                    let y = $y;
                    if y == v {
                        cur[$ix]
                    } else if self.sttype(y) == st::E {
                        end.as_ref().expect("end deck released")[$ix]
                    } else {
                        alpha.at(y)[$ix]
                    }
                }};
            }
            let delta = state_delta(t) as i64;
            let cf = self.cfirst(v);
            let cn = self.cnum(v);
            let tsc = &c.tsc[v];
            let endsc = c.endsc[v];
            match t {
                st::D | st::S => {
                    for jp in 0..=ww {
                        let j = i0 - 1 + jp;
                        let mut d = dmin;
                        while d <= dmax && d <= jp {
                            let ix = g.ix(j, d);
                            let mut a = endsc + self.el(d - delta);
                            let mut sh = USED_EL;
                            for yo in 0..cn {
                                let sc = rd!(cf + yo, ix) + tsc[yo];
                                if sc > a {
                                    a = sc;
                                    sh = yo as i8;
                                }
                            }
                            if a < IMPOSSIBLE {
                                a = IMPOSSIBLE;
                            }
                            cur[ix] = a;
                            if want_shadow {
                                ysh[ix] = sh;
                            }
                            d += 1;
                        }
                    }
                }
                st::B => {
                    let (y, z) = (cf, cn);
                    let (ay, az) = (alpha.at(y), alpha.at(z));
                    let (dminy, dmaxy) = (self.dmin[y] as i64, self.dmax[y] as i64);
                    let (dminz, dmaxz) = (self.dmin[z] as i64, self.dmax[z] as i64);
                    for jp in 0..=ww {
                        let j = i0 - 1 + jp;
                        let mut d = dmin;
                        while d <= dmax && d <= jp {
                            let ix = g.ix(j, d);
                            let mut k = if dminz > d - dmaxy { dminz } else { d - dmaxy };
                            if k < 0 {
                                k = 0;
                            }
                            let kmax = if dmaxz < d - dminy { dmaxz } else { d - dminy };
                            let mut a;
                            let mut kbest = 0i32;
                            if k <= kmax {
                                a = ay[g.ix(j - k, d - k)] + az[g.ix(j, k)];
                                kbest = k as i32;
                                k += 1;
                                while k <= kmax {
                                    let sc = ay[g.ix(j - k, d - k)] + az[g.ix(j, k)];
                                    if sc > a {
                                        a = sc;
                                        kbest = k as i32;
                                    }
                                    k += 1;
                                }
                            } else {
                                a = IMPOSSIBLE;
                            }
                            if a < IMPOSSIBLE {
                                a = IMPOSSIBLE;
                            }
                            cur[ix] = a;
                            if want_shadow && kbest >= 0 {
                                ksh[ix] = kbest;
                            }
                            d += 1;
                        }
                    }
                }
                st::MP => {
                    let esc = &c.esc[v];
                    for jp in 0..=ww {
                        let j = i0 - 1 + jp;
                        cur[g.ix(j, 0)] = IMPOSSIBLE;
                        if jp > 0 {
                            cur[g.ix(j, 1)] = IMPOSSIBLE;
                        }
                        let mut d = dmin;
                        while d <= dmax && d <= jp {
                            let ix = g.ix(j, d);
                            let cix = g.ix(j - 1, d - 2);
                            let mut a = endsc + self.el(d - delta);
                            let mut sh = USED_EL;
                            for yo in 0..cn {
                                let sc = rd!(cf + yo, cix) + tsc[yo];
                                if sc > a {
                                    a = sc;
                                    sh = yo as i8;
                                }
                            }
                            let i = j - d + 1;
                            a += pair_sc(esc, self.x(i), self.x(j));
                            if a < IMPOSSIBLE {
                                a = IMPOSSIBLE;
                            }
                            cur[ix] = a;
                            if want_shadow {
                                ysh[ix] = sh;
                            }
                            d += 1;
                        }
                    }
                }
                st::IL | st::ML | st::IR | st::MR => {
                    let left = t == st::IL || t == st::ML;
                    let esc = &c.esc[v];
                    for jp in 0..=ww {
                        let j = i0 - 1 + jp;
                        cur[g.ix(j, 0)] = IMPOSSIBLE;
                        let mut d = dmin;
                        while d <= dmax && d <= jp {
                            let ix = g.ix(j, d);
                            let cix = if left {
                                g.ix(j, d - 1)
                            } else {
                                g.ix(j - 1, d - 1)
                            };
                            let mut a = endsc + self.el(d - delta);
                            let mut sh = USED_EL;
                            for yo in 0..cn {
                                let sc = rd!(cf + yo, cix) + tsc[yo];
                                if sc > a {
                                    a = sc;
                                    sh = yo as i8;
                                }
                            }
                            let x = if left { self.x(j - d + 1) } else { self.x(j) };
                            a += single_sc(esc, x);
                            if a < IMPOSSIBLE {
                                a = IMPOSSIBLE;
                            }
                            cur[ix] = a;
                            if want_shadow {
                                ysh[ix] = sh;
                            }
                            d += 1;
                        }
                    }
                }
                _ => unreachable!("inside: state type {t}"),
            }
            let top = g.ix(j0, ww);
            if allow_begin && cur[top] + c.beginsc[v] > bsc {
                b = v as i32;
                bsc = cur[top] + c.beginsc[v];
            }
            if allow_begin && v == 0 && bsc > cur[top] {
                cur[top] = bsc;
                if want_shadow {
                    ysh[top] = USED_LOCAL_BEGIN;
                }
            }
            alpha.0[v] = Some(cur);
            if want_shadow {
                shadow[v] = if t == st::B {
                    Shadow::K(ksh)
                } else {
                    Shadow::Y(ysh)
                };
            }
            if t == st::B {
                let (y, z) = (cf, cn);
                pool.put(alpha.0[y].take());
                pool.put(alpha.0[z].take());
            } else {
                for y in cf..cf + cn {
                    touch[y] -= 1;
                    if touch[y] == 0 {
                        if self.sttype(y) == st::E {
                            nends -= 1;
                            if nends == 0 {
                                pool.put(end.take());
                            }
                        } else {
                            pool.put(alpha.0[y].take());
                        }
                    }
                }
            }
        }
        let sc = alpha.at(vroot)[g.ix(j0, ww)];
        InsideOut {
            sc,
            alpha,
            pool,
            shadow,
            b,
            bsc,
        }
    }

    /// `outside_b()`: Outside over `vroot..=vend` and `i0..j0`, with the EL deck at M.
    fn outside(
        &self,
        vroot: usize,
        vend: usize,
        i0: i64,
        j0: i64,
        beta: Option<Mx>,
        pool: Option<Pool>,
    ) -> (Mx, Pool) {
        let c = self.c;
        let m = self.m;
        let ww = j0 - i0 + 1;
        let g = Vjd { i0, w: ww };
        let size = g.size();
        let mut pool = pool.unwrap_or_default();
        let mut beta = beta.unwrap_or_else(|| Mx::new(m));
        let w1 = c.cm.nodemap[self.node(vroot)];
        let w2 = if self.sttype(vroot) == st::B {
            debug_assert_eq!(vend, vroot);
            w1
        } else {
            self.cfirst(w1) - 1
        };
        for v in w1..=w2 {
            let mut dk = pool.get(size);
            dk.iter_mut().for_each(|x| *x = IMPOSSIBLE);
            beta.0[v] = Some(dk);
        }
        beta.0[vroot].as_mut().unwrap()[g.ix(j0, ww)] = 0.0;
        if self.local_end {
            let mut el = pool.get(size);
            el.iter_mut().for_each(|x| *x = IMPOSSIBLE);
            let endsc = c.endsc[vroot];
            if not_impossible(endsc) {
                let esc = &c.esc[vroot];
                match self.sttype(vroot) {
                    st::MP => {
                        if ww >= 2 {
                            let e = pair_sc(esc, self.x(i0), self.x(j0));
                            let ix = g.ix(j0 - 1, ww - 2);
                            el[ix] = endsc + self.el(ww - 2) + e;
                            if el[ix] < IMPOSSIBLE {
                                el[ix] = IMPOSSIBLE;
                            }
                        }
                    }
                    st::ML | st::IL => {
                        if ww >= 1 {
                            let e = single_sc(esc, self.x(i0));
                            let ix = g.ix(j0, ww - 1);
                            el[ix] = endsc + self.el(ww - 1) + e;
                            if el[ix] < IMPOSSIBLE {
                                el[ix] = IMPOSSIBLE;
                            }
                        }
                    }
                    st::MR | st::IR => {
                        if ww >= 1 {
                            let e = single_sc(esc, self.x(j0));
                            let ix = g.ix(j0 - 1, ww - 1);
                            el[ix] = endsc + self.el(ww - 1) + e;
                            if el[ix] < IMPOSSIBLE {
                                el[ix] = IMPOSSIBLE;
                            }
                        }
                    }
                    st::S | st::D => {
                        let ix = g.ix(j0, ww);
                        el[ix] = endsc + self.el(ww);
                        if el[ix] < IMPOSSIBLE {
                            el[ix] = IMPOSSIBLE;
                        }
                    }
                    t => panic!("outside: bogus parent state {t}"),
                }
            }
            beta.0[m] = Some(el);
        }
        let mut touch = vec![0i32; m];
        for v in w1..=vend {
            touch[v] = if self.sttype(v) == st::B {
                2
            } else {
                c.cm.cnum[v]
            };
        }
        for v in (w2 + 1)..=vend {
            let mut cur = pool.get(size);
            cur.iter_mut().for_each(|x| *x = IMPOSSIBLE);
            let (dmin, dmax) = (self.dmin[v] as i64, self.dmax[v] as i64);
            if vroot == 0
                && i0 == 1
                && j0 == self.l
                && self.local_begin
                && (self.nonbanded || (dmin <= ww && dmax >= ww))
            {
                cur[g.ix(j0, ww)] = c.beginsc[v];
            }
            macro_rules! rd {
                ($y:expr, $ix:expr) => {{
                    let y = $y;
                    if y == v { cur[$ix] } else { beta.at(y)[$ix] }
                }};
            }
            for jp in (0..=ww).rev() {
                let j = i0 - 1 + jp;
                let mut d = dmax.min(jp);
                while d >= dmin {
                    let i = j - d + 1;
                    let ix = g.ix(j, d);
                    let mut best = cur[ix];
                    for y in self.parents(v) {
                        if y < vroot {
                            continue;
                        }
                        let voff = v - self.cfirst(y);
                        let tsc = c.tsc[y][voff];
                        let sc = match self.sttype(y) {
                            st::MP => {
                                if j == j0 || d == jp {
                                    continue;
                                }
                                let e = pair_sc(&c.esc[y], self.x(i - 1), self.x(j + 1));
                                rd!(y, g.ix(j + 1, d + 2)) + tsc + e
                            }
                            st::ML | st::IL => {
                                if d == jp {
                                    continue;
                                }
                                let e = single_sc(&c.esc[y], self.x(i - 1));
                                rd!(y, g.ix(j, d + 1)) + tsc + e
                            }
                            st::MR | st::IR => {
                                if j == j0 {
                                    continue;
                                }
                                let e = single_sc(&c.esc[y], self.x(j + 1));
                                rd!(y, g.ix(j + 1, d + 1)) + tsc + e
                            }
                            st::S | st::E | st::D => rd!(y, ix) + tsc,
                            t => panic!("outside: bogus child state {t}"),
                        };
                        if sc > best {
                            best = sc;
                        }
                    }
                    if best < IMPOSSIBLE {
                        best = IMPOSSIBLE;
                    }
                    cur[ix] = best;
                    d -= 1;
                }
            }
            let endsc = c.endsc[v];
            if not_impossible(endsc) {
                let t = self.sttype(v);
                let dv = state_delta(t) as i64;
                let esc = &c.esc[v];
                let el = beta.0[m].as_mut().expect("EL deck");
                for jp in 0..=ww {
                    let j = i0 - 1 + jp;
                    let mut d = dmin - dv;
                    while d <= dmax - dv && d <= jp {
                        debug_assert!(d >= 0);
                        let i = j - d + 1;
                        let sc = match t {
                            st::MP => {
                                if j == j0 || d == jp {
                                    d += 1;
                                    continue;
                                }
                                let e = pair_sc(esc, self.x(i - 1), self.x(j + 1));
                                cur[g.ix(j + 1, d + 2)] + endsc + self.el(d) + e
                            }
                            st::ML | st::IL => {
                                if d == jp {
                                    d += 1;
                                    continue;
                                }
                                let e = single_sc(esc, self.x(i - 1));
                                cur[g.ix(j, d + 1)] + endsc + self.el(d) + e
                            }
                            st::MR | st::IR => {
                                if j == j0 {
                                    d += 1;
                                    continue;
                                }
                                let e = single_sc(esc, self.x(j + 1));
                                cur[g.ix(j + 1, d + 1)] + endsc + self.el(d) + e
                            }
                            st::S | st::D | st::E => cur[g.ix(j, d)] + endsc + self.el(d),
                            _ => panic!("outside: bogus parent state {t}"),
                        };
                        let ix = g.ix(j, d);
                        if sc > el[ix] {
                            el[ix] = sc;
                        }
                        d += 1;
                    }
                }
            }
            beta.0[v] = Some(cur);
            for y in self.parents(v) {
                touch[y] -= 1;
                if touch[y] == 0 {
                    pool.put(beta.0[y].take());
                }
            }
        }
        (beta, pool)
    }

    /// `vinside_b()`: Inside for a V problem, `r..z` (z's split set included) over the
    /// outer subsequence `i0..j0` minus the inner `i1..j1`.
    #[allow(clippy::too_many_arguments)]
    fn vinside(
        &self,
        r: usize,
        z: usize,
        i0: i64,
        i1: i64,
        j1: i64,
        j0: i64,
        use_el: bool,
        want_shadow: bool,
        allow_begin: bool,
    ) -> VInsideOut {
        let c = self.c;
        let g = Vji {
            nj: j0 - j1 + 1,
            ni: i1 - i0 + 1,
        };
        let size = g.size();
        let mut pool = Pool::default();
        let mut a = Mx::new(self.m);
        let mut b = -1i32;
        let mut bsc = IMPOSSIBLE;
        let w1 = c.cm.nodemap[self.node(z)];
        let w2 = self.cfirst(w1) - 1;
        for v in w1..=w2 {
            let mut dk = pool.get(size);
            dk.iter_mut().for_each(|x| *x = IMPOSSIBLE);
            a.0[v] = Some(dk);
        }
        let mut shadow: Vec<Option<Vec<i8>>> = if want_shadow {
            vec![None; self.m]
        } else {
            Vec::new()
        };
        let ip0 = i1 - i0;
        let jp0 = 0i64;
        if !use_el {
            a.0[z].as_mut().unwrap()[g.ix(jp0, ip0)] = 0.0;
        } else {
            if want_shadow {
                shadow[z] = Some(vec![0; size]);
            }
            let endsc = c.endsc[z];
            let span = (jp0 + j1) - (ip0 + i0) + 1;
            let esc = &c.esc[z];
            let az = a.0[z].as_mut().unwrap();
            let mut set = |ix: usize, val: f32, clamp: bool| {
                az[ix] = val;
                if clamp && az[ix] < IMPOSSIBLE {
                    az[ix] = IMPOSSIBLE;
                }
                if want_shadow {
                    shadow[z].as_mut().unwrap()[ix] = USED_EL;
                }
            };
            match self.sttype(z) {
                st::D | st::S => set(g.ix(jp0, ip0), endsc + self.el(span), false),
                st::MP => {
                    if !(i0 == i1 || j1 == j0) {
                        let v = endsc + self.el(span);
                        let v = v + pair_sc(esc, self.x(i1 - 1), self.x(j1 + 1));
                        set(g.ix(jp0 + 1, ip0 - 1), v, true);
                    }
                }
                st::ML | st::IL => {
                    if i0 != i1 {
                        let v = endsc + self.el(span) + single_sc(esc, self.x(i1 - 1));
                        set(g.ix(jp0, ip0 - 1), v, true);
                    }
                }
                st::MR | st::IR => {
                    if j1 != j0 {
                        let v = endsc + self.el(span) + single_sc(esc, self.x(j1 + 1));
                        set(g.ix(jp0 + 1, ip0), v, true);
                    }
                }
                _ => {}
            }
        }
        let mut touch = vec![0i32; self.m];
        for v in r..=w2 {
            touch[v] = c.cm.pnum[v];
        }
        if allow_begin && j0 - j1 == 0 && i1 - i0 == 0 {
            b = z as i32;
            bsc = a.at(z)[g.ix(0, 0)] + c.beginsc[z];
            if z == 0 {
                a.0[0].as_mut().unwrap()[g.ix(0, 0)] = bsc;
                if want_shadow {
                    shadow[0].as_mut().expect("shadow of state 0")[g.ix(0, 0)] = USED_LOCAL_BEGIN;
                }
            }
        }
        let nip = i1 - i0;
        for v in (r..w1).rev() {
            let t = self.sttype(v);
            let mut cur = pool.get(size);
            let mut sh: Vec<i8> = if want_shadow {
                vec![0; size]
            } else {
                Vec::new()
            };
            let imin = j1 - i0 - self.dmax[v] as i64 + 1;
            let imax = j1 - i0 - self.dmin[v] as i64 + 1;
            for jp in 0..=(j0 - j1) {
                let mut ip = 0;
                while ip < imin + jp && ip <= nip {
                    cur[g.ix(jp, ip)] = IMPOSSIBLE;
                    ip += 1;
                }
                let mut ip = if imax + jp > nip {
                    nip + 1
                } else {
                    imax + jp + 1
                };
                if ip < 0 {
                    ip = 0;
                }
                while ip <= nip {
                    cur[g.ix(jp, ip)] = IMPOSSIBLE;
                    ip += 1;
                }
            }
            if t == st::E || t == st::B || (t == st::S && v > r) {
                panic!("vinside: not a V problem");
            }
            macro_rules! rd {
                ($y:expr, $ix:expr) => {{
                    let y = $y;
                    if y == v { cur[$ix] } else { a.at(y)[$ix] }
                }};
            }
            let cf = self.cfirst(v);
            let cn = self.cnum(v);
            let tsc = &c.tsc[v];
            let endsc = c.endsc[v];
            let esc = &c.esc[v];
            let delta = state_delta(t) as i64;
            let el_ok = use_el && not_impossible(endsc);
            // one cell: children at child cell `cix`, then the emission
            macro_rules! cell {
                ($jp:expr, $ip:expr, $cix:expr, $emit:expr) => {{
                    let (jp, ip) = ($jp, $ip);
                    let ix = g.ix(jp, ip);
                    let cix = $cix;
                    let mut val = rd!(cf, cix) + tsc[0];
                    let mut s = 0i8;
                    if el_ok {
                        let e = endsc + self.el(((jp + j1) - (ip + i0) + 1) - delta);
                        if e > val {
                            val = endsc + self.el(((jp + j1) - (ip + i0) + 1) - delta);
                            s = USED_EL;
                        }
                    }
                    for yo in 1..cn {
                        let sc = rd!(cf + yo, cix) + tsc[yo];
                        if sc > val {
                            val = sc;
                            s = yo as i8;
                        }
                    }
                    val += $emit;
                    if val < IMPOSSIBLE {
                        val = IMPOSSIBLE;
                    }
                    cur[ix] = val;
                    if want_shadow {
                        sh[ix] = s;
                    }
                }};
            }
            match t {
                st::D | st::S => {
                    for jp in 0..=(j0 - j1) {
                        let mut ip = if imax + jp > nip { nip } else { imax + jp };
                        while ip >= imin + jp && ip >= 0 {
                            cell!(jp, ip, g.ix(jp, ip), 0.0);
                            ip -= 1;
                        }
                    }
                }
                st::MP => {
                    for ip in (0..=nip).rev() {
                        cur[g.ix(0, ip)] = IMPOSSIBLE;
                    }
                    for jp in 1..=(j0 - j1) {
                        let j = jp + j1;
                        cur[g.ix(jp, nip)] = IMPOSSIBLE;
                        let mut ip = if imax + jp > nip - 1 {
                            nip - 1
                        } else {
                            imax + jp
                        };
                        while ip >= imin + jp && ip >= 0 {
                            let i = ip + i0;
                            cell!(
                                jp,
                                ip,
                                g.ix(jp - 1, ip + 1),
                                pair_sc(esc, self.x(i), self.x(j))
                            );
                            ip -= 1;
                        }
                    }
                }
                st::ML | st::IL => {
                    for jp in 0..=(j0 - j1) {
                        cur[g.ix(jp, nip)] = IMPOSSIBLE;
                        let mut ip = if imax + jp > nip - 1 {
                            nip - 1
                        } else {
                            imax + jp
                        };
                        while ip >= imin + jp && ip >= 0 {
                            let i = ip + i0;
                            cell!(jp, ip, g.ix(jp, ip + 1), single_sc(esc, self.x(i)));
                            ip -= 1;
                        }
                    }
                }
                st::MR | st::IR => {
                    for ip in (0..=nip).rev() {
                        cur[g.ix(0, ip)] = IMPOSSIBLE;
                    }
                    for jp in 1..=(j0 - j1) {
                        let j = jp + j1;
                        let mut ip = if imax + jp > nip { nip } else { imax + jp };
                        while ip >= imin + jp && ip >= 0 {
                            cell!(jp, ip, g.ix(jp - 1, ip), single_sc(esc, self.x(j)));
                            ip -= 1;
                        }
                    }
                }
                _ => unreachable!(),
            }
            let top = g.ix(j0 - j1, 0);
            if allow_begin && cur[top] + c.beginsc[v] > bsc {
                b = v as i32;
                bsc = cur[top] + c.beginsc[v];
            }
            if allow_begin && v == 0 && bsc > cur[top] {
                cur[top] = bsc;
                if want_shadow {
                    sh[top] = USED_LOCAL_BEGIN;
                }
            }
            a.0[v] = Some(cur);
            if want_shadow {
                shadow[v] = Some(sh);
            }
            for y in cf..cf + cn {
                touch[y] -= 1;
                if touch[y] == 0 {
                    pool.put(a.0[y].take());
                }
            }
        }
        let sc = a.at(r)[g.ix(j0 - j1, 0)];
        VInsideOut {
            sc,
            alpha: a,
            pool,
            shadow,
            b,
            bsc,
        }
    }

    /// `voutside_b()`: Outside for a V problem.
    #[allow(clippy::too_many_arguments)]
    fn voutside(
        &self,
        r: usize,
        z: usize,
        i0: i64,
        i1: i64,
        j1: i64,
        j0: i64,
        use_el: bool,
        pool: Option<Pool>,
    ) -> (Mx, Pool) {
        let c = self.c;
        let m = self.m;
        let g = Vji {
            nj: j0 - j1 + 1,
            ni: i1 - i0 + 1,
        };
        let size = g.size();
        let mut pool = pool.unwrap_or_default();
        let mut beta = Mx::new(m);
        let mut br = pool.get(size);
        br.iter_mut().for_each(|x| *x = IMPOSSIBLE);
        br[g.ix(j0 - j1, 0)] = 0.0;
        beta.0[r] = Some(br);
        if use_el && self.local_end {
            let mut el = pool.get(size);
            el.iter_mut().for_each(|x| *x = IMPOSSIBLE);
            beta.0[m] = Some(el);
        }
        let endsc = c.endsc[r];
        if use_el && not_impossible(endsc) {
            let esc = &c.esc[r];
            let el = beta.0[m].as_mut().expect("EL deck");
            match self.sttype(r) {
                st::MP => {
                    if !(i0 == i1 || j1 == j0) {
                        let e = pair_sc(esc, self.x(i0), self.x(j0));
                        el[g.ix(j0 - j1 - 1, 1)] = endsc + self.el((j0 - 1) - (i0 + 1) + 1) + e;
                    }
                }
                st::ML | st::IL => {
                    if i0 != i1 {
                        let e = single_sc(esc, self.x(i0));
                        el[g.ix(j0 - j1, 1)] = endsc + self.el(j0 - (i0 + 1) + 1) + e;
                    }
                }
                st::MR | st::IR => {
                    if j0 != j1 {
                        let e = single_sc(esc, self.x(j0));
                        el[g.ix(j0 - j1 - 1, 0)] = endsc + self.el((j0 - 1) - i0 + 1) + e;
                    }
                }
                st::S | st::D => {
                    el[g.ix(j0 - j1, 0)] = endsc + self.el(j0 - i0 + 1);
                }
                t => panic!("voutside: bogus parent state {t}"),
            }
        }
        let mut touch = vec![0i32; m];
        for v in r..=z {
            touch[v] = if self.sttype(v) == st::B {
                2
            } else {
                c.cm.cnum[v]
            };
        }
        let nip = i1 - i0;
        for v in (r + 1)..=z {
            let imin = j1 - i0 - self.dmax[v] as i64 + 1;
            let imax = j1 - i0 - self.dmin[v] as i64 + 1;
            let mut cur = pool.get(size);
            cur.iter_mut().for_each(|x| *x = IMPOSSIBLE);
            if r == 0 && i0 == 1 && j0 == self.l && self.local_begin {
                let ix = g.ix(j0 - j1, 0);
                if c.beginsc[v] > cur[ix] {
                    cur[ix] = c.beginsc[v];
                }
            }
            macro_rules! rd {
                ($y:expr, $ix:expr) => {{
                    let y = $y;
                    if y == v { cur[$ix] } else { beta.at(y)[$ix] }
                }};
            }
            for jp in (0..=(j0 - j1)).rev() {
                let j = jp + j1;
                let mut ip = (imin + jp).max(0);
                while ip <= imax + jp && ip <= nip {
                    let i = ip + i0;
                    let ix = g.ix(jp, ip);
                    let mut best = cur[ix];
                    for y in self.parents(v) {
                        if y < r {
                            continue;
                        }
                        let voff = v - self.cfirst(y);
                        let tsc = c.tsc[y][voff];
                        let sc = match self.sttype(y) {
                            st::MP => {
                                if j == j0 || i == i0 {
                                    continue;
                                }
                                let e = pair_sc(&c.esc[y], self.x(i - 1), self.x(j + 1));
                                rd!(y, g.ix(jp + 1, ip - 1)) + tsc + e
                            }
                            st::ML | st::IL => {
                                if i == i0 {
                                    continue;
                                }
                                let e = single_sc(&c.esc[y], self.x(i - 1));
                                rd!(y, g.ix(jp, ip - 1)) + tsc + e
                            }
                            st::MR | st::IR => {
                                if j == j0 {
                                    continue;
                                }
                                let e = single_sc(&c.esc[y], self.x(j + 1));
                                rd!(y, g.ix(jp + 1, ip)) + tsc + e
                            }
                            st::S | st::E | st::D => rd!(y, ix) + tsc,
                            t => panic!("voutside: bogus child state {t}"),
                        };
                        if sc > best {
                            best = sc;
                        }
                    }
                    if best < IMPOSSIBLE {
                        best = IMPOSSIBLE;
                    }
                    cur[ix] = best;
                    ip += 1;
                }
            }
            let endsc = c.endsc[v];
            if use_el && not_impossible(endsc) {
                let t = self.sttype(v);
                let dv = state_delta(t) as i64;
                let esc = &c.esc[v];
                let el = beta.0[m].as_mut().expect("EL deck");
                for jp in (0..=(j0 - j1)).rev() {
                    let j = jp + j1;
                    let mut ip = (imin + jp + dv).max(0);
                    while ip <= imax + jp + dv && ip <= nip {
                        let i = ip + i0;
                        let span = j - i + 1;
                        let sc = match t {
                            st::MP => {
                                if j == j0 || i == i0 {
                                    ip += 1;
                                    continue;
                                }
                                let e = pair_sc(esc, self.x(i - 1), self.x(j + 1));
                                cur[g.ix(jp + 1, ip - 1)] + endsc + self.el(span) + e
                            }
                            st::ML | st::IL => {
                                if i == i0 {
                                    ip += 1;
                                    continue;
                                }
                                let e = single_sc(esc, self.x(i - 1));
                                cur[g.ix(jp, ip - 1)] + endsc + self.el(span) + e
                            }
                            st::MR | st::IR => {
                                if j == j0 {
                                    ip += 1;
                                    continue;
                                }
                                let e = single_sc(esc, self.x(j + 1));
                                cur[g.ix(jp + 1, ip)] + endsc + self.el(span) + e
                            }
                            st::S | st::D | st::E => cur[g.ix(jp, ip)] + endsc + self.el(span),
                            _ => panic!("voutside: bogus parent state {t}"),
                        };
                        let ix = g.ix(jp, ip);
                        if sc > el[ix] {
                            el[ix] = sc;
                        }
                        ip += 1;
                    }
                }
            }
            beta.0[v] = Some(cur);
            for y in self.parents(v) {
                touch[y] -= 1;
                if touch[y] == 0 {
                    pool.put(beta.0[y].take());
                }
            }
        }
        (beta, pool)
    }

    // ---------------------------------------------------------------- tracebacks

    /// `insideT()`: solve a whole subproblem with a shadow matrix and trace it back.
    fn inside_t(&mut self, r: usize, z: usize, i0: i64, j0: i64, allow_begin: bool) -> f32 {
        let out = self.inside(r, z, i0, j0, None, None, true, allow_begin);
        let g = Vjd { i0, w: j0 - i0 + 1 };
        let (sc, shadow, b) = (out.sc, out.shadow, out.b);
        drop(out.alpha);
        let m = self.m;
        let mut pda: Vec<i64> = Vec::new();
        let (mut v, mut j, mut i, mut d) = (r, j0, i0, j0 - i0 + 1);
        loop {
            if v < m && self.sttype(v) == st::B {
                let Shadow::K(ks) = &shadow[v] else {
                    panic!("no B shadow")
                };
                let k = ks[g.ix(j, d)] as i64;
                pda.push(j);
                pda.push(k);
                pda.push(self.tr.n() as i64 - 1);
                j -= k;
                d -= k;
                i = j - d + 1;
                let y = self.cfirst(v);
                let n = self.tr.n() as i32 - 1;
                self.tr.insert(n, LEFT, i as i32, j as i32, y as i32);
                v = y;
            } else if v == m || self.sttype(v) == st::E {
                let Some(bifparent) = pda.pop() else { break };
                d = pda.pop().unwrap();
                j = pda.pop().unwrap();
                v = self.tr.state[bifparent as usize] as usize;
                let y = self.cnum(v);
                i = j - d + 1;
                self.tr
                    .insert(bifparent as i32, RIGHT, i as i32, j as i32, y as i32);
                v = y;
            } else {
                let Shadow::Y(ys) = &shadow[v] else {
                    panic!("no shadow")
                };
                let yoffset = ys[g.ix(j, d)];
                match self.sttype(v) {
                    st::D | st::S => {}
                    st::MP => {
                        i += 1;
                        j -= 1;
                    }
                    st::ML | st::IL => i += 1,
                    st::MR | st::IR => j -= 1,
                    t => panic!("insideT: state type {t}"),
                }
                d = j - i + 1;
                let n = self.tr.n() as i32 - 1;
                if yoffset == USED_EL {
                    self.tr.insert(n, LEFT, i as i32, j as i32, m as i32);
                    v = m;
                } else if yoffset == USED_LOCAL_BEGIN {
                    self.tr.insert(n, LEFT, i as i32, j as i32, b);
                    v = b as usize;
                } else {
                    let y = self.cfirst(v) + yoffset as usize;
                    self.tr.insert(n, LEFT, i as i32, j as i32, y as i32);
                    v = y;
                }
            }
        }
        sc
    }

    /// `vinsideT()`: solve a V problem with a shadow matrix and trace it back.
    #[allow(clippy::too_many_arguments)]
    fn vinside_t(
        &mut self,
        r: usize,
        z: usize,
        i0: i64,
        i1: i64,
        j1: i64,
        j0: i64,
        use_el: bool,
        allow_begin: bool,
    ) -> f32 {
        if r == z {
            let n = self.tr.n() as i32 - 1;
            self.tr.insert(n, LEFT, i0 as i32, j0 as i32, r as i32);
            return 0.0;
        }
        let out = self.vinside(r, z, i0, i1, j1, j0, use_el, true, allow_begin);
        let g = Vji {
            nj: j0 - j1 + 1,
            ni: i1 - i0 + 1,
        };
        let (sc, shadow, b) = (out.sc, out.shadow, out.b);
        let m = self.m;
        let (mut v, mut j, mut i) = (r, j0, i0);
        loop {
            let (jp, ip) = (j - j1, i - i0);
            let yoffset = shadow[v].as_ref().expect("V shadow")[g.ix(jp, ip)];
            match self.sttype(v) {
                st::D | st::S => {}
                st::MP => {
                    i += 1;
                    j -= 1;
                }
                st::ML | st::IL => i += 1,
                st::MR | st::IR => j -= 1,
                t => panic!("vinsideT: state type {t}"),
            }
            let n = self.tr.n() as i32 - 1;
            if yoffset == USED_EL {
                self.tr.insert(n, LEFT, i as i32, j as i32, m as i32);
                break;
            } else if yoffset == USED_LOCAL_BEGIN {
                self.tr.insert(n, LEFT, i as i32, j as i32, b);
                v = b as usize;
                if !use_el && v == z {
                    break;
                }
            } else {
                let y = self.cfirst(v) + yoffset as usize;
                self.tr.insert(n, LEFT, i as i32, j as i32, y as i32);
                v = y;
                if !use_el && v == z {
                    break;
                }
            }
        }
        sc
    }
}

struct InsideOut {
    sc: f32,
    alpha: Mx,
    pool: Pool,
    shadow: Vec<Shadow>,
    b: i32,
    bsc: f32,
}

struct VInsideOut {
    sc: f32,
    alpha: Mx,
    pool: Pool,
    shadow: Vec<Option<Vec<i8>>>,
    b: i32,
    bsc: f32,
}
