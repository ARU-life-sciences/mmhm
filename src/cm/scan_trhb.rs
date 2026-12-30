//! HMM banded truncated scanners: Infernal's `TrCYKScanHB()` and `FTrInsideScanHB()`
//! (`cm_dpsearch_trunc.c`), for the pipeline passes that look for hits truncated at the ends
//! of the target (see [`super::trunc`]).
//!
//! Each state has up to four decks: J (the whole subtree inside the target), L (truncated on
//! the right: the subtree's left part only), R (truncated on the left) and T (B states: the
//! right part of the left subtree and the left part of the right one). A pass fills the J decks
//! and those of the modes it allows (`cm_TrFillFromPassIdx()`), for the states the bands mark
//! valid. The root has no recursion of its own: it only enters states by truncated begins,
//! whose penalties depend on the pass. Both scanners are one routine generic over the score
//! semiring: CYK takes the maximum, Inside the float log-sum (`FLogsum`), each cell's terms
//! combined in Infernal's order. The root's truncated begins take the maximum in both, as
//! Infernal's do. Hits are reported greedily with their mode (`ReportHitsGreedily()` with
//! `cm_hit_AllowTruncation()`), then overlaps are removed.

// public for dev/cmdump_hb_fmt.rs (tests/cm_hb_ref.rs, examples/cmdump_hb.rs), not API
#![doc(hidden)]
#![allow(clippy::too_many_arguments, clippy::needless_range_loop)]

use super::config::{Configured, KP};
use super::cp9::{EmitMap, emit_map};
use super::file::fnorm;
use super::hmmband::Bands;
use super::scan::{
    LOGSUM_TBL, Scan, ScanHit, dcount, flogsum_table, logsum2_t, null3_correction, remove_overlaps,
};
use super::trunc::{TrPenalties, fill_from_pass, pass, trmode};
use super::{IMPOSSIBLE, MAXCONNECT, nd, not_impossible, st};
use super::{state_delta, state_left_delta, state_right_delta};

/// Deck indices in [`TrHbMx::base`] (not `TRMODE_*` values).
const DJ: usize = 0;
const DL: usize = 1;
const DR: usize = 2;
const DT: usize = 3;
/// No deck.
const NONE: usize = usize::MAX;

/// An HMM banded truncated DP matrix (`CM_TR_HB_MX`): the J, L, R and T decks a scan fills,
/// in one array, state by state (a state's decks before its children's). A state's deck holds
/// row j (`jp = j - jmin[v]`) at `row[v][jp]` within the deck, d from `hdmin[v][jp]` to
/// `hdmax[v][jp]`; `base[x][v]` is where state v's deck x (0 J, 1 L, 2 R, 3 T) starts,
/// `usize::MAX` if the scan does not fill it, and `vstart[v]` where state v's decks start
/// (`vstart[M]` the end).
#[derive(Clone, Debug, Default)]
pub struct TrHbMx {
    pub dp: Vec<f32>,
    pub row: Vec<Vec<usize>>,
    pub base: [Vec<usize>; 4],
    pub vstart: Vec<usize>,
    pub ncells: usize,
}

impl TrHbMx {
    /// `cm_tr_hb_mx_GrowTo()` without its size check (the band computation makes it, with
    /// `Bands::tr_hb_mx_size()`): lay out the decks `deck[v]` (J, L, R, T) asks for, for bands
    /// `b`; every cell is IMPOSSIBLE. T decks are laid out only for B states and the root, the
    /// only states whose T cells are read.
    pub fn grow(&mut self, b: &Bands, sttype: &[u8], deck: &[[bool; 4]]) {
        let m = b.cm_m;
        self.row.resize(m, Vec::new());
        for x in 0..4 {
            self.base[x].clear();
        }
        self.vstart.clear();
        let mut cur = 0usize;
        for v in 0..m {
            let n = (b.jmax[v] - b.jmin[v] + 1).max(0) as usize;
            let r = &mut self.row[v];
            r.clear();
            let mut size = 0usize;
            for jp in 0..n {
                r.push(size);
                size += (b.hdmax[v][jp] - b.hdmin[v][jp] + 1).max(0) as usize;
            }
            self.vstart.push(cur);
            for x in 0..4 {
                if deck[v][x] && (x != DT || v == 0 || sttype[v] == st::B) {
                    self.base[x].push(cur);
                    cur += size;
                } else {
                    self.base[x].push(NONE);
                }
            }
        }
        self.vstart.push(cur);
        self.ncells = cur;
        self.dp.clear();
        self.dp.resize(cur, IMPOSSIBLE);
    }
}

/// What a truncated scan found: hits (each with its mode), the envelope of all subsequences
/// above `env_cutoff` (None if there is none) and the mode of the best one.
#[derive(Clone, Debug)]
pub struct TrHbScan {
    pub scan: Scan,
    pub env: Option<(i64, i64)>,
    pub mode: u8,
}

/// `TrCYKScanHB()` in pipeline pass `p` of residues `i0..=j0` (1-based; residue p is
/// `dsq[p-1]`) with bands `b` computed for that envelope and pass.
///
/// Hits score at least `cutoff` (after null3 if `null3`), overlaps removed, best first;
/// `scan.best` is the best score of any subsequence (`ret_sc`, before null3) and `mode` its
/// mode (`ret_mode`; `TRMODE_UNKNOWN` if every cell is IMPOSSIBLE); `env` the first and last
/// residue of all subsequences scoring at least `env_cutoff`.
///
/// Panics as Infernal fails: if `p` is not a truncated pass (2 to 5), if the bands allow no
/// mode for the root or a hit longer than `j0-i0+1`. The matrix size limit is not checked here.
pub fn tr_cyk_scan_hb(
    c: &Configured,
    trp: &TrPenalties,
    b: &Bands,
    mx: &mut TrHbMx,
    p: usize,
    dsq: &[u8],
    i0: i64,
    j0: i64,
    cutoff: f32,
    null3: bool,
    env_cutoff: f32,
) -> TrHbScan {
    tr_scan_hb::<false>(c, trp, b, mx, p, dsq, i0, j0, cutoff, null3, env_cutoff)
}

/// `FTrInsideScanHB()`, as [`tr_cyk_scan_hb`].
pub fn ftr_inside_scan_hb(
    c: &Configured,
    trp: &TrPenalties,
    b: &Bands,
    mx: &mut TrHbMx,
    p: usize,
    dsq: &[u8],
    i0: i64,
    j0: i64,
    cutoff: f32,
    null3: bool,
    env_cutoff: f32,
) -> TrHbScan {
    tr_scan_hb::<true>(c, trp, b, mx, p, dsq, i0, j0, cutoff, null3, env_cutoff)
}

/// One term of a cell: `ESL_MAX(old, sc)` for CYK, `FLogsum(old, sc)` for Inside.
#[inline(always)]
fn comb<const INS: bool>(lt: &[f32; LOGSUM_TBL], old: f32, sc: f32) -> f32 {
    if INS {
        logsum2_t(lt, old, sc)
    } else if old > sc {
        old
    } else {
        sc
    }
}

/// `ESL_MAX(x, IMPOSSIBLE)`.
#[inline(always)]
fn maximp(x: f32) -> f32 {
    if x > IMPOSSIBLE { x } else { IMPOSSIBLE }
}

/// A child state y of a cell, for one j: its flags (J, L, R, T), d band, the start of its row
/// in the J, L and R decks (meaningless where its flag is off: y has no such deck) and the
/// transition score.
#[derive(Clone, Copy, Default)]
struct Child {
    on: [bool; 4],
    lo: i32,
    hi: i32,
    r: [usize; 3],
    tsc: f32,
}

impl Child {
    #[inline(always)]
    fn new(
        base: &[Vec<usize>; 4],
        row: &[Vec<usize>],
        hdmin: &[Vec<i32>],
        hdmax: &[Vec<i32>],
        deck: &[[bool; 4]],
        y: usize,
        jpy: usize,
        tsc: f32,
    ) -> Child {
        let r = row[y][jpy];
        Child {
            on: deck[y],
            lo: hdmin[y][jpy],
            hi: hdmax[y][jpy],
            r: [
                base[DJ][y].wrapping_add(r),
                base[DL][y].wrapping_add(r),
                base[DR][y].wrapping_add(r),
            ],
            tsc,
        }
    }
}

/// `dst[i] = comb(dst[i], src[i] + z)` for every i: a run of cells from one child cell each.
#[inline(always)]
fn run<const INS: bool>(lt: &[f32; LOGSUM_TBL], dst: &mut [f32], src: &[f32], z: f32) {
    for (o, &s) in dst.iter_mut().zip(src) {
        *o = comb::<INS>(lt, *o, s + z);
    }
}

/// The recursion of `TrCYKScanHB()` / `FTrInsideScanHB()` for states M-1 down to 1, the decks
/// `deck[v]` (J, L, R, T) only. `el_sc[d]` is the local end score of d residues.
#[inline(never)]
fn fill<const INS: bool>(
    c: &Configured,
    b: &Bands,
    mx: &mut TrHbMx,
    deck: &[[bool; 4]],
    dsq: &[u8],
    el_sc: &[f32],
) {
    let cm = &c.cm;
    let lt = flogsum_table();
    let (jmin, jmax, hdmin, hdmax) = (&b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    let res = |p: i32| dsq[(p - 1) as usize] as usize;
    let TrHbMx {
        dp: a,
        row,
        base,
        vstart,
        ..
    } = mx;
    let (row, base, vstart) = (&*row, &*base, &*vstart);
    // the start of row jp of deck x of state v
    let rs = |x: usize, v: usize, jp: i32| base[x][v] + row[v][jp as usize];

    for v in (1..cm.m).rev() {
        let t = cm.sttype[v];
        let sd = state_delta(t) as i32;
        let sdl = state_left_delta(t) as i32;
        let sdr = state_right_delta(t) as i32;
        let esc_v = &c.oesc[v];
        let tsc_v = &c.tsc[v];
        let lmesc_v = &c.lmesc[v];
        let rmesc_v = &c.rmesc[v];
        let [dj, dl, dr, dt] = deck[v];
        let (c0, cn) = (cm.cfirst[v] as usize, cm.cnum[v] as usize);

        if not_impossible(c.endsc[v]) {
            for j in jmin[v]..=jmax[v] {
                let jp = j - jmin[v];
                let lo = hdmin[v][jp as usize];
                for (x, on, s) in [(DJ, dj, sd), (DL, dl, sdl), (DR, dr, sdr)] {
                    if on {
                        let r = rs(x, v, jp);
                        for d in lo.max(s)..=hdmax[v][jp as usize] {
                            a[r + (d - lo) as usize] = el_sc[(d - s) as usize] + c.endsc[v];
                        }
                    }
                }
            }
        }

        if t == st::E {
            for j in jmin[v]..=jmax[v] {
                let jp = j - jmin[v];
                for (x, on) in [(DJ, dj), (DL, dl), (DR, dr)] {
                    if on {
                        a[rs(x, v, jp)] = 0.0;
                    }
                }
            }
        } else if t == st::ML || t == st::IL || t == st::MR || t == st::IR {
            // Singlet emitters, which may self-transit: each cell is finished before the next
            // d. ML/IL: J and L emit i, R reads children at d (i not emitted) but never v.
            // MR/IR: J and R emit j, L reads children at j and d (j not emitted) but never v.
            let left = t == st::ML || t == st::IL;
            // the deck x of the marginal mode that does not emit: R for left, L for right
            let (xe, xn, de, dn) = if left {
                (DL, DR, dl, dr)
            } else {
                (DR, DL, dr, dl)
            };
            let mut ch = [Child::default(); MAXCONNECT];
            let mut chn = [Child::default(); MAXCONNECT];
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                let (lo, hi) = (hdmin[v][jp], hdmax[v][jp]);
                if lo > hi {
                    continue;
                }
                // children for J and the emitting marginal mode: at j - sdr, d - sd
                let mut ny = 0;
                if dj || de {
                    for yo in 0..cn {
                        let y = c0 + yo;
                        let jy = j - sdr;
                        if jy >= jmin[y] && jy <= jmax[y] {
                            ch[ny] = Child::new(
                                base,
                                row,
                                hdmin,
                                hdmax,
                                deck,
                                y,
                                (jy - jmin[y]) as usize,
                                tsc_v[yo],
                            );
                            ny += 1;
                        }
                    }
                }
                // children for the other marginal mode: ML/IL at j - sdr, MR/IR at j; never v
                let mut nn = 0;
                if dn {
                    for yo in 0..cn {
                        let y = c0 + yo;
                        let jy = if left { j - sdr } else { j };
                        if y != v && jy >= jmin[y] && jy <= jmax[y] {
                            chn[nn] = Child::new(
                                base,
                                row,
                                hdmin,
                                hdmax,
                                deck,
                                y,
                                (jy - jmin[y]) as usize,
                                tsc_v[yo],
                            );
                            nn += 1;
                        }
                    }
                }
                let rv = row[v][jp];
                let (cj, ce, cnn) = (
                    base[DJ][v].wrapping_add(rv),
                    base[xe][v].wrapping_add(rv),
                    base[xn][v].wrapping_add(rv),
                );
                for d in lo..=hi {
                    let dpv = (d - lo) as usize;
                    if dj || de {
                        let ds = d - sd;
                        for y in &ch[..ny] {
                            if (y.on[DJ] || y.on[xe]) && ds >= y.lo && ds <= y.hi {
                                let dpy = (ds - y.lo) as usize;
                                if dj && y.on[DJ] {
                                    a[cj + dpv] =
                                        comb::<INS>(lt, a[cj + dpv], a[y.r[DJ] + dpy] + y.tsc);
                                }
                                if de && y.on[xe] {
                                    a[ce + dpv] =
                                        comb::<INS>(lt, a[ce + dpv], a[y.r[xe] + dpy] + y.tsc);
                                }
                            }
                        }
                        let x = if left { res(j - d + 1) } else { res(j) };
                        if dj {
                            a[cj + dpv] = maximp(a[cj + dpv] + esc_v[x]);
                        }
                        if de {
                            let e = if d >= 2 {
                                a[ce + dpv] + esc_v[x]
                            } else {
                                esc_v[x]
                            };
                            a[ce + dpv] = maximp(e);
                        }
                    }
                }
                if dn {
                    // The other marginal mode reads only children, never v's J or emitting
                    // cells: Infernal fills it after each d (ML/IL) or after every j (MR/IR),
                    // which is the same as here
                    for d in lo..=hi {
                        let dpv = (d - lo) as usize;
                        let mut sc = a[cnn + dpv];
                        for y in &chn[..nn] {
                            if (y.on[DJ] || y.on[xn]) && d >= y.lo && d <= y.hi {
                                let dpy = (d - y.lo) as usize;
                                if y.on[DJ] {
                                    sc = comb::<INS>(lt, sc, a[y.r[DJ] + dpy] + y.tsc);
                                }
                                if y.on[xn] {
                                    sc = comb::<INS>(lt, sc, a[y.r[xn] + dpy] + y.tsc);
                                }
                            }
                        }
                        a[cnn + dpv] = sc;
                    }
                }
            }
        } else if t == st::MP {
            for yo in 0..cn {
                let y = c0 + yo;
                let [djy, dly, dry, _] = deck[y];
                let tsc = tsc_v[yo];
                // J and R: children at j - 1 (J: d - 2, R: d - 1)
                if (dj && djy) || (dr && (djy || dry)) {
                    let jn = jmin[v].max(jmin[y] + sdr);
                    let jx = jmax[v].min(jmax[y] + sdr);
                    for j in jn..=jx {
                        let jpv = j - jmin[v];
                        let jpy = j - jmin[y] - sdr;
                        let (vlo, vhi) = (hdmin[v][jpv as usize], hdmax[v][jpv as usize]);
                        let (ylo, yhi) = (hdmin[y][jpy as usize], hdmax[y][jpy as usize]);
                        if dj && djy {
                            let (rv, ry) = (rs(DJ, v, jpv), rs(DJ, y, jpy));
                            for d in vlo.max(ylo + sd)..=vhi.min(yhi + sd) {
                                let cl = rv + (d - vlo) as usize;
                                let sc = a[ry + (d - sd - ylo) as usize] + tsc;
                                a[cl] = comb::<INS>(lt, a[cl], sc);
                            }
                        }
                        if dr && (dry || djy) {
                            let rv = rs(DR, v, jpv);
                            for d in vlo.max(ylo + sdr)..=vhi.min(yhi + sdr) {
                                let cl = rv + (d - vlo) as usize;
                                let dpy = (d - sdr - ylo) as usize;
                                if djy {
                                    let sc = a[rs(DJ, y, jpy) + dpy] + tsc;
                                    a[cl] = comb::<INS>(lt, a[cl], sc);
                                }
                                if dry {
                                    let sc = a[rs(DR, y, jpy) + dpy] + tsc;
                                    a[cl] = comb::<INS>(lt, a[cl], sc);
                                }
                            }
                        }
                    }
                }
                // L: children at j and d - 1
                if dl && (dly || djy) {
                    let jn = jmin[v].max(jmin[y]);
                    let jx = jmax[v].min(jmax[y]);
                    for j in jn..=jx {
                        let jpv = j - jmin[v];
                        let jpy = j - jmin[y];
                        let (vlo, vhi) = (hdmin[v][jpv as usize], hdmax[v][jpv as usize]);
                        let (ylo, yhi) = (hdmin[y][jpy as usize], hdmax[y][jpy as usize]);
                        let rv = rs(DL, v, jpv);
                        for d in vlo.max(ylo + sdr)..=vhi.min(yhi + sdr) {
                            let cl = rv + (d - vlo) as usize;
                            let dpy = (d - sdr - ylo) as usize;
                            if djy {
                                let sc = a[rs(DJ, y, jpy) + dpy] + tsc;
                                a[cl] = comb::<INS>(lt, a[cl], sc);
                            }
                            if dly {
                                let sc = a[rs(DL, y, jpy) + dpy] + tsc;
                                a[cl] = comb::<INS>(lt, a[cl], sc);
                            }
                        }
                    }
                }
            }
            // emissions, then every cell at least IMPOSSIBLE
            for j in jmin[v]..=jmax[v] {
                let jp = j - jmin[v];
                let (lo, hi) = (hdmin[v][jp as usize], hdmax[v][jp as usize]);
                if lo > hi {
                    continue;
                }
                let xj = res(j);
                let mut i = j - lo + 1;
                for d in lo..=hi {
                    let dpv = (d - lo) as usize;
                    let xi = res(i);
                    if d >= 2 {
                        if dj {
                            a[rs(DJ, v, jp) + dpv] += esc_v[xi * KP + xj];
                        }
                        if dl {
                            a[rs(DL, v, jp) + dpv] += lmesc_v[xi];
                        }
                        if dr {
                            a[rs(DR, v, jp) + dpv] += rmesc_v[xj];
                        }
                    } else {
                        if dj {
                            a[rs(DJ, v, jp) + dpv] = IMPOSSIBLE;
                        }
                        if dl {
                            a[rs(DL, v, jp) + dpv] = lmesc_v[xi];
                        }
                        if dr {
                            a[rs(DR, v, jp) + dpv] = rmesc_v[xj];
                        }
                    }
                    i -= 1;
                }
                for (x, on) in [(DJ, dj), (DL, dl), (DR, dr)] {
                    if on {
                        let r = rs(x, v, jp);
                        for dp in 0..(hi - lo + 1).max(0) as usize {
                            a[r + dp] = maximp(a[r + dp]);
                        }
                    }
                }
            }
        } else if t != st::B {
            // D and S states: no emission; the children come after v in the matrix
            let off = vstart[v + 1];
            let (av, ach) = a.split_at_mut(off);
            for yo in 0..cn {
                let y = c0 + yo;
                let [djy, dly, dry, _] = deck[y];
                let tsc = tsc_v[yo];
                let on = [dj && djy, dl && dly, dr && dry];
                if !(on[0] || on[1] || on[2]) {
                    continue;
                }
                let jn = jmin[v].max(jmin[y] + sdr);
                let jx = jmax[v].min(jmax[y] + sdr);
                for j in jn..=jx {
                    let jpv = (j - jmin[v]) as usize;
                    let jpy = (j - jmin[y] - sdr) as usize;
                    let (vlo, vhi) = (hdmin[v][jpv], hdmax[v][jpv]);
                    let (ylo, yhi) = (hdmin[y][jpy], hdmax[y][jpy]);
                    let dn = vlo.max(ylo + sd);
                    let dx = vhi.min(yhi + sd);
                    if dn > dx {
                        continue;
                    }
                    let n = (dx - dn + 1) as usize;
                    let ov = row[v][jpv] + (dn - vlo) as usize;
                    let oy = row[y][jpy] + (dn - sd - ylo) as usize;
                    for x in 0..3 {
                        if on[x] {
                            let src = &ach[base[x][y] - off + oy..][..n];
                            run::<INS>(lt, &mut av[base[x][v] + ov..][..n], src, tsc);
                        }
                    }
                    // d == 0: no L or R parse
                    if dn == 0 {
                        if dl {
                            av[base[DL][v] + ov] = IMPOSSIBLE;
                        }
                        if dr {
                            av[base[DR][v] + ov] = IMPOSSIBLE;
                        }
                    }
                }
            }
        } else {
            // B: left subtree y ends at j - k, right subtree z is j - k + 1..=j
            let y = c0;
            let z = cn;
            let [djy, dly, dry, _] = deck[y];
            let [djz, dlz, drz, _] = deck[z];
            // For each k, the d with cells (j-k, d-k) in y's band are a run, contiguous in
            // v's and y's rows: k outer keeps each cell's terms in Infernal's order (k up).
            let do_j = dj && djy && djz;
            let do_l = dl && djy && dlz;
            let do_r = dr && dry && djz;
            let do_t = dt && dry && dlz;
            if do_j || do_l || do_r || do_t {
                // v's decks come before its children's
                let off = vstart[v + 1];
                let (av, ach) = a.split_at_mut(off);
                let ch = |x: usize, s: usize| base[x][s].wrapping_sub(off);
                let (bjy, bry, bjz, blz) = (ch(DJ, y), ch(DR, y), ch(DJ, z), ch(DL, z));
                let (bjv, blv, brv, btv) = (base[DJ][v], base[DL][v], base[DR][v], base[DT][v]);
                let (hyn, hyx, ry) = (&hdmin[y][..], &hdmax[y][..], &row[y][..]);
                let jn = jmin[v].max(jmin[z]);
                let jx = jmax[v].min(jmax[z]);
                for j in jn..=jx {
                    let jpv = (j - jmin[v]) as usize;
                    let jpy = j - jmin[y];
                    let jpz = (j - jmin[z]) as usize;
                    let (zlo, zhi) = (hdmin[z][jpz], hdmax[z][jpz]);
                    let kn = (j - jmax[y]).max(zlo).max(0);
                    let kx = jpy.min(zhi);
                    let (vlo, vhi) = (hdmin[v][jpv], hdmax[v][jpv]);
                    let (rv, rz) = (row[v][jpv], row[z][jpz]);
                    for k in kn..=kx {
                        let jyk = (jpy - k) as usize;
                        let ylo = hyn[jyk];
                        let dn = vlo.max(ylo + k);
                        let dx = vhi.min(hyx[jyk] + k);
                        if dn > dx {
                            continue;
                        }
                        let n = (dx - dn + 1) as usize;
                        let ov = rv + (dn - vlo) as usize;
                        let oy = ry[jyk] + (dn - k - ylo) as usize;
                        let kz = rz + (k - zlo) as usize;
                        if do_j {
                            let zs = ach[bjz + kz];
                            run::<INS>(lt, &mut av[bjv + ov..][..n], &ach[bjy + oy..][..n], zs);
                        }
                        if do_l {
                            let zs = ach[blz + kz];
                            run::<INS>(lt, &mut av[blv + ov..][..n], &ach[bjy + oy..][..n], zs);
                        }
                        if do_r {
                            let zs = ach[bjz + kz];
                            run::<INS>(lt, &mut av[brv + ov..][..n], &ach[bry + oy..][..n], zs);
                        }
                        if do_t && k != 0 {
                            // and d != k: both subtrees keep a residue
                            let zs = ach[blz + kz];
                            let dst = &mut av[btv + ov..][..n];
                            let src = &ach[bry + oy..][..n];
                            if k < dn || k > dx {
                                run::<INS>(lt, dst, src, zs);
                            } else {
                                let s = (k - dn) as usize;
                                run::<INS>(lt, &mut dst[..s], &src[..s], zs);
                                run::<INS>(lt, &mut dst[s + 1..], &src[s + 1..], zs);
                            }
                        }
                    }
                }
            }
            // L: the left subtree alone; R: the right subtree alone (no score)
            for (x, sub, onj, onx) in [(DL, y, djy, dly), (DR, z, djz, drz)] {
                if !(deck[v][x] && (onj || onx)) {
                    continue;
                }
                let jn = jmin[v].max(jmin[sub]);
                let jx = jmax[v].min(jmax[sub]);
                for j in jn..=jx {
                    let jpv = j - jmin[v];
                    let jps = j - jmin[sub];
                    let (vlo, vhi) = (hdmin[v][jpv as usize], hdmax[v][jpv as usize]);
                    let (slo, shi) = (hdmin[sub][jps as usize], hdmax[sub][jps as usize]);
                    let rv = rs(x, v, jpv);
                    for d in vlo.max(slo)..=vhi.min(shi) {
                        let cl = rv + (d - vlo) as usize;
                        let dps = (d - slo) as usize;
                        if onj {
                            let sc = a[rs(DJ, sub, jps) + dps];
                            a[cl] = comb::<INS>(lt, a[cl], sc);
                        }
                        if onx {
                            let sc = a[rs(x, sub, jps) + dps];
                            a[cl] = comb::<INS>(lt, a[cl], sc);
                        }
                    }
                }
            }
        }
    }
}

/// `cm_hit_AllowTruncation()`: whether a hit `start..=stop` of mode `mode` rooted at state
/// `b` may be reported in pass `p` of envelope `i0..=j0`.
fn allow_truncation(
    c: &Configured,
    em: &EmitMap,
    p: usize,
    start: i64,
    stop: i64,
    i0: i64,
    j0: i64,
    mode: u8,
    b: i32,
) -> bool {
    if p == pass::STD_ANY || p == pass::P5_AND_3P_ANY || p == pass::HMM_ONLY_ANY {
        return true;
    }
    if start == i0 && stop == j0 {
        return true;
    }
    let cm = &c.cm;
    let n = cm.ndidx[b as usize];
    let t = cm.ndtype[n];
    let lpos = if t == nd::MATP || t == nd::MATL {
        em.lpos[n]
    } else {
        em.lpos[n] + 1
    };
    let rpos = if t == nd::MATP || t == nd::MATR {
        em.rpos[n]
    } else {
        em.rpos[n] - 1
    };
    let clen = cm.clen as i32;
    if c.local() {
        match mode {
            trmode::J => true,
            trmode::L => stop == j0,
            trmode::R => start == i0,
            _ => false,
        }
    } else {
        match mode {
            trmode::J => lpos == 1 && rpos == clen,
            trmode::L => stop == j0 && lpos == 1,
            trmode::R => start == i0 && rpos == clen,
            _ => false,
        }
    }
}

/// `ReportHitsGreedily()` with modes (`bestmode` non-NULL): for each hit length d whose best
/// parse ends at `j`, a hit if its mode is allowed in pass `p`, and it scores above every
/// shorter one reported at `j` (after null3) and at least `cutoff`.
fn report_hits_greedily(
    c: &Configured,
    em: Option<&EmitMap>,
    p: usize,
    j: i64,
    dmin: i32,
    dmax: i32,
    bestsc: &[f32],
    bestr: &[i32],
    bestmode: &[u8],
    w: usize,
    act: &[[f64; 4]],
    i0: i64,
    j0: i64,
    cutoff: f32,
    out: &mut Vec<ScanHit>,
) {
    if dmin > dmax {
        return;
    }
    let mut max_reported = IMPOSSIBLE;
    for d in dmin.max(1)..=dmax {
        let i = j - d as i64 + 1;
        let mode = bestmode[d as usize];
        let mut sc = bestsc[d as usize];
        if !(sc > max_reported && sc >= cutoff && not_impossible(sc)) {
            continue;
        }
        let allowed = match em {
            Some(em) => allow_truncation(c, em, p, i, j, i0, j0, mode, bestr[d as usize]),
            None => true,
        };
        if !allowed {
            continue;
        }
        if !act.is_empty() {
            let ip = (i - i0 + 1) as usize;
            let jp = (j - i0 + 1) as usize;
            let (hi, lo) = (&act[jp % (w + 1)], &act[(ip - 1) % (w + 1)]);
            let mut comp = [0.0f32; 4];
            for a in 0..4 {
                comp[a] = (hi[a] - lo[a]) as f32;
            }
            fnorm(&mut comp);
            sc -= null3_correction(&c.cm.null, &comp, d as usize, c.cm.null3_omega);
            if !(sc > max_reported && sc >= cutoff) {
                continue;
            }
        }
        out.push(ScanHit {
            start: i,
            stop: j,
            root: bestr[d as usize],
            score: sc,
            mode,
        });
        max_reported = sc;
    }
}

fn tr_scan_hb<const INS: bool>(
    c: &Configured,
    trp: &TrPenalties,
    b: &Bands,
    mx: &mut TrHbMx,
    p: usize,
    dsq: &[u8],
    i0: i64,
    j0: i64,
    cutoff: f32,
    null3: bool,
    env_cutoff: f32,
) -> TrHbScan {
    let name = if INS {
        "FTrInsideScanHB()"
    } else {
        "TrCYKScanHB()"
    };
    let cm = &c.cm;
    let m = cm.m;
    let (fill_l, fill_r, fill_t) =
        fill_from_pass(p).unwrap_or_else(|| panic!("{name}, unexpected pass idx: {p}"));
    let deck: Vec<[bool; 4]> = (0..m)
        .map(|v| {
            [
                b.jvalid[v],
                b.lvalid[v] && fill_l,
                b.rvalid[v] && fill_r,
                b.tvalid[v] && fill_t,
            ]
        })
        .collect();
    let [dj0, dl0, dr0, dt0] = deck[0];
    assert!(
        dj0 || dl0 || dr0 || dt0,
        "{name}: no marginal mode is allowed for state 0"
    );
    mx.grow(b, &cm.sttype, &deck);
    let w = (j0 - i0 + 1) as usize;
    let (jmin, jmax, hdmin, hdmax) = (&b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    for j in jmin[0]..=jmax[0] {
        let jp = (j - jmin[0]) as usize;
        assert!(
            hdmax[0][jp] <= w as i32,
            "{name}, band allows a hit (j:{j} hdmax[0][j]:{}) greater than j0-i0+1 ({w})",
            hdmax[0][jp]
        );
    }
    let el_sc: Vec<f32> = (0..=w).map(|d| c.el_selfsc * d as f32).collect();
    let act = if null3 {
        let mut act = vec![[0.0f64; 4]; w + 1];
        for j in i0..=j0 {
            let jp = (j - i0 + 1) as usize;
            act[jp % (w + 1)] = act[(jp - 1) % (w + 1)];
            dcount(&mut act[jp % (w + 1)], dsq[(j - 1) as usize]);
        }
        act
    } else {
        Vec::new()
    };
    fill::<INS>(c, b, mx, &deck, dsq, &el_sc);

    // the root: truncated begins into every state (the maximum, in Inside too), then hits
    let pty = trp.for_pass(p, c.local());
    let em = if p == pass::STD_ANY || p == pass::P5_AND_3P_ANY || p == pass::HMM_ONLY_ANY {
        None
    } else {
        Some(emit_map(cm))
    };
    let TrHbMx {
        dp: a, row, base, ..
    } = mx;
    let (row, base) = (&*row, &*base);
    let rs = |x: usize, v: usize, jp: i32| base[x][v] + row[v][jp as usize];
    let mut bestsc = vec![IMPOSSIBLE; w + 1];
    let mut bestr = vec![0i32; w + 1];
    let mut bestmode = vec![trmode::UNKNOWN; w + 1];
    let mut tmp: Vec<ScanHit> = Vec::new();
    for j in jmin[0]..=jmax[0] {
        let jpv = j - jmin[0];
        bestr.fill(0);
        bestsc.fill(IMPOSSIBLE);
        bestmode.fill(trmode::UNKNOWN);
        let (vlo, vhi) = (hdmin[0][jpv as usize], hdmax[0][jpv as usize]);
        for y in 1..m {
            let pen = pty[y];
            if !(not_impossible(pen) && j >= jmin[y] && j <= jmax[y]) {
                continue;
            }
            let jpy = j - jmin[y];
            let (ylo, yhi) = (hdmin[y][jpy as usize], hdmax[y][jpy as usize]);
            let (dn, dx) = (vlo.max(ylo), vhi.min(yhi));
            let is_b = cm.sttype[y] == st::B;
            for (x, mode, on) in [
                (DJ, trmode::J, dj0 && deck[y][DJ]),
                (DL, trmode::L, dl0 && deck[y][DL]),
                (DR, trmode::R, dr0 && deck[y][DR]),
                (DT, trmode::T, dt0 && deck[y][DT] && is_b),
            ] {
                if !on {
                    continue;
                }
                let (rv, ry) = (rs(x, 0, jpv), rs(x, y, jpy));
                for d in dn..=dx {
                    let sc = a[ry + (d - ylo) as usize] + pen;
                    let cl = rv + (d - vlo) as usize;
                    if sc > a[cl] {
                        a[cl] = sc;
                        if sc > bestsc[d as usize] {
                            bestsc[d as usize] = sc;
                            bestmode[d as usize] = mode;
                            bestr[d as usize] = y as i32;
                        }
                    }
                }
            }
        }
        report_hits_greedily(
            c,
            em.as_ref(),
            p,
            j as i64,
            vlo,
            vhi,
            &bestsc,
            &bestr,
            &bestmode,
            w,
            &act,
            i0,
            j0,
            cutoff,
            &mut tmp,
        );
    }

    // the best score and its mode, and the envelope
    let mut vsc_root = IMPOSSIBLE;
    let mut vmode_root = trmode::UNKNOWN;
    let mut envi = j0 + 1;
    let mut envj = i0 - 1;
    let decks = [
        (DJ, trmode::J, dj0),
        (DL, trmode::L, dl0),
        (DR, trmode::R, dr0),
        (DT, trmode::T, dt0),
    ];
    for j in jmin[0]..=jmax[0] {
        let jpv = j - jmin[0];
        let (vlo, vhi) = (hdmin[0][jpv as usize], hdmax[0][jpv as usize]);
        let n = (vhi - vlo + 1).max(0) as usize;
        for dp in 0..n {
            for (x, mode, on) in decks {
                if on {
                    let sc = a[rs(x, 0, jpv) + dp];
                    if sc > vsc_root {
                        vsc_root = sc;
                        vmode_root = mode;
                    }
                }
            }
        }
        for dp in 0..n {
            if decks
                .iter()
                .any(|&(x, _, on)| on && a[rs(x, 0, jpv) + dp] >= env_cutoff)
            {
                let i = j as i64 - (dp as i64 + vlo as i64) + 1;
                envi = envi.min(i);
                envj = envj.max(j as i64);
            }
        }
    }
    let env = if envi == j0 + 1 {
        None
    } else {
        Some((envi, envj))
    };
    TrHbScan {
        scan: Scan {
            hits: remove_overlaps(tmp),
            best: vsc_root,
        },
        env,
        mode: vmode_root,
    }
}
