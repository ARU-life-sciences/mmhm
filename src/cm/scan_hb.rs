//! HMM banded scanners: Infernal's `FastCYKScanHB()` and `FastFInsideScanHB()`
//! (`cm_dpsearch.c`), which score every subsequence of an envelope that the HMM bands allow,
//! with the banded matrix of `cm_hb_mx.c` (`CM_HB_MX`), null3 correction and greedy hit
//! reporting as the other scanners.
//!
//! Both are one routine, generic over how a cell combines its terms: the maximum (CYK) or the
//! float log-sum (`FLogsum`, Inside); local begins take the maximum in both, as in Infernal.
//! The fill of the states below the root, `fill`, is shared with the HMM banded alignment
//! (`cm_InsideAlignHB()` and `cm_CYKInsideAlignHB()` fill the same cells the same way).

// public for dev/cmdump_hb_fmt.rs (tests/cm_hb_ref.rs, examples/cmdump_hb.rs), not API
#![doc(hidden)]
#![allow(
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::explicit_counter_loop,
    clippy::neg_cmp_op_on_partial_ord
)]

use super::config::{Configured, KP};
use super::hmmband::Bands;
use super::scan::report_greedily;
use super::scan::{
    Bands as QdbBands, Scan, ScanHit, ScanOpts, dcount, flogsum_table, logsum2_t, remove_overlaps,
};
use super::{IMPOSSIBLE, not_impossible, st, state_delta, state_right_delta};

/// An HMM banded DP matrix (`CM_HB_MX`): for state v, end j in `jmin[v]..=jmax[v]` and length
/// d in `hdmin[v][j-jmin[v]]..=hdmax[v][...]`, cell `dp[row[v][j-jmin[v]] + d - hdmin]`;
/// with local ends, an EL deck after the states, row j (0..=L) holding d in 0..=j.
#[derive(Clone, Debug, Default)]
pub struct HbMx {
    pub dp: Vec<f32>,
    pub row: Vec<Vec<usize>>,
    /// Where each state's cells start (`vstart[v]`), and `vstart[M]` where the EL deck does.
    pub vstart: Vec<usize>,
    pub el_row: Vec<usize>,
    pub ncells: usize,
}

impl HbMx {
    /// `cm_hb_mx_GrowTo()`: lay the matrix out for bands `b` and a subsequence of length `l`;
    /// every cell is IMPOSSIBLE.
    pub fn grow(&mut self, b: &Bands, l: usize, local_end: bool) {
        self.row.resize(b.cm_m, Vec::new());
        let mut cur = 0usize;
        self.vstart.clear();
        for v in 0..b.cm_m {
            self.vstart.push(cur);
            let n = (b.jmax[v] - b.jmin[v] + 1).max(0) as usize;
            let r = &mut self.row[v];
            r.clear();
            for jp in 0..n {
                r.push(cur);
                cur += (b.hdmax[v][jp] - b.hdmin[v][jp] + 1).max(0) as usize;
            }
        }
        self.vstart.push(cur);
        self.el_row.clear();
        if local_end {
            for jp in 0..=l {
                self.el_row.push(cur);
                cur += jp + 1;
            }
        }
        self.ncells = cur;
        self.dp.clear();
        self.dp.resize(cur, IMPOSSIBLE);
    }

    /// The cell of state v, j offset `jp` (`j - jmin[v]`) and d offset `dp` (`d - hdmin`).
    #[inline(always)]
    pub fn at(&self, v: usize, jp: usize, dp: usize) -> usize {
        self.row[v][jp] + dp
    }

    /// The EL deck cell for end j and length d.
    #[inline(always)]
    pub fn el(&self, j: usize, d: usize) -> usize {
        self.el_row[j] + d
    }
}

/// What an HMM banded scan found: hits (overlaps removed, best first), the best score of any
/// subsequence, and the envelope of all subsequences scoring at least the envelope cutoff
/// (`ret_envi`, `ret_envj`; None if there are none).
#[derive(Clone, Debug)]
pub struct HbScan {
    pub scan: Scan,
    pub env: Option<(i64, i64)>,
}

/// Fills every state but the root's local begins, from state M-1 down to 0, for residues
/// `dsq` (residue p is `dsq[p-1]`; the band coordinates are p's): the scanners' and the
/// banded alignments' recursion. `INS` sums with `FLogsum` (Inside), else takes the maximum
/// (CYK); `SH` also records the choices in `ysh` (child offset), indexed as the matrix, and
/// `ksh` (right subtree length of a B state), which holds the B states' cells only, as
/// `cm->kshadow` does: state v's at `kstart[v] + cell - mx.vstart[v]` (as
/// `cm_CYKInsideAlignHB()`).
#[inline(never)]
pub(crate) fn fill<const INS: bool, const SH: bool>(
    c: &Configured,
    b: &Bands,
    mx: &mut HbMx,
    dsq: &[u8],
    el_sc: &[f32],
    ysh: &mut [u8],
    ksh: &mut [i32],
    kstart: &[usize],
) {
    let cm = &c.cm;
    let lt = flogsum_table();
    let (jmin, jmax, hdmin, hdmax) = (&b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    let res = |p: i64| dsq[(p - 1) as usize] as usize;
    let alpha = &mut mx.dp;
    let row = &mx.row;
    let vstart = &mx.vstart;
    let at = |v: usize, jp: usize, dp: usize| row[v][jp] + dp;
    // one term of a cell
    macro_rules! comb {
        ($cell:expr, $a:ident, $sc:expr, $yo:expr) => {{
            let sc = $sc;
            if INS {
                $a = logsum2_t(lt, $a, sc);
            } else if SH {
                if sc > $a {
                    $a = sc;
                    ysh[$cell] = $yo as u8;
                }
            } else if !($a > sc) {
                $a = sc;
            }
        }};
    }

    for v in (0..cm.m).rev() {
        let t = cm.sttype[v];
        let sd = state_delta(t) as i32;
        let sdr = state_right_delta(t) as i32;
        let esc_v = &c.oesc[v];
        let tsc_v = &c.tsc[v];
        let (c0, cn) = (cm.cfirst[v] as usize, cm.cnum[v] as usize);
        if not_impossible(c.endsc[v]) {
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                for d in hdmin[v][jp]..=hdmax[v][jp] {
                    let dp = (d - hdmin[v][jp]) as usize;
                    alpha[at(v, jp, dp)] = el_sc[(d - sd) as usize] + c.endsc[v];
                }
            }
        }
        if t == st::E {
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                alpha[at(v, jp, 0)] = 0.0;
            }
        } else if t == st::IL || t == st::IR {
            // the children whose bands hold j - sdr: their d band, row start and transition
            let mut ch = [(0i32, 0i32, 0usize, 0.0f32, 0usize); super::MAXCONNECT];
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                let j_sdr = j - sdr;
                let mut nvalid = 0;
                for yo in 0..cn {
                    let y = c0 + yo;
                    if j_sdr >= jmin[y] && j_sdr <= jmax[y] {
                        let jpy = (j_sdr - jmin[y]) as usize;
                        ch[nvalid] = (hdmin[y][jpy], hdmax[y][jpy], row[y][jpy], tsc_v[yo], yo);
                        nvalid += 1;
                    }
                }
                let (hlo, rv) = (hdmin[v][jp], row[v][jp]);
                for d in hlo..=hdmax[v][jp] {
                    let cell = rv + (d - hlo) as usize;
                    let mut a = alpha[cell];
                    let ds = d - sd;
                    for &(lo, hi, ry, tsc, yo) in &ch[..nvalid] {
                        if ds >= lo && ds <= hi {
                            comb!(cell, a, alpha[ry + (ds - lo) as usize] + tsc, yo);
                        }
                    }
                    let x = if t == st::IL {
                        res(j as i64 - d as i64 + 1)
                    } else {
                        res(j as i64)
                    };
                    a += esc_v[x];
                    alpha[cell] = if a > IMPOSSIBLE { a } else { IMPOSSIBLE };
                }
            }
        } else if t != st::B {
            // the children come after v in the matrix
            let (av, ach) = alpha.split_at_mut(mx.vstart[v + 1]);
            let off = mx.vstart[v + 1];
            for yo in 0..cn {
                let y = c0 + yo;
                let tsc = tsc_v[yo];
                let jn = jmin[v].max(jmin[y] + sdr);
                let jx = jmax[v].min(jmax[y] + sdr);
                if jn > jx {
                    continue;
                }
                let mut jpy = (jn - jmin[y] - sdr) as usize;
                for jpv in (jn - jmin[v]) as usize..=(jx - jmin[v]) as usize {
                    let dn = hdmin[v][jpv].max(hdmin[y][jpy] + sd);
                    let dx = hdmax[v][jpv].min(hdmax[y][jpy] + sd);
                    if dn <= dx {
                        let dpn = (dn - hdmin[v][jpv]) as usize;
                        let dpx = (dx - hdmin[v][jpv]) as usize;
                        let dpy = (dn - hdmin[y][jpy] - sd) as usize;
                        let (rv, ry) = (row[v][jpv] + dpn, row[y][jpy] - off + dpy);
                        let dst = &mut av[rv..=rv + (dpx - dpn)];
                        let src = &ach[ry..ry + dst.len()];
                        for (k, (a, &x)) in dst.iter_mut().zip(src).enumerate() {
                            let mut b = *a;
                            comb!(rv + k, b, x + tsc, yo);
                            *a = b;
                        }
                    }
                    jpy += 1;
                }
            }
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                let n = hdmax[v][jp] - hdmin[v][jp];
                let r = row[v][jp];
                match t {
                    st::ML => {
                        let mut i = j as i64 - hdmin[v][jp] as i64 + 1;
                        for dp in 0..=n.max(-1) {
                            alpha[r + dp as usize] += esc_v[res(i)];
                            i -= 1;
                        }
                    }
                    st::MR => {
                        let x = esc_v[res(j as i64)];
                        for dp in 0..=n.max(-1) {
                            alpha[r + dp as usize] += x;
                        }
                    }
                    st::MP => {
                        let xj = res(j as i64);
                        let mut i = j as i64 - hdmin[v][jp] as i64 + 1;
                        for dp in 0..=n.max(-1) {
                            alpha[r + dp as usize] += esc_v[res(i) * KP + xj];
                            i -= 1;
                        }
                    }
                    _ => {}
                }
                for dp in 0..=n.max(-1) {
                    let a = &mut alpha[r + dp as usize];
                    if !(*a > IMPOSSIBLE) {
                        *a = IMPOSSIBLE;
                    }
                }
            }
        } else {
            let y = c0;
            let z = cn;
            // where v's cells start in `ksh`, less where they start in the matrix
            let (ks, vs) = if SH { (kstart[v], vstart[v]) } else { (0, 0) };
            let jn = jmin[v].max(jmin[z]);
            let jx = jmax[v].min(jmax[z]);
            for j in jn..=jx {
                let jpv = (j - jmin[v]) as usize;
                let jpy = j - jmin[y];
                let jpz = (j - jmin[z]) as usize;
                let kn = (j - jmax[y]).max(hdmin[z][jpz]).max(0);
                let kx = jpy.min(hdmax[z][jpz]);
                for d in hdmin[v][jpv]..=hdmax[v][jpv] {
                    let dpv = (d - hdmin[v][jpv]) as usize;
                    let cell = at(v, jpv, dpv);
                    let mut a = alpha[cell];
                    // k <= d - hdmin[y][..] fails for every k > d
                    for k in kn..=kx.min(d) {
                        let jyk = (jpy - k) as usize;
                        if k >= d - hdmax[y][jyk] && k <= d - hdmin[y][jyk] {
                            let kpz = (k - hdmin[z][jpz]) as usize;
                            let dpy = (d - hdmin[y][jyk]) as usize;
                            let sc = alpha[at(y, jyk, dpy - k as usize)] + alpha[at(z, jpz, kpz)];
                            if INS {
                                a = logsum2_t(lt, a, sc);
                            } else if SH {
                                if sc > a {
                                    a = sc;
                                    ksh[ks + cell - vs] = k;
                                }
                            } else if !(a > sc) {
                                a = sc;
                            }
                        }
                    }
                    alpha[cell] = a;
                }
            }
        }
    }
}

/// `FastCYKScanHB()` of residues `i0..=j0` (1-based; residue p is `dsq[p-1]`) with bands `b`
/// computed for that envelope.
pub fn cyk_scan_hb(
    c: &Configured,
    b: &Bands,
    mx: &mut HbMx,
    dsq: &[u8],
    i0: i64,
    j0: i64,
    cutoff: f32,
    null3: bool,
    env_cutoff: f32,
) -> HbScan {
    scan_hb::<false>(c, b, mx, dsq, i0, j0, cutoff, null3, env_cutoff)
}

/// `FastFInsideScanHB()`, as [`cyk_scan_hb`].
pub fn inside_scan_hb(
    c: &Configured,
    b: &Bands,
    mx: &mut HbMx,
    dsq: &[u8],
    i0: i64,
    j0: i64,
    cutoff: f32,
    null3: bool,
    env_cutoff: f32,
) -> HbScan {
    scan_hb::<true>(c, b, mx, dsq, i0, j0, cutoff, null3, env_cutoff)
}

fn scan_hb<const INS: bool>(
    c: &Configured,
    b: &Bands,
    mx: &mut HbMx,
    dsq: &[u8],
    i0: i64,
    j0: i64,
    cutoff: f32,
    null3: bool,
    env_cutoff: f32,
) -> HbScan {
    let m = c.cm.m;
    let w = (j0 - i0 + 1) as usize;
    mx.grow(b, w, c.local());
    let (jmin, jmax, hdmin, hdmax) = (&b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    for j in jmin[0]..=jmax[0] {
        let jp = (j - jmin[0]) as usize;
        assert!(
            hdmax[0][jp] <= w as i32,
            "FastCYKScanHB(): band allows a hit longer than the envelope"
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
    fill::<INS, false>(c, b, mx, dsq, &el_sc, &mut [], &mut [], &[]);

    // the root's local begins, then hits for each j
    let mut envi = j0 + 1;
    let mut envj = i0 - 1;
    let alpha = &mut mx.dp;
    let row = &mx.row;
    let at = |v: usize, jp: usize, dp: usize| row[v][jp] + dp;
    let mut bestsc = vec![IMPOSSIBLE; w + 1];
    let mut bestr = vec![0i32; w + 1];
    let mut vsc_root = IMPOSSIBLE;
    let o = ScanOpts {
        bands: QdbBands::None,
        cutoff,
        null3,
    };
    let mut tmp: Vec<ScanHit> = Vec::new();
    for j in jmin[0]..=jmax[0] {
        let jpv = (j - jmin[0]) as usize;
        bestr.fill(0);
        bestsc.fill(IMPOSSIBLE);
        if c.local() {
            for y in 1..m {
                if not_impossible(c.beginsc[y]) && j >= jmin[y] && j <= jmax[y] {
                    let jpy = (j - jmin[y]) as usize;
                    let dn = hdmin[0][jpv].max(hdmin[y][jpy]);
                    let dx = hdmax[0][jpv].min(hdmax[y][jpy]);
                    let mut d = dn;
                    while d <= dx {
                        let dpv = (d - hdmin[0][jpv]) as usize;
                        let dpy = (d - hdmin[y][jpy]) as usize;
                        let sc = alpha[at(y, jpy, dpy)] + c.beginsc[y];
                        let cell = at(0, jpv, dpv);
                        if sc > alpha[cell] {
                            alpha[cell] = sc;
                            if !INS {
                                bestsc[d as usize] = sc;
                            }
                            bestr[d as usize] = y as i32;
                        }
                        d += 1;
                    }
                }
            }
        }
        let n = hdmax[0][jpv] - hdmin[0][jpv];
        for dp in 0..=n.max(-1) {
            let d = (dp + hdmin[0][jpv]) as usize;
            let a = alpha[at(0, jpv, dp as usize)];
            bestsc[d] = a;
            vsc_root = if vsc_root > a { vsc_root } else { a };
        }
        for dp in 0..=n.max(-1) {
            if alpha[at(0, jpv, dp as usize)] >= env_cutoff {
                let d = (dp + hdmin[0][jpv]) as i64;
                let i = j as i64 - d + 1;
                envi = envi.min(i);
                envj = envj.max(j as i64);
            }
        }
        report_greedily(
            c,
            j as i64,
            hdmin[0][jpv],
            hdmax[0][jpv],
            &bestsc,
            &bestr,
            w,
            &act,
            i0,
            &o,
            &mut tmp,
        );
    }
    let env = if envi == j0 + 1 {
        None
    } else {
        Some((envi, envj))
    };
    HbScan {
        scan: Scan {
            hits: remove_overlaps(tmp),
            best: vsc_root,
        },
        env,
    }
}
