//! HMM banded alignment of a hit, as cmsearch's `pli_align_hit()` does it with its default
//! options (`CM_ALIGN_HBANDED | CM_ALIGN_POST | CM_ALIGN_OPTACC`, standard pass): the
//! envelope's HMM bands shifted to the hit (`cp9_ShiftCMBands()`), then `cm_AlignHB()` with
//! optimal accuracy and posteriors: banded Inside (`cm_InsideAlignHB()`), Outside
//! (`cm_OutsideAlignHB()`), posteriors (`cm_PosteriorHB()`, `cm_EmitterPosteriorHB()`), the
//! optimally accurate parse (`cm_OptAccAlignHB()`, `cm_alignT_hb()`) and its posterior
//! annotation (`cm_PostCodeHB()`); or, if those matrices would exceed the size limit, banded
//! CYK (`cm_CYKInsideAlignHB()`) at twice the limit. All from Infernal 1.1.5's
//! `cm_dpalign.c`; the matrix sizes from `cm_mx.c`.
//!
//! The HMM banded path of cmsearch's pipeline, for one envelope `i0..=j0` of a strand `dsq`
//! (residue p is `dsq[p-1]`), `cm` the model as read and `c` its configured form:
//!
//! ```ignore
//! let h = Cp9::for_model(&cm, &c);                       // once per model
//! let mut b = Bands::new(h.m, c.cm.m);
//! let mut bw = BandWork::default();
//! let limit = mxsize_limit_from_w(c.w);
//! // pli_dispatch_cm_search(): tau 1e-4 for the CYK filter, 5e-6 for the final Inside stage;
//! // Err means the matrix is too big even at maxtau and the envelope is skipped
//! if iterate_seq2bands(&c, &h, dsq, i0, j0, tau, 0.05, limit, true, &mut b, &mut bw).is_ok() {
//!     let mut mx = HbMx::default();
//!     let s = inside_scan_hb(&c, &b, &mut mx, dsq, i0, j0, cutoff, null3, env_cutoff);
//!     let mut aw = AlignWork::default();
//!     for hit in &s.scan.hits {
//!         // a.tr (parse tree), a.sc (minus null3 over the hit, if on), a.ppstr, a.avgpp
//!         let a = align_hit(&c, &b, dsq, hit.start, hit.stop, limit, &mut aw);
//!     }
//! }
//! ```

#![allow(
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::explicit_counter_loop,
    clippy::neg_cmp_op_on_partial_ord
)]

use super::config::{Configured, KP, sre_exp2};
use super::hmmband::Bands;
use super::scan::logsum2;
use super::scan_hb::{HbMx, fill};
use super::{IMPOSSIBLE, not_impossible, sid, st, state_delta, state_right_delta};

/// `sizeof(CM_HB_SHADOW_MX)` on x86_64 Linux, for the matrix size estimate.
pub const SIZEOF_CM_HB_SHADOW_MX: usize = 104;
/// `sizeof(CM_HB_EMIT_MX)` on x86_64 Linux.
pub const SIZEOF_CM_HB_EMIT_MX: usize = 96;

/// Shadow value: the parse uses a local end here (`USED_EL`).
pub const USED_EL: u8 = 102;
/// Shadow value: the root jumps to the local begin state (`USED_LOCAL_BEGIN`).
pub const USED_LOCAL_BEGIN: u8 = 101;
/// `TRMODE_J`, the only mode of a non-truncated parse.
pub const TRMODE_J: u8 = 3;

/// A parse tree (`Parsetree_t`), nodes in preorder: node x is state `state[x]` aligned to
/// residues `emitl[x]..=emitr[x]` (1-based, of the aligned subsequence), with left and right
/// children `nxtl`/`nxtr` and parent `prv` (-1 for none); state M is the local end EL.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Parsetree {
    pub emitl: Vec<i32>,
    pub emitr: Vec<i32>,
    pub state: Vec<i32>,
    pub nxtl: Vec<i32>,
    pub nxtr: Vec<i32>,
    pub prv: Vec<i32>,
    pub mode: Vec<u8>,
}

impl Parsetree {
    /// Number of nodes.
    pub fn len(&self) -> usize {
        self.state.len()
    }

    pub fn is_empty(&self) -> bool {
        self.state.is_empty()
    }

    /// `InsertTraceNode()`: a new node as the left (or right) child of node `y` (-1 for the
    /// root).
    fn insert(&mut self, y: i32, right: bool, emitl: i32, emitr: i32, state: i32) {
        let n = self.state.len() as i32;
        let a = if y >= 0 {
            if right {
                self.nxtr[y as usize]
            } else {
                self.nxtl[y as usize]
            }
        } else {
            -1
        };
        self.emitl.push(emitl);
        self.emitr.push(emitr);
        self.state.push(state);
        self.mode.push(TRMODE_J);
        self.nxtl.push(a);
        self.nxtr.push(-1);
        self.prv.push(y);
        if y >= 0 {
            if right {
                self.nxtr[y as usize] = n;
            } else {
                self.nxtl[y as usize] = n;
            }
        }
    }
}

/// Posterior probabilities of each residue being emitted by each state (`CM_HB_EMIT_MX`):
/// `l_pp[v][i-imin[v]]` for left emitters, `r_pp[v][j-jmin[v]]` for right emitters, and
/// `l_pp[M][i]` (0..=L) for the local end EL.
#[derive(Clone, Debug, Default)]
pub struct EmitMx {
    pub l_pp: Vec<Vec<f32>>,
    pub r_pp: Vec<Vec<f32>>,
    pub sum: Vec<f32>,
}

/// Reusable matrices for [`align_hit`].
#[derive(Clone, Debug, Default)]
pub struct AlignWork {
    /// Inside (`cm->hb_mx`), later the optimal accuracy matrix.
    pub mx: HbMx,
    /// Outside, then posteriors (`cm->hb_omx`).
    pub omx: HbMx,
    /// Shadow matrices, laid out as `mx`.
    pub ysh: Vec<u8>,
    pub ksh: Vec<i32>,
    pub emit: EmitMx,
}

/// An HMM banded alignment of a hit.
#[derive(Clone, Debug)]
pub struct HbAlignment {
    pub tr: Parsetree,
    /// The Inside score of the hit (optimal accuracy), or the CYK score of the parse, in bits,
    /// before the null3 correction `pli_align_hit()` subtracts.
    pub sc: f32,
    /// Average posterior probability of the aligned residues (0 for CYK).
    pub avgpp: f32,
    /// Posterior probability codes ('0'-'9', '*'), one per residue (None for CYK).
    pub ppstr: Option<Vec<u8>>,
    /// Optimal accuracy (true) or CYK at twice the size limit (false).
    pub optacc: bool,
    /// The megabytes `cm_AlignSizeNeededHB()` estimated for the CM matrices.
    pub mb: f32,
}

/// The hit's matrices exceed twice the size limit even for CYK (Infernal stops there).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AlignTooBig {
    pub mb: f32,
}

#[inline(always)]
fn emitmode(t: u8) -> u8 {
    // 0 none, 1 left, 2 right, 3 pair
    match t {
        st::MP => 3,
        st::ML | st::IL => 1,
        st::MR | st::IR => 2,
        _ => 0,
    }
}

/// `cm_hb_shadow_mx_SizeNeeded()`, in megabytes.
pub fn shadow_mx_mb(c: &Configured, b: &Bands) -> f32 {
    let cm = &c.cm;
    let mut mb = (SIZEOF_CM_HB_SHADOW_MX + b.cm_m * 8 + b.cm_m * 8 + b.cm_m * 4) as f32;
    let (mut ny, mut nk) = (0i64, 0i64);
    for v in 0..b.cm_m {
        let jbw = b.jmax[v] - b.jmin[v];
        mb += (8i64.wrapping_mul(jbw as i64 + 1)) as u64 as f32;
        let mut n = 0i64;
        for jp in 0..=jbw.max(-1) {
            n += (b.hdmax[v][jp as usize] - b.hdmin[v][jp as usize] + 1) as i64;
        }
        if cm.sttype[v] == st::B {
            nk += n;
        } else {
            ny += n;
        }
    }
    mb += ny as u64 as f32;
    mb += (4i64.wrapping_mul(nk)) as u64 as f32;
    (mb as f64 * 0.000001) as f32
}

/// `cm_hb_emit_mx_SizeNeeded()`, in megabytes.
pub fn emit_mx_mb(c: &Configured, b: &Bands, l: usize) -> f32 {
    let cm = &c.cm;
    let mut mb = (SIZEOF_CM_HB_EMIT_MX + (cm.m + 1) * 8 + (cm.m + 1) * 8) as f32;
    let (mut nl, mut nr) = (0i64, 0i64);
    for v in 0..cm.m {
        let t = cm.sttype[v];
        if matches!(t, st::MP | st::ML | st::IL) {
            nl += (b.imax[v] - b.imin[v] + 1) as i64;
        }
        if matches!(t, st::MP | st::MR | st::IR) {
            nr += (b.jmax[v] - b.jmin[v] + 1) as i64;
        }
    }
    if c.local() {
        nl += l as i64 + 1;
    }
    mb += (4i64.wrapping_mul(nl + nr + l as i64 + 1)) as u64 as f32;
    (mb as f64 * 0.000001) as f32
}

/// `cm_AlignSizeNeededHB(do_sample = FALSE)`: megabytes of the CM matrices for an alignment
/// of `l` residues with bands `b` (`cmtotmb`), with posteriors or not.
pub fn align_size_needed(c: &Configured, b: &Bands, l: usize, do_post: bool) -> f32 {
    let mxmb = b.hb_mx_size(l, c.local()).1;
    let mut tot = mxmb;
    if do_post {
        tot += mxmb;
        tot += emit_mx_mb(c, b, l);
    }
    tot += shadow_mx_mb(c, b);
    tot
}

/// `pli_align_hit()` for a hit `start..=stop` of `dsq` (residue p is `dsq[p-1]`) found with
/// bands `scan_bands` (those of the envelope the hit came from, which this does not change):
/// the optimally accurate alignment with posteriors, or CYK if that is too big for `mxsize`
/// megabytes. The score is before null3.
pub fn align_hit(
    c: &Configured,
    scan_bands: &Bands,
    dsq: &[u8],
    start: i64,
    stop: i64,
    mxsize: f32,
    work: &mut AlignWork,
) -> Result<HbAlignment, AlignTooBig> {
    let mut b = scan_bands.clone();
    b.shift(&c.cm.sttype, start, stop);
    let sub = &dsq[(start - 1) as usize..stop as usize];
    let l = sub.len();
    let mb = align_size_needed(c, &b, l, true);
    if mb <= mxsize {
        return Ok(align_hb(c, &b, sub, true, mb, work));
    }
    let mx2 = 2.0 * mxsize;
    let mb = align_size_needed(c, &b, l, false);
    if mb <= mx2 {
        return Ok(align_hb(c, &b, sub, false, mb, work));
    }
    Err(AlignTooBig { mb })
}

/// `cm_AlignHB()` of `dsq` (all of it: residue p is `dsq[p-1]`) with bands `b` in its
/// coordinates: optimal accuracy with posteriors (`optacc`) or CYK. `mb` is reported back.
pub fn align_hb(
    c: &Configured,
    b: &Bands,
    dsq: &[u8],
    optacc: bool,
    mb: f32,
    work: &mut AlignWork,
) -> HbAlignment {
    let l = dsq.len();
    if optacc {
        let sc = inside_align(c, b, dsq, &mut work.mx);
        outside_align(c, b, dsq, &mut work.omx, &work.mx);
        posterior(c, b, l, &work.mx, &mut work.omx);
        emitter_posterior(c, b, l, &work.omx, &mut work.emit);
        let bb = optacc_align(c, b, l, work);
        let tr = trace(c, b, l, true, bb, &work.ysh, &work.ksh, &work.mx);
        let (ppstr, avgpp) = postcode(c, b, l, &work.emit, &tr);
        HbAlignment {
            tr,
            sc,
            avgpp,
            ppstr: Some(ppstr),
            optacc: true,
            mb,
        }
    } else {
        let (bb, sc) = cyk_align(c, b, dsq, work);
        let tr = trace(c, b, l, false, bb, &work.ysh, &work.ksh, &work.mx);
        HbAlignment {
            tr,
            sc,
            avgpp: 0.0,
            ppstr: None,
            optacc: false,
            mb,
        }
    }
}

/// L's offsets in the root's bands.
fn root_cell(b: &Bands, l: usize) -> (usize, usize) {
    let li = l as i32;
    assert!(
        b.jmin[0] <= li && b.jmax[0] >= li,
        "HB alignment: L ({li}) is outside ROOT_S's j band"
    );
    let jp0 = (li - b.jmin[0]) as usize;
    assert!(
        b.hdmin[0][jp0] <= li && b.hdmax[0][jp0] >= li,
        "HB alignment: L ({li}) is outside ROOT_S's d band"
    );
    (jp0, (li - b.hdmin[0][jp0]) as usize)
}

/// The cell of state v for the whole subsequence (j = d = L), if it is in v's bands.
fn full_cell(b: &Bands, v: usize, l: usize) -> Option<(usize, usize)> {
    let li = l as i32;
    if li >= b.jmin[v] && li <= b.jmax[v] {
        let jp = (li - b.jmin[v]) as usize;
        if li >= b.hdmin[v][jp] && li <= b.hdmax[v][jp] {
            return Some((jp, (li - b.hdmin[v][jp]) as usize));
        }
    }
    None
}

/// `cm_InsideAlignHB()`: the Inside matrix in `mx`; returns the score.
fn inside_align(c: &Configured, b: &Bands, dsq: &[u8], mx: &mut HbMx) -> f32 {
    let cm = &c.cm;
    let l = dsq.len();
    let (jp0, lp0) = root_cell(b, l);
    mx.grow(b, l, c.local());
    let el_sc: Vec<f32> = (0..=l).map(|d| c.el_selfsc * d as f32).collect();
    if c.local() {
        for j in 0..=l {
            for d in 0..=j {
                let x = mx.el(j, d);
                mx.dp[x] = el_sc[d];
            }
        }
    }
    fill::<true, false>(c, b, mx, dsq, &el_sc, &mut [], &mut []);
    let mut bsc = IMPOSSIBLE;
    if c.local() {
        for v in (0..cm.m).rev() {
            if not_impossible(c.beginsc[v])
                && let Some((jp, lp)) = full_cell(b, v, l)
            {
                bsc = logsum2(bsc, mx.dp[mx.at(v, jp, lp)] + c.beginsc[v]);
            }
        }
    }
    let r = mx.at(0, jp0, lp0);
    if not_impossible(bsc) {
        mx.dp[r] = logsum2(mx.dp[r], bsc);
    }
    mx.dp[r]
}

/// `cm_CYKInsideAlignHB()`: the CYK matrix in `work.mx` and its shadows; returns the local
/// begin state (-1 if none) and the score.
fn cyk_align(c: &Configured, b: &Bands, dsq: &[u8], work: &mut AlignWork) -> (i32, f32) {
    let cm = &c.cm;
    let l = dsq.len();
    let (jp0, lp0) = root_cell(b, l);
    let mx = &mut work.mx;
    mx.grow(b, l, c.local());
    work.ysh.clear();
    work.ysh.resize(mx.ncells, USED_EL);
    work.ksh.clear();
    work.ksh.resize(mx.ncells, 0);
    let el_sc: Vec<f32> = (0..=l).map(|d| c.el_selfsc * d as f32).collect();
    if c.local() {
        for j in 0..=l {
            for d in 0..=j {
                let x = mx.el(j, d);
                mx.dp[x] = el_sc[d];
            }
        }
    }
    fill::<false, true>(c, b, mx, dsq, &el_sc, &mut work.ysh, &mut work.ksh);
    let mut bb = -1i32;
    let mut bsc = IMPOSSIBLE;
    if c.local() {
        for v in (0..cm.m).rev() {
            if let Some((jp, lp)) = full_cell(b, v, l) {
                let a = mx.dp[mx.at(v, jp, lp)];
                if not_impossible(c.beginsc[v]) && a + c.beginsc[v] > bsc {
                    bb = v as i32;
                    bsc = a + c.beginsc[v];
                }
            }
        }
    }
    let r = mx.at(0, jp0, lp0);
    if not_impossible(bsc) && bsc > mx.dp[r] {
        mx.dp[r] = bsc;
        work.ysh[r] = USED_LOCAL_BEGIN;
    }
    (bb, mx.dp[r])
}

/// `cm_OutsideAlignHB()` (no consistency check): the Outside matrix in `omx`, from the
/// Inside matrix `ins`.
fn outside_align(c: &Configured, b: &Bands, dsq: &[u8], omx: &mut HbMx, ins: &HbMx) {
    let cm = &c.cm;
    let m = cm.m;
    let l = dsq.len();
    let li = l as i32;
    let local = c.local();
    omx.grow(b, l, local);
    let (jmin, jmax, hdmin, hdmax) = (&b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    let (jp0, lp0) = root_cell(b, l);
    let res = |p: i32| dsq[(p - 1) as usize] as usize;
    let alpha = &ins.dp;
    let arow = &ins.row;
    let beta = &mut omx.dp;
    let row = &omx.row;
    let el_row = &omx.el_row;
    let at = |v: usize, jp: i32, dp: i32| row[v][jp as usize] + dp as usize;
    let aat = |v: usize, jp: i32, dp: i32| arow[v][jp as usize] + dp as usize;
    let el = |j: i32, d: i32| el_row[j as usize] + d as usize;

    beta[at(0, jp0 as i32, lp0 as i32)] = 0.0;
    if local {
        for v in 1..m {
            if not_impossible(c.beginsc[v])
                && let Some((jp, lp)) = full_cell(b, v, l)
            {
                beta[row[v][jp] + lp] = c.beginsc[v];
            }
        }
    }
    for v in 1..m {
        let stid = cm.stid[v];
        let t = cm.sttype[v];
        if stid == sid::BEGL_S {
            let y = cm.plast[v] as usize;
            let z = cm.cnum[y] as usize;
            for j in (jmin[v]..=jmax[v]).rev() {
                let jpv = j - jmin[v];
                let jpy = j - jmin[y];
                let jpz = j - jmin[z];
                for d in (hdmin[v][jpv as usize]..=hdmax[v][jpv as usize]).rev() {
                    let dpv = d - hdmin[v][jpv as usize];
                    let kmin = jmin[y].max(jmin[z]) - j;
                    let kmax = jmax[y].min(jmax[z]) - j;
                    let cell = at(v, jpv, dpv);
                    let mut s = beta[cell];
                    for k in kmin..=kmax {
                        let yk = (jpy + k) as usize;
                        let zk = (jpz + k) as usize;
                        if k < hdmin[y][yk] - d || k > hdmax[y][yk] - d {
                            continue;
                        }
                        if k < hdmin[z][zk] || k > hdmax[z][zk] {
                            continue;
                        }
                        let kpz = k - hdmin[z][zk];
                        let dpy = d - hdmin[y][yk];
                        s = logsum2(
                            s,
                            beta[at(y, jpy + k, dpy + k)] + alpha[aat(z, jpz + k, kpz)],
                        );
                    }
                    beta[cell] = s;
                }
            }
        } else if stid == sid::BEGR_S {
            let y = cm.plast[v] as usize;
            let z = cm.cfirst[y] as usize;
            let jn = jmin[v].max(jmin[y]);
            let jx = jmax[v].min(jmax[y]);
            for j in (jn..=jx).rev() {
                let jpv = j - jmin[v];
                let jpy = j - jmin[y];
                let jpz = j - jmin[z];
                let dn = hdmin[v][jpv as usize].max(j - jmax[z]);
                let dx = hdmax[v][jpv as usize].min(jpz);
                for d in (dn..=dx).rev() {
                    let dpv = d - hdmin[v][jpv as usize];
                    let zd = (jpz - d) as usize;
                    let kmin = (hdmin[y][jpy as usize] - d).max(hdmin[z][zd]);
                    let kmax = (hdmax[y][jpy as usize] - d).min(hdmax[z][zd]);
                    let cell = at(v, jpv, dpv);
                    let mut s = beta[cell];
                    for k in kmin..=kmax {
                        let kpz = k - hdmin[z][zd];
                        let dpy = d - hdmin[y][jpy as usize];
                        s = logsum2(s, beta[at(y, jpy, dpy + k)] + alpha[aat(z, jpz - d, kpz)]);
                    }
                    beta[cell] = s;
                }
            }
        } else if t == st::IL || t == st::IR {
            let plast = cm.plast[v];
            let pnum = cm.pnum[v];
            for j in (jmin[v]..=jmax[v]).rev() {
                let jpv = j - jmin[v];
                for d in (hdmin[v][jpv as usize]..=hdmax[v][jpv as usize]).rev() {
                    let i = j - d + 1;
                    let dpv = d - hdmin[v][jpv as usize];
                    let cell = at(v, jpv, dpv);
                    let mut s = beta[cell];
                    let mut y = plast;
                    while y > plast - pnum {
                        let yu = y as usize;
                        y -= 1;
                        let voffset = v - cm.cfirst[yu] as usize;
                        let tsc = c.tsc[yu][voffset];
                        let esc = &c.oesc[yu];
                        match cm.sttype[yu] {
                            st::MP => {
                                if j == li || d == j {
                                    continue;
                                }
                                if j + 1 < jmin[yu] || j + 1 > jmax[yu] {
                                    continue;
                                }
                                let jpy = (j - jmin[yu]) as usize;
                                if d + 2 < hdmin[yu][jpy + 1] || d + 2 > hdmax[yu][jpy + 1] {
                                    continue;
                                }
                                let dpy = d - hdmin[yu][jpy + 1];
                                let e = esc[res(i - 1) * KP + res(j + 1)];
                                s = logsum2(s, beta[at(yu, jpy as i32 + 1, dpy + 2)] + tsc + e);
                            }
                            st::ML | st::IL => {
                                if d == j {
                                    continue;
                                }
                                if j < jmin[yu] || j > jmax[yu] {
                                    continue;
                                }
                                let jpy = (j - jmin[yu]) as usize;
                                if d + 1 < hdmin[yu][jpy] || d + 1 > hdmax[yu][jpy] {
                                    continue;
                                }
                                let dpy = d - hdmin[yu][jpy];
                                let e = esc[res(i - 1)];
                                s = logsum2(s, beta[at(yu, jpy as i32, dpy + 1)] + tsc + e);
                            }
                            st::MR | st::IR => {
                                if j == li {
                                    continue;
                                }
                                if j + 1 < jmin[yu] || j + 1 > jmax[yu] {
                                    continue;
                                }
                                let jpy = (j - jmin[yu]) as usize;
                                if d + 1 < hdmin[yu][jpy + 1] || d + 1 > hdmax[yu][jpy + 1] {
                                    continue;
                                }
                                let dpy = d - hdmin[yu][jpy + 1];
                                let e = esc[res(j + 1)];
                                s = logsum2(s, beta[at(yu, jpy as i32 + 1, dpy + 1)] + tsc + e);
                            }
                            st::S | st::E | st::D => {
                                if j < jmin[yu] || j > jmax[yu] {
                                    continue;
                                }
                                let jpy = (j - jmin[yu]) as usize;
                                if d < hdmin[yu][jpy] || d > hdmax[yu][jpy] {
                                    continue;
                                }
                                let dpy = d - hdmin[yu][jpy];
                                s = logsum2(s, beta[at(yu, jpy as i32, dpy)] + tsc);
                            }
                            _ => {}
                        }
                    }
                    beta[cell] = if s < IMPOSSIBLE { IMPOSSIBLE } else { s };
                }
            }
        } else {
            let plast = cm.plast[v];
            let pnum = cm.pnum[v];
            let mut yi = plast;
            while yi > plast - pnum {
                let y = yi as usize;
                yi -= 1;
                let voffset = v - cm.cfirst[y] as usize;
                let tsc = c.tsc[y][voffset];
                let esc = &c.oesc[y];
                let ty = cm.sttype[y];
                let sdr = state_right_delta(ty) as i32;
                let sd = state_delta(ty) as i32;
                let em = emitmode(ty);
                let jn = jmin[v].max(jmin[y] - sdr);
                let jx = jmax[v].min(jmax[y] - sdr);
                for j in (jn..=jx).rev() {
                    let jpv = j - jmin[v];
                    let jpy = j - jmin[y];
                    let ys = (jpy + sdr) as usize;
                    let dn = hdmin[v][jpv as usize].max(hdmin[y][ys] - sd);
                    let dx = hdmax[v][jpv as usize].min(hdmax[y][ys] - sd);
                    let mut dpv = dx - hdmin[v][jpv as usize];
                    let mut dpy = dx - hdmin[y][ys];
                    let mut i = j - dx + 1;
                    if em == 2 {
                        let e = esc[res(j + 1)];
                        for _ in (dn..=dx).rev() {
                            let cell = at(v, jpv, dpv);
                            beta[cell] =
                                logsum2(beta[cell], beta[at(y, jpy + sdr, dpy + sd)] + tsc + e);
                            dpv -= 1;
                            dpy -= 1;
                        }
                        continue;
                    }
                    for _ in (dn..=dx).rev() {
                        let cell = at(v, jpv, dpv);
                        let from = beta[at(y, jpy + sdr, dpy + sd)];
                        beta[cell] = match em {
                            3 => {
                                let e = esc[res(i - 1) * KP + res(j + 1)];
                                logsum2(beta[cell], from + tsc + e)
                            }
                            1 => {
                                let e = esc[res(i - 1)];
                                logsum2(beta[cell], from + tsc + e)
                            }
                            _ => logsum2(beta[cell], from + tsc),
                        };
                        dpv -= 1;
                        dpy -= 1;
                        i += 1;
                    }
                }
            }
        }
        if local && not_impossible(c.endsc[v]) {
            let sdr = state_right_delta(t) as i32;
            let sd = state_delta(t) as i32;
            let em = emitmode(t);
            let esc = &c.oesc[v];
            let endsc = c.endsc[v];
            for j in (jmin[v] - sdr)..=(jmax[v] - sdr) {
                let jpv = j - jmin[v];
                let vs = (jpv + sdr) as usize;
                let dn = hdmin[v][vs] - sd;
                let dx = hdmax[v][vs] - sd;
                let mut i = j - dn + 1;
                let mut dpv = dn - hdmin[v][vs];
                let er = if em == 2 { esc[res(j + 1)] } else { 0.0 };
                for d in dn..=dx {
                    let from = beta[at(v, jpv + sdr, dpv + sd)];
                    let x = el(j, d);
                    beta[x] = match em {
                        3 => {
                            let e = esc[res(i - 1) * KP + res(j + 1)];
                            logsum2(beta[x], from + endsc + e)
                        }
                        1 => {
                            let e = esc[res(i - 1)];
                            logsum2(beta[x], from + endsc + e)
                        }
                        2 => logsum2(beta[x], from + endsc + er),
                        _ => logsum2(beta[x], from + endsc),
                    };
                    dpv += 1;
                    i -= 1;
                }
            }
        }
    }
    if local {
        for j in (1..=li).rev() {
            for d in (0..j).rev() {
                let x = el(j, d);
                beta[x] = logsum2(beta[x], beta[el(j, d + 1)] + c.el_selfsc);
            }
        }
    }
}

/// `cm_PosteriorHB()` in place: `post` holds Outside and becomes Inside + Outside - score.
fn posterior(c: &Configured, b: &Bands, l: usize, ins: &HbMx, post: &mut HbMx) {
    let (jp0, lp0) = root_cell(b, l);
    let sc = ins.dp[ins.at(0, jp0, lp0)];
    if c.local() {
        for j in 0..=l {
            for d in 0..=j {
                let x = post.el(j, d);
                post.dp[x] = ins.dp[x] + post.dp[x] - sc;
            }
        }
    }
    for v in (0..c.cm.m).rev() {
        for j in b.jmin[v]..=b.jmax[v] {
            let jp = (j - b.jmin[v]) as usize;
            for d in b.hdmin[v][jp]..=b.hdmax[v][jp] {
                let x = post.at(v, jp, (d - b.hdmin[v][jp]) as usize);
                post.dp[x] = ins.dp[x] + post.dp[x] - sc;
            }
        }
    }
}

/// `cm_EmitterPosteriorHB()` (no check): per state and residue, the posterior probability
/// that the state emits the residue, normalised over states; MP's left and right values are
/// shared with its ML and MR.
fn emitter_posterior(c: &Configured, b: &Bands, l: usize, post: &HbMx, e: &mut EmitMx) {
    let cm = &c.cm;
    let m = cm.m;
    let (imin, imax, jmin, jmax, hdmin, hdmax) =
        (&b.imin, &b.imax, &b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    let is_left = |t: u8| matches!(t, st::MP | st::ML | st::IL);
    let is_right = |t: u8| matches!(t, st::MP | st::MR | st::IR);
    e.l_pp.resize(m + 1, Vec::new());
    e.r_pp.resize(m + 1, Vec::new());
    for v in 0..m {
        let t = cm.sttype[v];
        e.l_pp[v].clear();
        e.r_pp[v].clear();
        if is_left(t) && imax[v] >= imin[v] && imax[v] >= 1 {
            e.l_pp[v].resize((imax[v] - imin[v] + 1) as usize, IMPOSSIBLE);
        }
        if is_right(t) && jmax[v] >= jmin[v] && jmax[v] >= 1 {
            e.r_pp[v].resize((jmax[v] - jmin[v] + 1) as usize, IMPOSSIBLE);
        }
    }
    e.l_pp[m].clear();
    e.r_pp[m].clear();
    if c.local() {
        e.l_pp[m].resize(l + 1, IMPOSSIBLE);
    }
    for v in 0..m {
        let t = cm.sttype[v];
        if is_left(t) {
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                for d in hdmin[v][jp]..=hdmax[v][jp] {
                    let i = j - d + 1;
                    let ip = (i - imin[v]) as usize;
                    let x = post.dp[post.at(v, jp, (d - hdmin[v][jp]) as usize)];
                    e.l_pp[v][ip] = logsum2(e.l_pp[v][ip], x);
                }
            }
        }
        if is_right(t) {
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                for d in hdmin[v][jp]..=hdmax[v][jp] {
                    let x = post.dp[post.at(v, jp, (d - hdmin[v][jp]) as usize)];
                    e.r_pp[v][jp] = logsum2(e.r_pp[v][jp], x);
                }
            }
        }
    }
    if c.local() {
        for j in 1..=l {
            let mut i = j;
            for d in 1..=j {
                e.l_pp[m][i] = logsum2(e.l_pp[m][i], post.dp[post.el(j, d)]);
                i -= 1;
            }
        }
    }
    e.sum.clear();
    e.sum.resize(l + 1, IMPOSSIBLE);
    for v in 0..m {
        let t = cm.sttype[v];
        if is_left(t) {
            for i in imin[v]..=imax[v] {
                let ip = (i - imin[v]) as usize;
                e.sum[i as usize] = logsum2(e.sum[i as usize], e.l_pp[v][ip]);
            }
        }
        if is_right(t) {
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                e.sum[j as usize] = logsum2(e.sum[j as usize], e.r_pp[v][jp]);
            }
        }
    }
    if c.local() {
        for i in 1..=l {
            e.sum[i] = logsum2(e.sum[i], e.l_pp[m][i]);
        }
    }
    for v in 0..m {
        let t = cm.sttype[v];
        if is_left(t) {
            for i in imin[v]..=imax[v] {
                let ip = (i - imin[v]) as usize;
                e.l_pp[v][ip] -= e.sum[i as usize];
            }
        }
        if is_right(t) {
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                e.r_pp[v][jp] -= e.sum[j as usize];
            }
        }
    }
    if c.local() {
        for i in 1..=l {
            e.l_pp[m][i] -= e.sum[i];
        }
    }
    for v in 0..m {
        if cm.sttype[v] != st::MP {
            continue;
        }
        if imax[v] >= 1 && imax[v + 1] >= 1 {
            let inn = imin[v].max(imin[v + 1]);
            let ix = imax[v].min(imax[v + 1]);
            for i in inn..=ix {
                let ip = (i - imin[v]) as usize;
                let ip2 = (i - imin[v + 1]) as usize;
                let s = logsum2(e.l_pp[v][ip], e.l_pp[v + 1][ip2]);
                e.l_pp[v][ip] = s;
                e.l_pp[v + 1][ip2] = s;
            }
        }
        if jmax[v] >= 1 && jmax[v + 2] >= 1 {
            let jn = jmin[v].max(jmin[v + 2]);
            let jx = jmax[v].min(jmax[v + 2]);
            for j in jn..=jx {
                let jp = (j - jmin[v]) as usize;
                let jp2 = (j - jmin[v + 2]) as usize;
                let s = logsum2(e.r_pp[v][jp], e.r_pp[v + 2][jp2]);
                e.r_pp[v][jp] = s;
                e.r_pp[v + 2][jp2] = s;
            }
        }
    }
}

/// `cm_InitializeOptAccShadowDZeroHB()`: the shadow of each emitter's d = StateDelta cell
/// (its child has d = 0): the first non-emitting child, or a local end if that is likelier
/// than the cheapest path of deletes to an E.
fn optacc_shadow_dzero(c: &Configured, b: &Bands, mx: &HbMx, ysh: &mut [u8]) {
    let cm = &c.cm;
    let m = cm.m;
    let (jmin, jmax, hdmin, hdmax) = (&b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    let have_el = c.local();
    let mut esc = if have_el {
        vec![IMPOSSIBLE; m]
    } else {
        Vec::new()
    };
    let endsc = if have_el {
        let mut v = 0;
        while !not_impossible(c.endsc[v]) {
            v += 1;
        }
        c.endsc[v]
    } else {
        IMPOSSIBLE
    };
    for v in (0..m).rev() {
        let t = cm.sttype[v];
        let sd = state_delta(t) as i32;
        let sdr = state_right_delta(t) as i32;
        if t == st::E {
            if have_el {
                esc[v] = 0.0;
            }
        } else if t == st::B {
            if have_el {
                let y = cm.cfirst[v] as usize;
                let z = cm.cnum[v] as usize;
                esc[v] = esc[y] + esc[z];
            }
        } else {
            let mut y = cm.cfirst[v] as usize;
            while state_delta(cm.sttype[y]) != 0 {
                y += 1;
            }
            let mut yoffset = (y - cm.cfirst[v] as usize) as u8;
            if have_el {
                esc[v] = esc[y] + c.tsc[v][yoffset as usize];
                if endsc > esc[v] {
                    yoffset = USED_EL;
                }
            }
            for j in sd.max(jmin[v])..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                if hdmin[v][jp] <= hdmax[v][jp] && j - sdr >= jmin[y] && j - sdr <= jmax[y] {
                    let jpy = (j - sdr - jmin[y]) as usize;
                    if sd >= hdmin[v][jp]
                        && sd <= hdmax[v][jp]
                        && 0 >= hdmin[y][jpy]
                        && 0 <= hdmax[y][jpy]
                    {
                        ysh[mx.at(v, jp, (sd - hdmin[v][jp]) as usize)] = yoffset;
                    }
                }
            }
        }
    }
}

/// `cm_OptAccAlignHB()`: the optimal accuracy matrix (summed posteriors of the emitted
/// residues) in `work.mx` with its shadows; returns the local begin state (-1 if none).
fn optacc_align(c: &Configured, b: &Bands, l: usize, work: &mut AlignWork) -> i32 {
    let cm = &c.cm;
    let m = cm.m;
    let (imin, jmin, jmax, hdmin, hdmax) = (&b.imin, &b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    let (jp0, lp0) = root_cell(b, l);
    let mx = &mut work.mx;
    mx.grow(b, l, c.local());
    work.ysh.clear();
    work.ysh.resize(mx.ncells, USED_EL);
    work.ksh.clear();
    work.ksh.resize(mx.ncells, 0);
    optacc_shadow_dzero(c, b, mx, &mut work.ysh);
    let ysh = &mut work.ysh;
    let ksh = &mut work.ksh;
    let l_pp = &work.emit.l_pp;
    let r_pp = &work.emit.r_pp;
    let have_el = c.local();
    let alpha = &mut mx.dp;
    let row = &mx.row;
    let el_row = &mx.el_row;
    let at = |v: usize, jp: usize, dp: usize| row[v][jp] + dp;
    if have_el {
        for j in 0..=l {
            alpha[el_row[j]] = l_pp[m][0];
            let mut i = j;
            for d in 1..=j {
                alpha[el_row[j] + d] = logsum2(alpha[el_row[j] + d - 1], l_pp[m][i]);
                i -= 1;
            }
        }
    }
    let mut bb = -1i32;
    let mut bsc = IMPOSSIBLE;
    for v in (0..m).rev() {
        let t = cm.sttype[v];
        let sd = state_delta(t) as i32;
        let sdr = state_right_delta(t) as i32;
        let (c0, cn) = (cm.cfirst[v] as usize, cm.cnum[v] as usize);
        if have_el && not_impossible(c.endsc[v]) {
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                for d in hdmin[v][jp]..=hdmax[v][jp] {
                    let dp = (d - hdmin[v][jp]) as usize;
                    alpha[at(v, jp, dp)] = alpha[el_row[(j - sdr) as usize] + (d - sd) as usize];
                }
            }
        }
        if t == st::IL || t == st::IR {
            let mut yvalid = [0usize; super::MAXCONNECT];
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                let j_sdr = j - sdr;
                let mut nvalid = 0;
                for yo in 0..cn {
                    let y = c0 + yo;
                    if j_sdr >= jmin[y] && j_sdr <= jmax[y] {
                        yvalid[nvalid] = yo;
                        nvalid += 1;
                    }
                }
                let mut i = j - hdmin[v][jp] + 1;
                for d in hdmin[v][jp]..=hdmax[v][jp] {
                    let dp = (d - hdmin[v][jp]) as usize;
                    let cell = at(v, jp, dp);
                    let mut a = alpha[cell];
                    for &yo in &yvalid[..nvalid] {
                        let y = c0 + yo;
                        let jpy = (j - jmin[y] - sdr) as usize;
                        let ds = d - sd;
                        if ds >= hdmin[y][jpy] && ds <= hdmax[y][jpy] {
                            let sc = alpha[at(y, jpy, (ds - hdmin[y][jpy]) as usize)];
                            if sc > a {
                                a = sc;
                                ysh[cell] = yo as u8;
                            }
                        }
                    }
                    a = if t == st::IL {
                        logsum2(a, l_pp[v][(i - imin[v]) as usize])
                    } else {
                        logsum2(a, r_pp[v][jp])
                    };
                    if !(a > IMPOSSIBLE) {
                        a = IMPOSSIBLE;
                    }
                    if !have_el && ysh[cell] == USED_EL && d > sd {
                        a = IMPOSSIBLE;
                    }
                    alpha[cell] = a;
                    i -= 1;
                }
            }
        } else if t != st::B {
            for yo in 0..cn {
                let y = c0 + yo;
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
                        let mut dpy = (dn - hdmin[y][jpy] - sd) as usize;
                        let (rv, ry) = (row[v][jpv], row[y][jpy]);
                        for dpv in (dn - hdmin[v][jpv]) as usize..=(dx - hdmin[v][jpv]) as usize {
                            let sc = alpha[ry + dpy];
                            if sc > alpha[rv + dpv] {
                                alpha[rv + dpv] = sc;
                                ysh[rv + dpv] = yo as u8;
                            }
                            dpy += 1;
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
                    st::ML | st::MP => {
                        let i = j - hdmin[v][jp] + 1;
                        let mut ip = i - imin[v];
                        for dp in 0..=n.max(-1) {
                            let x = r + dp as usize;
                            let lp = l_pp[v][ip as usize];
                            alpha[x] = if t == st::ML {
                                logsum2(alpha[x], lp)
                            } else {
                                logsum2(alpha[x], logsum2(lp, r_pp[v][jp]))
                            };
                            ip -= 1;
                        }
                    }
                    st::MR => {
                        for dp in 0..=n.max(-1) {
                            let x = r + dp as usize;
                            alpha[x] = logsum2(alpha[x], r_pp[v][jp]);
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
            if !have_el && sd > 0 {
                for j in jmin[v]..=jmax[v] {
                    let jp = (j - jmin[v]) as usize;
                    let d0 = (sd + 1).max(hdmin[v][jp]);
                    let mut dp = (d0 - hdmin[v][jp]) as usize;
                    for _ in d0..=hdmax[v][jp] {
                        let x = at(v, jp, dp);
                        if ysh[x] == USED_EL {
                            alpha[x] = IMPOSSIBLE;
                        }
                        dp += 1;
                    }
                }
            }
        } else {
            let y = c0;
            let z = cn;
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
                    for k in kn..=kx {
                        let jyk = (jpy - k) as usize;
                        if k >= d - hdmax[y][jyk] && k <= d - hdmin[y][jyk] {
                            let kpz = (k - hdmin[z][jpz]) as usize;
                            let dpy = (d - hdmin[y][jyk]) as usize;
                            let ay = alpha[at(y, jyk, dpy - k as usize)];
                            let az = alpha[at(z, jpz, kpz)];
                            let sc = logsum2(ay, az);
                            if sc > alpha[cell]
                                && (d == k || not_impossible(ay))
                                && (k == 0 || not_impossible(az))
                            {
                                alpha[cell] = sc;
                                ksh[cell] = k;
                            }
                        }
                    }
                }
            }
        }
        if c.local()
            && not_impossible(c.beginsc[v])
            && let Some((jp, lp)) = full_cell(b, v, l)
        {
            let a = alpha[at(v, jp, lp)];
            if a > bsc {
                bb = v as i32;
                bsc = a;
            }
        }
    }
    if not_impossible(bsc) && c.local() {
        let r = at(0, jp0, lp0);
        alpha[r] = bsc;
        ysh[r] = USED_LOCAL_BEGIN;
    }
    bb
}

/// `cm_alignT_hb()`'s traceback of the shadow matrices into a parse tree.
fn trace(
    c: &Configured,
    b: &Bands,
    l: usize,
    optacc: bool,
    bb: i32,
    ysh: &[u8],
    ksh: &[i32],
    mx: &HbMx,
) -> Parsetree {
    let cm = &c.cm;
    let m = cm.m;
    let mut tr = Parsetree::default();
    tr.insert(-1, false, 1, l as i32, 0);
    let mut pda: Vec<i32> = Vec::new();
    let mut v = 0usize;
    let mut i = 1i32;
    let mut j = l as i32;
    let mut d = l as i32;
    let mut jp = 0usize;
    let mut dp = 0usize;
    let mut allow_s_local_end = false;
    loop {
        let is_el = v == m;
        let t = if is_el { st::EL } else { cm.sttype[v] };
        if optacc
            && d == 0
            && !is_el
            && (cm.stid[v] == sid::BEGL_S || cm.stid[v] == sid::BEGR_S)
            && (j < b.jmin[v]
                || j > b.jmax[v]
                || d < b.hdmin[v][(j - b.jmin[v]) as usize]
                || d > b.hdmax[v][(j - b.jmin[v]) as usize])
        {
            allow_s_local_end = true;
        } else if !is_el {
            assert!(
                j >= b.jmin[v] && j <= b.jmax[v],
                "traceback left v's j band"
            );
            jp = (j - b.jmin[v]) as usize;
            assert!(
                d >= b.hdmin[v][jp] && d <= b.hdmax[v][jp],
                "traceback left v's d band"
            );
            dp = (d - b.hdmin[v][jp]) as usize;
            allow_s_local_end = false;
        }
        if t == st::B {
            let k = ksh[mx.at(v, jp, dp)];
            pda.push(j);
            pda.push(k);
            pda.push(tr.len() as i32 - 1);
            j -= k;
            d -= k;
            i = j - d + 1;
            let y = cm.cfirst[v] as usize;
            tr.insert(tr.len() as i32 - 1, false, i, j, y as i32);
            v = y;
        } else if t == st::E || t == st::EL {
            let Some(bifparent) = pda.pop() else { break };
            d = pda.pop().unwrap();
            j = pda.pop().unwrap();
            let bv = tr.state[bifparent as usize] as usize;
            let y = cm.cnum[bv] as usize;
            i = j - d + 1;
            tr.insert(bifparent, true, i, j, y as i32);
            v = y;
        } else {
            let yoffset = if allow_s_local_end {
                USED_EL
            } else {
                ysh[mx.at(v, jp, dp)]
            };
            match t {
                st::MP => {
                    i += 1;
                    j -= 1;
                }
                st::ML | st::IL => i += 1,
                st::MR | st::IR => j -= 1,
                st::D | st::S => {}
                _ => panic!("bogus state type in HB traceback"),
            }
            d = j - i + 1;
            let parent = tr.len() as i32 - 1;
            if yoffset == USED_EL {
                tr.insert(parent, false, i, j, m as i32);
                v = m;
            } else if yoffset == USED_LOCAL_BEGIN {
                tr.insert(parent, false, i, j, bb);
                v = bb as usize;
            } else {
                let y = cm.cfirst[v] as usize + yoffset as usize;
                tr.insert(parent, false, i, j, y as i32);
                v = y;
            }
        }
    }
    tr
}

/// `Fscore2postcode()`.
fn postcode_char(sc: f32) -> u8 {
    let p: f32 = if !not_impossible(sc) {
        0.0
    } else {
        (1.0f64 * sre_exp2(sc as f64)) as f32
    };
    let q = p as f64 + 0.05;
    if q >= 1.0 {
        b'*'
    } else {
        ((q * 10.0) as i8 as u8).wrapping_add(b'0')
    }
}

/// `cm_PostCodeHB()`: the posterior code of each residue and their average probability.
fn postcode(c: &Configured, b: &Bands, l: usize, e: &EmitMx, tr: &Parsetree) -> (Vec<u8>, f32) {
    let cm = &c.cm;
    let m = cm.m;
    let mut pp = vec![0u8; l];
    let mut sum_logp = IMPOSSIBLE;
    for x in 0..tr.len() {
        let v = tr.state[x] as usize;
        let i = tr.emitl[x];
        let j = tr.emitr[x];
        if v == m {
            for r in i..=j {
                let s = e.l_pp[m][r as usize];
                pp[(r - 1) as usize] = postcode_char(s);
                sum_logp = logsum2(sum_logp, s);
            }
            continue;
        }
        let t = cm.sttype[v];
        if matches!(t, st::MP | st::ML | st::IL) {
            let s = e.l_pp[v][(i - b.imin[v]) as usize];
            pp[(i - 1) as usize] = postcode_char(s);
            sum_logp = logsum2(sum_logp, s);
        }
        if matches!(t, st::MP | st::MR | st::IR) {
            let s = e.r_pp[v][(j - b.jmin[v]) as usize];
            pp[(j - 1) as usize] = postcode_char(s);
            sum_logp = logsum2(sum_logp, s);
        }
    }
    let avgpp = (sre_exp2(sum_logp as f64) / (l as f32) as f64) as f32;
    (pp, avgpp)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn postcodes_round_as_infernal() {
        assert_eq!(postcode_char(IMPOSSIBLE), b'0');
        assert_eq!(postcode_char(0.0), b'*');
        // p = 0.5 -> (0.55 * 10) = 5
        assert_eq!(postcode_char(-1.0), b'5');
        // p just under 0.95 -> '9'; at 0.95 -> '*'
        assert_eq!(postcode_char((0.94f64).log2() as f32), b'9');
        assert_eq!(postcode_char((0.9501f64).log2() as f32), b'*');
    }

    #[test]
    fn insert_links_children_and_parents() {
        let mut tr = Parsetree::default();
        tr.insert(-1, false, 1, 10, 0);
        tr.insert(0, false, 1, 10, 1);
        tr.insert(1, false, 1, 5, 2);
        tr.insert(1, true, 6, 10, 3);
        assert_eq!(tr.nxtl, vec![1, 2, -1, -1]);
        assert_eq!(tr.nxtr, vec![-1, 3, -1, -1]);
        assert_eq!(tr.prv, vec![-1, 0, 1, 1]);
        assert!(tr.mode.iter().all(|&x| x == TRMODE_J));
    }
}
