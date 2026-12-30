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
//! ```text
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

// public for dev/cmdump_hb_fmt.rs (tests/cm_hb_ref.rs, examples/cmdump_hb.rs), not API
#![doc(hidden)]
#![allow(
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::explicit_counter_loop,
    clippy::neg_cmp_op_on_partial_ord
)]

use super::config::{Configured, KP, sre_exp2};
use super::hmmband::Bands;
use super::scan::{flogsum_table, logsum2_t};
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
use super::parsetree::{LEFT, RIGHT};
pub use super::parsetree::{Parsetree, TRMODE_J};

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
    /// Shadow matrices: `ysh` laid out as `mx`; `ksh` only for the B states' cells
    /// (`cm->kshadow`), state v's from `kstart[v]` (see `AlignWork::grow_shadows`).
    pub ysh: Vec<u8>,
    pub ksh: Vec<i32>,
    pub kstart: Vec<usize>,
    pub emit: EmitMx,
}

impl AlignWork {
    /// `cm_hb_shadow_mx_GrowTo()` for `mx` as grown: `ysh` a byte per cell (USED_EL), `ksh`
    /// an int per cell of the B states only (0), each B state's cells in the matrix's order,
    /// from `kstart[v]` (cell x of state v is `ksh[kstart[v] + x - mx.vstart[v]]`).
    fn grow_shadows(&mut self, c: &Configured) {
        let mx = &self.mx;
        self.ysh.clear();
        self.ysh.resize(mx.ncells, USED_EL);
        self.kstart.clear();
        let mut cur = 0usize;
        for v in 0..mx.vstart.len() - 1 {
            self.kstart.push(cur);
            if c.cm.sttype[v] == st::B {
                cur += mx.vstart[v + 1] - mx.vstart[v];
            }
        }
        self.ksh.clear();
        self.ksh.resize(cur, 0);
    }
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
        let tr = trace(c, b, l, true, bb, work);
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
        let tr = trace(c, b, l, false, bb, work);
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
    let lt = flogsum_table();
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
    fill::<true, false>(c, b, mx, dsq, &el_sc, &mut [], &mut [], &[]);
    let mut bsc = IMPOSSIBLE;
    if c.local() {
        for v in (0..cm.m).rev() {
            if not_impossible(c.beginsc[v])
                && let Some((jp, lp)) = full_cell(b, v, l)
            {
                bsc = logsum2_t(lt, bsc, mx.dp[mx.at(v, jp, lp)] + c.beginsc[v]);
            }
        }
    }
    let r = mx.at(0, jp0, lp0);
    if not_impossible(bsc) {
        mx.dp[r] = logsum2_t(lt, mx.dp[r], bsc);
    }
    mx.dp[r]
}

/// `cm_CYKInsideAlignHB()`: the CYK matrix in `work.mx` and its shadows; returns the local
/// begin state (-1 if none) and the score.
fn cyk_align(c: &Configured, b: &Bands, dsq: &[u8], work: &mut AlignWork) -> (i32, f32) {
    let cm = &c.cm;
    let l = dsq.len();
    let (jp0, lp0) = root_cell(b, l);
    work.mx.grow(b, l, c.local());
    work.grow_shadows(c);
    let mx = &mut work.mx;
    let el_sc: Vec<f32> = (0..=l).map(|d| c.el_selfsc * d as f32).collect();
    if c.local() {
        for j in 0..=l {
            for d in 0..=j {
                let x = mx.el(j, d);
                mx.dp[x] = el_sc[d];
            }
        }
    }
    fill::<false, true>(
        c,
        b,
        mx,
        dsq,
        &el_sc,
        &mut work.ysh,
        &mut work.ksh,
        &work.kstart,
    );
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
/// A parent of an insert state in [`outside_align`], at one j of the insert state.
#[derive(Clone, Copy)]
struct InsParent {
    /// 0 MP, 1 ML or IL, 2 MR or IR, 3 S, E or D.
    kind: u8,
    /// The parent's d is the insert state's d + `off`.
    off: i32,
    /// The parent's d band and row start at the j it reads.
    lo: i32,
    hi: i32,
    row: usize,
    tsc: f32,
    y: usize,
    /// MR and IR: the right residue's emission score.
    er: f32,
}

fn outside_align(c: &Configured, b: &Bands, dsq: &[u8], omx: &mut HbMx, ins: &HbMx) {
    let lt = flogsum_table();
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
    let mut ks: Vec<(i32, i32, i32, usize, f32)> = Vec::new();
    let mut ps: Vec<InsParent> = Vec::new();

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
                let kmin = jmin[y].max(jmin[z]) - j;
                let kmax = jmax[y].min(jmax[z]) - j;
                // each k in z's band at j + k, in order, with y's d band and row at j + k
                // and the Inside value of z it adds
                ks.clear();
                for k in kmin..=kmax {
                    let yk = (jpy + k) as usize;
                    let zk = (jpz + k) as usize;
                    if k < hdmin[z][zk] || k > hdmax[z][zk] {
                        continue;
                    }
                    let az = alpha[aat(z, jpz + k, k - hdmin[z][zk])];
                    ks.push((k, hdmin[y][yk], hdmax[y][yk], row[y][yk], az));
                }
                for d in (hdmin[v][jpv as usize]..=hdmax[v][jpv as usize]).rev() {
                    let dpv = d - hdmin[v][jpv as usize];
                    let cell = at(v, jpv, dpv);
                    let mut s = beta[cell];
                    for &(k, ylo, yhi, ry, az) in &ks {
                        if k < ylo - d || k > yhi - d {
                            continue;
                        }
                        s = logsum2_t(lt, s, beta[ry + (d - ylo + k) as usize] + az);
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
                    if kmin <= kmax {
                        let n = (kmax - kmin + 1) as usize;
                        let by = at(y, jpy, d - hdmin[y][jpy as usize] + kmin);
                        let bz = aat(z, jpz - d, kmin - hdmin[z][zd]);
                        for (&b, &a) in beta[by..by + n].iter().zip(&alpha[bz..bz + n]) {
                            s = logsum2_t(lt, s, b + a);
                        }
                    }
                    beta[cell] = s;
                }
            }
        } else if t == st::IL || t == st::IR {
            let plast = cm.plast[v];
            let pnum = cm.pnum[v];
            for j in (jmin[v]..=jmax[v]).rev() {
                let jpv = j - jmin[v];
                // the parents that can reach (j, d) for some d, in order
                ps.clear();
                let mut y = plast;
                while y > plast - pnum {
                    let yu = y as usize;
                    y -= 1;
                    let tsc = c.tsc[yu][v - cm.cfirst[yu] as usize];
                    let (kind, dj, off) = match cm.sttype[yu] {
                        st::MP => (0u8, 1, 2),
                        st::ML | st::IL => (1, 0, 1),
                        st::MR | st::IR => (2, 1, 1),
                        st::S | st::E | st::D => (3, 0, 0),
                        _ => continue,
                    };
                    if dj == 1 && j == li {
                        continue;
                    }
                    let jy = j + dj;
                    if jy < jmin[yu] || jy > jmax[yu] {
                        continue;
                    }
                    let jpy = (jy - jmin[yu]) as usize;
                    let er = if kind == 2 {
                        c.oesc[yu][res(j + 1)]
                    } else {
                        0.0
                    };
                    ps.push(InsParent {
                        kind,
                        off,
                        lo: hdmin[yu][jpy],
                        hi: hdmax[yu][jpy],
                        row: row[yu][jpy],
                        tsc,
                        y: yu,
                        er,
                    });
                }
                for d in (hdmin[v][jpv as usize]..=hdmax[v][jpv as usize]).rev() {
                    let i = j - d + 1;
                    let dpv = d - hdmin[v][jpv as usize];
                    let cell = at(v, jpv, dpv);
                    let mut s = beta[cell];
                    for &InsParent {
                        kind,
                        off,
                        lo,
                        hi,
                        row: ry,
                        tsc,
                        y: yu,
                        er,
                    } in &ps
                    {
                        if (kind == 0 || kind == 1) && d == j {
                            continue;
                        }
                        let dd = d + off;
                        if dd < lo || dd > hi {
                            continue;
                        }
                        let from = beta[ry + (dd - lo) as usize];
                        s = match kind {
                            0 => {
                                let e = c.oesc[yu][res(i - 1) * KP + res(j + 1)];
                                logsum2_t(lt, s, from + tsc + e)
                            }
                            1 => logsum2_t(lt, s, from + tsc + c.oesc[yu][res(i - 1)]),
                            2 => logsum2_t(lt, s, from + tsc + er),
                            _ => logsum2_t(lt, s, from + tsc),
                        };
                    }
                    beta[cell] = if s < IMPOSSIBLE { IMPOSSIBLE } else { s };
                }
            }
        } else {
            let plast = cm.plast[v];
            let pnum = cm.pnum[v];
            let vst = omx.vstart[v];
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
                // the parents come before v in the matrix
                assert!(y < v);
                let (bp, bv) = beta.split_at_mut(vst);
                for j in (jn..=jx).rev() {
                    let jpv = j - jmin[v];
                    let jpy = j - jmin[y];
                    let ys = (jpy + sdr) as usize;
                    let dn = hdmin[v][jpv as usize].max(hdmin[y][ys] - sd);
                    let dx = hdmax[v][jpv as usize].min(hdmax[y][ys] - sd);
                    if dn > dx {
                        continue;
                    }
                    // each cell (j, d) of v takes from (j + sdr, d + sd) of y: d = dn + k
                    let n = (dx - dn + 1) as usize;
                    let rv = row[v][jpv as usize] - vst + (dn - hdmin[v][jpv as usize]) as usize;
                    let ry = row[y][ys] + (dn + sd - hdmin[y][ys]) as usize;
                    let (dst, src) = (&mut bv[rv..rv + n], &bp[ry..ry + n]);
                    match em {
                        2 => {
                            let e = esc[res(j + 1)];
                            for (a, &f) in dst.iter_mut().zip(src) {
                                *a = logsum2_t(lt, *a, f + tsc + e);
                            }
                        }
                        3 => {
                            let xr = res(j + 1);
                            for (k, (a, &f)) in dst.iter_mut().zip(src).enumerate() {
                                // i - 1 = j - d
                                let e = esc[res(j - dn - k as i32) * KP + xr];
                                *a = logsum2_t(lt, *a, f + tsc + e);
                            }
                        }
                        1 => {
                            for (k, (a, &f)) in dst.iter_mut().zip(src).enumerate() {
                                let e = esc[res(j - dn - k as i32)];
                                *a = logsum2_t(lt, *a, f + tsc + e);
                            }
                        }
                        _ => {
                            for (a, &f) in dst.iter_mut().zip(src) {
                                *a = logsum2_t(lt, *a, f + tsc);
                            }
                        }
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
                            logsum2_t(lt, beta[x], from + endsc + e)
                        }
                        1 => {
                            let e = esc[res(i - 1)];
                            logsum2_t(lt, beta[x], from + endsc + e)
                        }
                        2 => logsum2_t(lt, beta[x], from + endsc + er),
                        _ => logsum2_t(lt, beta[x], from + endsc),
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
                beta[x] = logsum2_t(lt, beta[x], beta[el(j, d + 1)] + c.el_selfsc);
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
    let lt = flogsum_table();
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
                    e.l_pp[v][ip] = logsum2_t(lt, e.l_pp[v][ip], x);
                }
            }
        }
        if is_right(t) {
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                for d in hdmin[v][jp]..=hdmax[v][jp] {
                    let x = post.dp[post.at(v, jp, (d - hdmin[v][jp]) as usize)];
                    e.r_pp[v][jp] = logsum2_t(lt, e.r_pp[v][jp], x);
                }
            }
        }
    }
    if c.local() {
        for j in 1..=l {
            let mut i = j;
            for d in 1..=j {
                e.l_pp[m][i] = logsum2_t(lt, e.l_pp[m][i], post.dp[post.el(j, d)]);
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
                e.sum[i as usize] = logsum2_t(lt, e.sum[i as usize], e.l_pp[v][ip]);
            }
        }
        if is_right(t) {
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                e.sum[j as usize] = logsum2_t(lt, e.sum[j as usize], e.r_pp[v][jp]);
            }
        }
    }
    if c.local() {
        for i in 1..=l {
            e.sum[i] = logsum2_t(lt, e.sum[i], e.l_pp[m][i]);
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
                let s = logsum2_t(lt, e.l_pp[v][ip], e.l_pp[v + 1][ip2]);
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
                let s = logsum2_t(lt, e.r_pp[v][jp], e.r_pp[v + 2][jp2]);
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
    let lt = flogsum_table();
    let cm = &c.cm;
    let m = cm.m;
    let (imin, jmin, jmax, hdmin, hdmax) = (&b.imin, &b.jmin, &b.jmax, &b.hdmin, &b.hdmax);
    let (jp0, lp0) = root_cell(b, l);
    work.mx.grow(b, l, c.local());
    work.grow_shadows(c);
    let mx = &mut work.mx;
    optacc_shadow_dzero(c, b, mx, &mut work.ysh);
    let ysh = &mut work.ysh;
    let ksh = &mut work.ksh;
    let kstart = &work.kstart;
    let l_pp = &work.emit.l_pp;
    let r_pp = &work.emit.r_pp;
    let have_el = c.local();
    let alpha = &mut mx.dp;
    let row = &mx.row;
    let vstart = &mx.vstart;
    let el_row = &mx.el_row;
    let at = |v: usize, jp: usize, dp: usize| row[v][jp] + dp;
    if have_el {
        for j in 0..=l {
            alpha[el_row[j]] = l_pp[m][0];
            let mut i = j;
            for d in 1..=j {
                alpha[el_row[j] + d] = logsum2_t(lt, alpha[el_row[j] + d - 1], l_pp[m][i]);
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
            // the children whose bands hold j - sdr: their d band and row start
            let mut ch = [(0i32, 0i32, 0usize, 0usize); super::MAXCONNECT];
            for j in jmin[v]..=jmax[v] {
                let jp = (j - jmin[v]) as usize;
                let j_sdr = j - sdr;
                let mut nvalid = 0;
                for yo in 0..cn {
                    let y = c0 + yo;
                    if j_sdr >= jmin[y] && j_sdr <= jmax[y] {
                        let jpy = (j_sdr - jmin[y]) as usize;
                        ch[nvalid] = (hdmin[y][jpy], hdmax[y][jpy], row[y][jpy], yo);
                        nvalid += 1;
                    }
                }
                let mut i = j - hdmin[v][jp] + 1;
                for d in hdmin[v][jp]..=hdmax[v][jp] {
                    let dp = (d - hdmin[v][jp]) as usize;
                    let cell = at(v, jp, dp);
                    let mut a = alpha[cell];
                    let ds = d - sd;
                    for &(lo, hi, ry, yo) in &ch[..nvalid] {
                        if ds >= lo && ds <= hi {
                            let sc = alpha[ry + (ds - lo) as usize];
                            if sc > a {
                                a = sc;
                                ysh[cell] = yo as u8;
                            }
                        }
                    }
                    a = if t == st::IL {
                        logsum2_t(lt, a, l_pp[v][(i - imin[v]) as usize])
                    } else {
                        logsum2_t(lt, a, r_pp[v][jp])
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
            // the children come after v in the matrix
            let off = mx.vstart[v + 1];
            let (av, ach) = alpha.split_at_mut(off);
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
                        let n = (dx - dn + 1) as usize;
                        let rv = row[v][jpv] + (dn - hdmin[v][jpv]) as usize;
                        let ry = row[y][jpy] - off + (dn - hdmin[y][jpy] - sd) as usize;
                        let (dst, src) = (&mut av[rv..rv + n], &ach[ry..ry + n]);
                        let sh = &mut ysh[rv..rv + n];
                        for ((a, &sc), h) in dst.iter_mut().zip(src).zip(sh.iter_mut()) {
                            if sc > *a {
                                *a = sc;
                                *h = yo as u8;
                            }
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
                                logsum2_t(lt, alpha[x], lp)
                            } else {
                                logsum2_t(lt, alpha[x], logsum2_t(lt, lp, r_pp[v][jp]))
                            };
                            ip -= 1;
                        }
                    }
                    st::MR => {
                        for dp in 0..=n.max(-1) {
                            let x = r + dp as usize;
                            alpha[x] = logsum2_t(lt, alpha[x], r_pp[v][jp]);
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
            // where v's cells start in `ksh`, less where they start in the matrix
            let (ks, vs) = (kstart[v], vstart[v]);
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
                    // k <= d - hdmin[y][..] fails for every k > d
                    for k in kn..=kx.min(d) {
                        let jyk = (jpy - k) as usize;
                        if k >= d - hdmax[y][jyk] && k <= d - hdmin[y][jyk] {
                            let kpz = (k - hdmin[z][jpz]) as usize;
                            let dpy = (d - hdmin[y][jyk]) as usize;
                            let ay = alpha[at(y, jyk, dpy - k as usize)];
                            let az = alpha[at(z, jpz, kpz)];
                            let sc = logsum2_t(lt, ay, az);
                            if sc > alpha[cell]
                                && (d == k || not_impossible(ay))
                                && (k == 0 || not_impossible(az))
                            {
                                alpha[cell] = sc;
                                ksh[ks + cell - vs] = k;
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
    work: &AlignWork,
) -> Parsetree {
    let (ysh, ksh, mx) = (&work.ysh, &work.ksh, &work.mx);
    let cm = &c.cm;
    let m = cm.m;
    let mut tr = Parsetree::default();
    tr.insert(-1, LEFT, 1, l as i32, 0);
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
            let k = ksh[work.kstart[v] + mx.at(v, jp, dp) - mx.vstart[v]];
            pda.push(j);
            pda.push(k);
            pda.push(tr.n() as i32 - 1);
            j -= k;
            d -= k;
            i = j - d + 1;
            let y = cm.cfirst[v] as usize;
            tr.insert(tr.n() as i32 - 1, LEFT, i, j, y as i32);
            v = y;
        } else if t == st::E || t == st::EL {
            let Some(bifparent) = pda.pop() else { break };
            d = pda.pop().unwrap();
            j = pda.pop().unwrap();
            let bv = tr.state[bifparent as usize] as usize;
            let y = cm.cnum[bv] as usize;
            i = j - d + 1;
            tr.insert(bifparent, RIGHT, i, j, y as i32);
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
            let parent = tr.n() as i32 - 1;
            if yoffset == USED_EL {
                tr.insert(parent, LEFT, i, j, m as i32);
                v = m;
            } else if yoffset == USED_LOCAL_BEGIN {
                tr.insert(parent, LEFT, i, j, bb);
                v = bb as usize;
            } else {
                let y = cm.cfirst[v] as usize + yoffset as usize;
                tr.insert(parent, LEFT, i, j, y as i32);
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
    let lt = flogsum_table();
    let cm = &c.cm;
    let m = cm.m;
    let mut pp = vec![0u8; l];
    let mut sum_logp = IMPOSSIBLE;
    for x in 0..tr.n() {
        let v = tr.state[x] as usize;
        let i = tr.emitl[x];
        let j = tr.emitr[x];
        if v == m {
            for r in i..=j {
                let s = e.l_pp[m][r as usize];
                pp[(r - 1) as usize] = postcode_char(s);
                sum_logp = logsum2_t(lt, sum_logp, s);
            }
            continue;
        }
        let t = cm.sttype[v];
        if matches!(t, st::MP | st::ML | st::IL) {
            let s = e.l_pp[v][(i - b.imin[v]) as usize];
            pp[(i - 1) as usize] = postcode_char(s);
            sum_logp = logsum2_t(lt, sum_logp, s);
        }
        if matches!(t, st::MP | st::MR | st::IR) {
            let s = e.r_pp[v][(j - b.jmin[v]) as usize];
            pp[(j - 1) as usize] = postcode_char(s);
            sum_logp = logsum2_t(lt, sum_logp, s);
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
        tr.insert(-1, LEFT, 1, 10, 0);
        tr.insert(0, LEFT, 1, 10, 1);
        tr.insert(1, LEFT, 1, 5, 2);
        tr.insert(1, RIGHT, 6, 10, 3);
        assert_eq!(tr.nxtl, vec![1, 2, -1, -1]);
        assert_eq!(tr.nxtr, vec![-1, 3, -1, -1]);
        assert_eq!(tr.prv, vec![-1, 0, 1, 1]);
        assert!(tr.mode.iter().all(|&x| x == TRMODE_J));
    }
}
