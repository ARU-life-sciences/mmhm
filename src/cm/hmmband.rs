//! HMM bands: Infernal's constraints on the subsequences each CM state may align to, derived
//! from the posterior probabilities of a CP9 HMM (`hmmband.c`, `cp9_dp.c`).
//!
//! [`seq2bands`] is `cp9_Seq2Bands()` for the standard (not truncated) pipeline pass: CP9
//! Forward and Backward on the envelope (`cp9_Forward()`, `cp9_Backward()`), HMM bands that
//! exclude `tau/2` of the posterior mass on each side (`cp9_FB2HMMBands()`), made consistent
//! (`HMMBandsEnforceValidParse()`) and mapped to i and j bands on CM states
//! (`cp9_HMM2ijBands()`), then to d bands for each j (`ij2d_bands()`). [`iterate_seq2bands`]
//! tightens tau until the banded matrix fits (`cp9_IterateSeq2Bands()`), and
//! [`Bands::shift`] moves bands to a hit's coordinates (`cp9_ShiftCMBands()`).
//!
//! The integer DP is Infernal's, in the same order, with wrapping arithmetic (as gcc's code
//! behaves): the scaled-integer log-sum is not associative.

// public for dev/cmdump_hb_fmt.rs (tests/cm_hb_ref.rs, examples/cmdump_hb.rs), not API
#![doc(hidden)]
#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use super::config::{Configured, prob2score, sre_exp2};
use super::cp9::{Cp9, Cp9Map, EmitMap, emit_map, o};
use super::scan::ilogsum;
use super::trunc::{
    allows_truncation, enforces_final_res, enforces_first_res, fill_from_pass, pass,
};
use super::{Cm, NEG_INFTY, nd, sid, st, state_delta, state_left_delta, state_right_delta};

const IMAX: i32 = i32::MAX;
const IMIN: i32 = i32::MIN;

/// `sizeof(CM_HB_MX)` in Infernal 1.1.5 on x86-64, for `cm_hb_mx_SizeNeeded()`.
pub const SIZEOF_CM_HB_MX: usize = 64;

#[inline(always)]
fn a(x: i32, y: i32) -> i32 {
    x.wrapping_add(y)
}

#[inline(always)]
fn il(x: i32, y: i32) -> i32 {
    ilogsum(x, y)
}

/// A CP9 DP matrix (`CP9_MX`), rows 0..=L, columns 0..=M, flat.
#[derive(Clone, Debug, Default)]
pub struct Cp9Mx {
    pub m: usize,
    pub l: usize,
    pub mmx: Vec<i32>,
    pub imx: Vec<i32>,
    pub dmx: Vec<i32>,
    pub elmx: Vec<i32>,
}

impl Cp9Mx {
    fn grow(&mut self, l: usize, m: usize) {
        self.m = m;
        self.l = l;
        let n = (l + 1) * (m + 1);
        for v in [&mut self.mmx, &mut self.imx, &mut self.dmx, &mut self.elmx] {
            v.clear();
            v.resize(n, 0);
        }
    }
}

/// `cp9_Forward()` of residues `i0..=j0` (1-based; residue p is `dsq[p-1]`), full matrix.
/// Returns the score of the whole subsequence (`scA[L]`, scaled integer).
pub fn forward(h: &Cp9, dsq: &[u8], i0: usize, j0: usize, do_scan: bool, mx: &mut Cp9Mx) -> i32 {
    let m = h.m;
    let l = j0 + 1 - i0;
    mx.grow(l, m);
    let w = m + 1;
    let t = |s: usize, k: usize| h.otsc[k][s];
    let (mmx, imx, dmx, elmx) = (&mut mx.mmx, &mut mx.imx, &mut mx.dmx, &mut mx.elmx);
    mmx[0] = 0;
    imx[0] = NEG_INFTY;
    dmx[0] = NEG_INFTY;
    elmx[0] = NEG_INFTY;
    for k in 1..=m {
        mmx[k] = NEG_INFTY;
        imx[k] = NEG_INFTY;
        elmx[k] = NEG_INFTY;
        dmx[k] = il(
            il(
                a(mmx[k - 1], t(o::MD, k - 1)),
                a(imx[k - 1], t(o::ID, k - 1)),
            ),
            a(dmx[k - 1], t(o::DD, k - 1)),
        );
    }
    let mut endsc = NEG_INFTY;
    for j in i0..=j0 {
        let x = dsq[j - 1] as usize;
        let jp = j - i0 + 1;
        let cur = jp * w;
        let prv = (jp - 1) * w;
        endsc = NEG_INFTY;
        mmx[cur] = if do_scan { 0 } else { NEG_INFTY };
        dmx[cur] = NEG_INFTY;
        elmx[cur] = NEG_INFTY;
        let sc = il(
            il(a(mmx[prv], t(o::MI, 0)), a(imx[prv], t(o::II, 0))),
            a(dmx[prv], t(o::DI, 0)),
        );
        imx[cur] = a(sc, h.isc[0][x]);
        for k in 1..=m {
            let mut sc = il(
                il(
                    a(mmx[prv + k - 1], t(o::MM, k - 1)),
                    a(imx[prv + k - 1], t(o::IM, k - 1)),
                ),
                il(
                    a(dmx[prv + k - 1], t(o::DM, k - 1)),
                    a(mmx[prv], t(o::BM, k)),
                ),
            );
            for &c in &h.el_from_idx[k] {
                sc = il(sc, elmx[prv + c]);
            }
            mmx[cur + k] = a(sc, h.msc[k][x]);
            endsc = il(endsc, a(mmx[cur + k], t(o::ME, k)));
            let sc = il(
                il(a(mmx[prv + k], t(o::MI, k)), a(imx[prv + k], t(o::II, k))),
                a(dmx[prv + k], t(o::DI, k)),
            );
            imx[cur + k] = a(sc, h.isc[k][x]);
            dmx[cur + k] = il(
                il(
                    a(mmx[cur + k - 1], t(o::MD, k - 1)),
                    a(imx[cur + k - 1], t(o::ID, k - 1)),
                ),
                a(dmx[cur + k - 1], t(o::DD, k - 1)),
            );
            elmx[cur + k] = if h.el && h.has_el[k] {
                il(a(mmx[cur + k], t(o::MEL, k)), a(elmx[prv + k], h.el_selfsc))
            } else {
                NEG_INFTY
            };
        }
        endsc = il(
            il(endsc, a(dmx[cur + m], t(o::DM, m))),
            a(imx[cur + m], t(o::IM, m)),
        );
        for &c in &h.el_from_idx[m + 1] {
            endsc = il(endsc, elmx[cur + c]);
        }
    }
    endsc
}

/// `cp9_Backward()` of residues `i0..=j0`, full matrix. Returns `scA[0]`.
pub fn backward(h: &Cp9, dsq: &[u8], i0: usize, j0: usize, do_scan: bool, mx: &mut Cp9Mx) -> i32 {
    let m = h.m;
    let l = j0 + 1 - i0;
    mx.grow(l, m);
    let w = m + 1;
    let t = |s: usize, k: usize| h.otsc[k][s];
    let el = h.el;
    let (mmx, imx, dmx, elmx) = (&mut mx.mmx, &mut mx.imx, &mut mx.dmx, &mut mx.elmx);

    // row L
    let cur = l * w;
    let x = dsq[j0 - 1] as usize;
    for k in 1..=m {
        elmx[cur + k] = NEG_INFTY;
    }
    if el {
        for &c in &h.el_from_idx[m + 1] {
            elmx[cur + c] = 0;
        }
    }
    mmx[cur + m] = il(a(elmx[cur + m], t(o::MEL, m)), t(o::ME, m));
    mmx[cur + m] = a(mmx[cur + m], h.msc[m][x]);
    imx[cur + m] = a(t(o::IM, m), h.isc[m][x]);
    dmx[cur + m] = t(o::DM, m);
    for k in (1..m).rev() {
        let mut s = t(o::ME, k);
        s = il(s, a(dmx[cur + k + 1], t(o::MD, k)));
        if el {
            s = il(s, a(elmx[cur + k], t(o::MEL, k)));
        }
        mmx[cur + k] = a(s, h.msc[k][x]);
        imx[cur + k] = a(a(dmx[cur + k + 1], t(o::ID, k)), h.isc[k][x]);
        dmx[cur + k] = a(dmx[cur + k + 1], t(o::DD, k));
    }
    mmx[cur] = a(dmx[cur + 1], t(o::MD, 0));
    imx[cur] = a(a(dmx[cur + 1], t(o::ID, 0)), h.isc[0][x]);
    dmx[cur] = NEG_INFTY;
    elmx[cur] = NEG_INFTY;

    let mut i = j0 as i64 - 1;
    while i >= i0 as i64 {
        let iu = i as usize;
        let ip = iu - i0 + 1;
        let cur = ip * w;
        let prv = (ip + 1) * w;
        let x = dsq[iu - 1] as usize;
        for k in 0..=m {
            elmx[cur + k] = NEG_INFTY;
        }
        if el && h.has_el[m] {
            elmx[cur + m] = a(elmx[cur + m], h.el_selfsc);
        }
        mmx[cur + m] = a(a(imx[prv + m], t(o::MI, m)), h.msc[m][x]);
        if el && h.has_el[m] {
            mmx[cur + m] = il(mmx[cur + m], a(elmx[cur + m], t(o::MEL, m)));
        }
        imx[cur + m] = a(a(imx[prv + m], t(o::II, m)), h.isc[m][x]);
        dmx[cur + m] = a(imx[prv + m], t(o::DI, m));
        if el {
            for &c in &h.el_from_idx[m] {
                elmx[cur + c] = il(elmx[cur + c], mmx[prv + m]);
            }
        }
        if do_scan {
            if el {
                for &c in &h.el_from_idx[m + 1] {
                    elmx[cur + c] = 0;
                }
            }
            mmx[cur + m] = il(
                mmx[cur + m],
                il(a(elmx[cur + m], t(o::MEL, m)), t(o::ME, m)),
            );
            imx[cur + m] = il(imx[cur + m], t(o::IM, m));
            dmx[cur + m] = il(dmx[cur + m], t(o::DM, m));
        }
        for k in (1..m).rev() {
            if el {
                for &c in &h.el_from_idx[k] {
                    elmx[cur + c] = il(elmx[cur + c], mmx[prv + k]);
                }
            }
            if el && h.has_el[k] {
                elmx[cur + k] = il(elmx[cur + k], a(elmx[prv + k], h.el_selfsc));
            }
            let mut s = il(
                il(
                    a(mmx[prv + k + 1], t(o::MM, k)),
                    a(imx[prv + k], t(o::MI, k)),
                ),
                a(dmx[cur + k + 1], t(o::MD, k)),
            );
            if el && h.has_el[k] {
                s = il(s, a(elmx[cur + k], t(o::MEL, k)));
            }
            mmx[cur + k] = a(s, h.msc[k][x]);
            imx[cur + k] = a(
                il(
                    il(
                        a(mmx[prv + k + 1], t(o::IM, k)),
                        a(imx[prv + k], t(o::II, k)),
                    ),
                    a(dmx[cur + k + 1], t(o::ID, k)),
                ),
                h.isc[k][x],
            );
            if do_scan {
                mmx[cur + k] = il(mmx[cur + k], t(o::ME, k));
            }
            dmx[cur + k] = il(
                il(
                    a(mmx[prv + k + 1], t(o::DM, k)),
                    a(imx[prv + k], t(o::DI, k)),
                ),
                a(dmx[cur + k + 1], t(o::DD, k)),
            );
        }
        imx[cur] = a(
            il(
                il(a(mmx[prv + 1], t(o::IM, 0)), a(imx[prv], t(o::II, 0))),
                a(dmx[cur + 1], t(o::ID, 0)),
            ),
            h.isc[0][x],
        );
        dmx[cur] = NEG_INFTY;
        elmx[cur] = NEG_INFTY;
        let mut s = NEG_INFTY;
        for k in (1..=m).rev() {
            s = il(s, a(mmx[prv + k], t(o::BM, k)));
        }
        s = il(s, a(imx[prv], t(o::MI, 0)));
        s = il(s, a(dmx[cur + 1], t(o::MD, 0)));
        mmx[cur] = s;
        i -= 1;
    }

    // row 0
    let cur = 0;
    let prv = w;
    for k in 1..=m {
        elmx[cur + k] = NEG_INFTY;
    }
    mmx[cur + m] = NEG_INFTY;
    imx[cur + m] = NEG_INFTY;
    elmx[cur + m] = NEG_INFTY;
    dmx[cur + m] = a(imx[prv + m], t(o::DI, m));
    if do_scan {
        dmx[cur + m] = il(dmx[cur + m], t(o::DM, m));
    }
    for k in (1..m).rev() {
        mmx[cur + k] = NEG_INFTY;
        imx[cur + k] = NEG_INFTY;
        elmx[cur + k] = NEG_INFTY;
        dmx[cur + k] = il(
            il(
                a(mmx[prv + k + 1], t(o::DM, k)),
                a(imx[prv + k], t(o::DI, k)),
            ),
            a(dmx[cur + k + 1], t(o::DD, k)),
        );
    }
    imx[cur] = NEG_INFTY;
    dmx[cur] = NEG_INFTY;
    elmx[cur] = NEG_INFTY;
    let mut s = NEG_INFTY;
    for k in (1..=m).rev() {
        s = il(s, a(mmx[prv + k], t(o::BM, k)));
    }
    s = il(s, a(imx[prv], t(o::MI, 0)));
    s = il(s, a(dmx[cur + 1], t(o::MD, 0)));
    mmx[cur] = s;
    s
}

/// `DEFAULT_CP9BANDS_THRESH1`, `DEFAULT_CP9BANDS_THRESH2`: occupancy thresholds of HMM
/// positions 'maybe used' and 'likely used' in a truncated hit.
pub const THRESH1: f32 = 0.01;
pub const THRESH2: f32 = 0.98;

/// HMM and CM bands for one subsequence (`CP9Bands_t`).
#[derive(Clone, Debug)]
pub struct Bands {
    pub hmm_m: usize,
    pub cm_m: usize,
    /// Tail loss probability the bands were computed with.
    pub tau: f64,
    pub pn_min_m: Vec<i32>,
    pub pn_max_m: Vec<i32>,
    pub pn_min_i: Vec<i32>,
    pub pn_max_i: Vec<i32>,
    pub pn_min_d: Vec<i32>,
    pub pn_max_d: Vec<i32>,
    /// i and j bands per CM state (-1/-2: unreachable).
    pub imin: Vec<i32>,
    pub imax: Vec<i32>,
    pub jmin: Vec<i32>,
    pub jmax: Vec<i32>,
    /// d bands per state and j (index `j - jmin[v]`).
    pub hdmin: Vec<Vec<i32>>,
    pub hdmax: Vec<Vec<i32>>,
    /// Truncated passes: the occupancy thresholds (raised and lowered as tau is),
    /// the first and last HMM positions above them (`sp1`, `ep1`: thresh1; `sp2`, `ep2`:
    /// thresh2), and the i band of right and j band of left marginal alignments.
    pub thresh1: f32,
    pub thresh2: f32,
    pub sp1: i32,
    pub sp2: i32,
    pub ep1: i32,
    pub ep2: i32,
    pub rmarg_imin: i32,
    pub rmarg_imax: i32,
    pub lmarg_jmin: i32,
    pub lmarg_jmax: i32,
    /// Per state (0..=M, M the EL state): whether its J, L, R and T matrices are needed.
    pub jvalid: Vec<bool>,
    pub lvalid: Vec<bool>,
    pub rvalid: Vec<bool>,
    pub tvalid: Vec<bool>,
}

impl Bands {
    pub fn new(hmm_m: usize, cm_m: usize) -> Bands {
        Bands {
            hmm_m,
            cm_m,
            tau: 0.0,
            pn_min_m: vec![0; hmm_m + 1],
            pn_max_m: vec![0; hmm_m + 1],
            pn_min_i: vec![0; hmm_m + 1],
            pn_max_i: vec![0; hmm_m + 1],
            pn_min_d: vec![0; hmm_m + 1],
            pn_max_d: vec![0; hmm_m + 1],
            imin: vec![0; cm_m],
            imax: vec![0; cm_m],
            jmin: vec![0; cm_m],
            jmax: vec![0; cm_m],
            hdmin: vec![Vec::new(); cm_m],
            hdmax: vec![Vec::new(); cm_m],
            thresh1: THRESH1,
            thresh2: THRESH2,
            sp1: -1,
            sp2: -1,
            ep1: -1,
            ep2: -1,
            rmarg_imin: -1,
            rmarg_imax: -2,
            lmarg_jmin: -1,
            lmarg_jmax: -2,
            jvalid: vec![true; cm_m + 1],
            lvalid: vec![true; cm_m + 1],
            rvalid: vec![true; cm_m + 1],
            tvalid: (0..=cm_m).map(|v| v < cm_m).collect(),
        }
    }

    /// `ij2d_bands()`, after `cp9_GrowHDBands()`; `do_trunc`: for truncated alignment, where
    /// an MP state may emit only one residue.
    fn ij2d(&mut self, sttype: &[u8], do_trunc: bool) {
        for v in 0..self.cm_m {
            let n = (self.jmax[v] - self.jmin[v] + 1).max(0) as usize;
            let (hn, hx) = (&mut self.hdmin[v], &mut self.hdmax[v]);
            hn.clear();
            hx.clear();
            if sttype[v] == st::E {
                hn.resize(n, 0);
                hx.resize(n, 0);
            } else {
                let t = sttype[v];
                let dn = if do_trunc {
                    state_left_delta(t).max(state_right_delta(t)) as i32
                } else {
                    state_delta(t) as i32
                };
                for jp in 0..n as i32 {
                    let j = jp + self.jmin[v];
                    let hdn = j - self.imax[v] + 1;
                    let hdx = j - self.imin[v] + 1;
                    if hdx < dn {
                        hn.push(-1);
                        hx.push(-2);
                    } else {
                        hn.push(hdn.max(dn));
                        hx.push(hdx);
                    }
                }
            }
        }
    }

    /// `cp9_ShiftCMBands(cm, i, j, FALSE)`: bands for the hit `i..=j` in its own coordinates
    /// (1..=j-i+1).
    pub fn shift(&mut self, sttype: &[u8], i: i64, j: i64) {
        self.shift_tr(sttype, i, j, false)
    }

    /// `cp9_ShiftCMBands(cm, i, j, do_trunc)`.
    pub fn shift_tr(&mut self, sttype: &[u8], i: i64, j: i64, do_trunc: bool) {
        let ip = (i - 1) as i32;
        let lp = (j - i + 1) as i32;
        for v in 0..self.cm_m {
            let t = sttype[v];
            let sd = state_delta(t) as i32;
            let sdlr = state_left_delta(t).max(state_right_delta(t)) as i32;
            if self.imin[v] > 0 {
                let min_i = 1;
                let max_i = if do_trunc { lp + 1 - sdlr } else { lp + 1 - sd };
                let min_j = if do_trunc { sdlr } else { sd };
                let max_j = lp.max(min_j);
                self.imin[v] = (self.imin[v] - ip).max(min_i);
                self.imax[v] = (self.imax[v] - ip).min(max_i);
                self.jmin[v] = (self.jmin[v] - ip).max(min_j);
                self.jmax[v] = (self.jmax[v] - ip).min(max_j);
                if self.imax[v] < min_i
                    || self.jmax[v] < min_j
                    || self.imin[v] > max_i
                    || self.jmin[v] > max_j
                {
                    self.imin[v] = -1;
                    self.jmin[v] = -1;
                    self.imax[v] = -2;
                    self.jmax[v] = -2;
                }
            }
        }
        self.ij2d(sttype, do_trunc);
    }

    /// `cm_hb_mx_SizeNeeded()`: cells and megabytes of the banded matrix for a subsequence of
    /// length `l`, `local_end` if the model has local ends (the EL deck).
    pub fn hb_mx_size(&self, l: usize, local_end: bool) -> (i64, f32) {
        let mut ncells: i64 = 0;
        let mut mb = (SIZEOF_CM_HB_MX + (self.cm_m + 1) * 8 + (self.cm_m + 1) * 4) as f32;
        for v in 0..self.cm_m {
            let jbw = self.jmax[v] - self.jmin[v];
            mb += (8i64 * (jbw as i64 + 1)) as u64 as f32;
            for jp in 0..=jbw {
                if jp < 0 {
                    break;
                }
                let jp = jp as usize;
                ncells += (self.hdmax[v][jp] - self.hdmin[v][jp] + 1) as i64;
            }
        }
        if local_end {
            ncells += (((l as i64 + 2) * (l as i64 + 1)) as f64 * 0.5) as i64;
        }
        mb += (4i64.wrapping_mul(ncells)) as u64 as f32;
        mb = (mb as f64 * 0.000001) as f32;
        (ncells, mb)
    }

    /// `cm_tr_hb_mx_SizeNeeded()`: megabytes of the truncated banded matrix (J, L, R and T
    /// decks of the valid states) for a subsequence of length `l`.
    pub fn tr_hb_mx_size(&self, l: usize, local_end: bool) -> f32 {
        let m = self.cm_m;
        let (mut jn, mut ln, mut rn, mut tn) = (0i64, 0i64, 0i64, 0i64);
        let mut mb = (SIZEOF_CM_TR_HB_MX + 4 * (m + 1) * 8 + 4 * (m + 1) * 4) as f32;
        for v in 0..m {
            let jbw = self.jmax[v] - self.jmin[v];
            let cells = || -> i64 {
                (0..=jbw)
                    .map(|jp| (self.hdmax[v][jp as usize] - self.hdmin[v][jp as usize] + 1) as i64)
                    .sum()
            };
            for (valid, n) in [
                (self.jvalid[v], &mut jn),
                (self.lvalid[v], &mut ln),
                (self.rvalid[v], &mut rn),
                (self.tvalid[v], &mut tn),
            ] {
                if valid {
                    mb += (8i64 * (jbw as i64 + 1)) as u64 as f32;
                    *n += cells();
                }
            }
        }
        if local_end {
            let el = (((l as i64 + 2) * (l as i64 + 1)) as f64 * 0.5) as i64;
            for (valid, n) in [
                (self.jvalid[m], &mut jn),
                (self.lvalid[m], &mut ln),
                (self.rvalid[m], &mut rn),
            ] {
                if valid {
                    mb += (8 * (l + 1)) as f32;
                    *n += el;
                }
            }
        }
        for n in [jn, ln, rn, tn] {
            mb += (4i64.wrapping_mul(n)) as u64 as f32;
        }
        (mb as f64 * 0.000001) as f32
    }
}

/// `sizeof(CM_TR_HB_MX)` in Infernal 1.1.5 on x86-64, for `cm_tr_hb_mx_SizeNeeded()`.
pub const SIZEOF_CM_TR_HB_MX: usize = 192;

/// `StateIsDetached()`.
fn detached(cm: &Cm, v: usize) -> bool {
    v + 1 < cm.m && cm.stid[v + 1] == sid::END_E
}

/// `cp9_FB2HMMBands()` with `pmx == bmx` (the posteriors overwrite the Backward matrix).
fn fb2hmmbands(
    h: &Cp9,
    dsq: &[u8],
    fmx: &Cp9Mx,
    bmx: &mut Cp9Mx,
    b: &mut Bands,
    i0: usize,
    j0: usize,
    p_thresh: f64,
    did_fwd_scan: bool,
) {
    let m = h.m;
    let w = m + 1;
    let l = j0 + 1 - i0;
    let thresh = prob2score(((1.0 - p_thresh) / 2.0) as f32, 1.0);
    let mut mass_m = vec![NEG_INFTY; m + 1];
    let mut mass_i = vec![NEG_INFTY; m + 1];
    let mut mass_d = vec![NEG_INFTY; m + 1];
    let mut nset_m = vec![false; m + 1];
    let mut nset_i = vec![false; m + 1];
    let mut nset_d = vec![false; m + 1];
    let mut xset_m = vec![false; m + 1];
    let mut xset_i = vec![false; m + 1];
    let mut xset_d = vec![false; m + 1];
    let sc = if did_fwd_scan {
        let mut s = NEG_INFTY;
        for ip in 0..=l {
            s = il(s, bmx.mmx[ip * w]);
        }
        s
    } else {
        bmx.mmx[0]
    };
    let i0m1 = (i0 as i32 - 1).max(0);
    let (pm, pi, pd) = (&mut bmx.mmx, &mut bmx.imx, &mut bmx.dmx);
    pm[0] = a(fmx.mmx[0], pm[0]).wrapping_sub(sc);
    pi[0] = NEG_INFTY;
    pd[0] = NEG_INFTY;
    mass_m[0] = pm[0];
    if mass_m[0] > thresh {
        b.pn_min_m[0] = i0m1;
        nset_m[0] = true;
    }
    mass_i[0] = NEG_INFTY;
    mass_d[0] = NEG_INFTY;
    for k in 1..=m {
        pm[k] = NEG_INFTY;
        pi[k] = NEG_INFTY;
        pd[k] = a(fmx.dmx[k], pd[k]).wrapping_sub(sc);
        mass_d[k] = pd[k];
        if mass_d[k] > thresh {
            b.pn_min_d[k] = i0m1;
            nset_d[k] = true;
        }
    }
    for ip in 1..=l {
        let i = i0 + ip - 1;
        let x = dsq[i - 1] as usize;
        let r = ip * w;
        pm[r] = a(fmx.mmx[r], pm[r]).wrapping_sub(sc).max(NEG_INFTY);
        if !nset_m[0] {
            mass_m[0] = il(mass_m[0], pm[r]);
            if mass_m[0] > thresh {
                b.pn_min_m[0] = i as i32;
                nset_m[0] = true;
            }
        }
        pi[r] = a(fmx.imx[r], pi[r])
            .wrapping_sub(h.isc[0][x])
            .wrapping_sub(sc)
            .max(NEG_INFTY);
        if !nset_i[0] {
            mass_i[0] = il(mass_i[0], pi[r]);
            if mass_i[0] > thresh {
                b.pn_min_i[0] = i as i32;
                nset_i[0] = true;
            }
        }
        pd[r] = NEG_INFTY;
        for k in 1..=m {
            let c = r + k;
            pm[c] = a(fmx.mmx[c], pm[c])
                .wrapping_sub(h.msc[k][x])
                .wrapping_sub(sc)
                .max(NEG_INFTY);
            pi[c] = a(fmx.imx[c], pi[c])
                .wrapping_sub(h.isc[k][x])
                .wrapping_sub(sc)
                .max(NEG_INFTY);
            pd[c] = a(fmx.dmx[c], pd[c]).wrapping_sub(sc).max(NEG_INFTY);
            if !nset_m[k] {
                mass_m[k] = il(mass_m[k], pm[c]);
                if mass_m[k] > thresh {
                    b.pn_min_m[k] = i as i32;
                    nset_m[k] = true;
                }
            }
            if !nset_i[k] {
                mass_i[k] = il(mass_i[k], pi[c]);
                if mass_i[k] > thresh {
                    b.pn_min_i[k] = i as i32;
                    nset_i[k] = true;
                }
            }
            if !nset_d[k] {
                mass_d[k] = il(mass_d[k], pd[c]);
                if mass_d[k] > thresh {
                    b.pn_min_d[k] = i as i32;
                    nset_d[k] = true;
                }
            }
        }
    }
    mass_m.fill(NEG_INFTY);
    mass_i.fill(NEG_INFTY);
    mass_d.fill(NEG_INFTY);
    for ip in (1..=l).rev() {
        let i = (i0 + ip - 1) as i32;
        let r = ip * w;
        for k in 0..=m {
            if !xset_m[k] {
                mass_m[k] = il(mass_m[k], pm[r + k]);
                if mass_m[k] > thresh {
                    b.pn_max_m[k] = i;
                    xset_m[k] = true;
                }
            }
            if !xset_i[k] {
                mass_i[k] = il(mass_i[k], pi[r + k]);
                if mass_i[k] > thresh {
                    b.pn_max_i[k] = i;
                    xset_i[k] = true;
                }
            }
            if !xset_d[k] {
                mass_d[k] = il(mass_d[k], pd[r + k]);
                if mass_d[k] > thresh {
                    b.pn_max_d[k] = i;
                    xset_d[k] = true;
                }
            }
        }
    }
    if !xset_m[0] {
        mass_m[0] = il(mass_m[0], pm[0]);
        if mass_m[0] > thresh {
            b.pn_max_m[0] = i0m1;
            xset_m[0] = true;
        }
    }
    for k in 1..=m {
        if !xset_d[k] {
            mass_d[k] = il(mass_d[k], pd[k]);
            if mass_d[k] > thresh {
                b.pn_max_d[k] = i0m1;
                xset_d[k] = true;
            }
        }
    }
    for k in 0..=m {
        if !nset_m[k] || !xset_m[k] || b.pn_max_m[k] < b.pn_min_m[k] {
            b.pn_min_m[k] = -1;
            b.pn_max_m[k] = -1;
        }
        if !nset_i[k] || !xset_i[k] || b.pn_max_i[k] < b.pn_min_i[k] {
            b.pn_min_i[k] = -1;
            b.pn_max_i[k] = -1;
        }
        if !nset_d[k] || !xset_d[k] || b.pn_max_d[k] < b.pn_min_d[k] {
            b.pn_min_d[k] = -1;
            b.pn_max_d[k] = -1;
        }
    }
    b.pn_min_d[0] = -1;
    b.pn_max_d[0] = -1;
}

/// `HMMBandsFixUnreachable()`.
fn fix_unreachable(b: &mut Bands, k: usize, r_prv_min: i32) {
    let mut nxt_m = -1;
    let mut nxt_d = -1;
    if b.pn_min_m[k] != -1 && b.pn_max_m[k] != -1 && b.pn_max_m[k] - 1 > r_prv_min {
        nxt_m = (b.pn_min_m[k] - 1).max(r_prv_min);
    }
    if b.pn_min_d[k] != -1 && b.pn_max_d[k] != -1 && b.pn_max_d[k] > r_prv_min {
        nxt_d = b.pn_min_d[k].max(r_prv_min);
    }
    if nxt_m != -1 || nxt_d != -1 {
        let nxt_n = if nxt_m == -1 {
            nxt_d
        } else if nxt_d == -1 {
            nxt_m
        } else {
            nxt_m.min(nxt_d)
        };
        b.pn_min_i[k - 1] = if b.pn_min_i[k - 1] != -1 {
            b.pn_min_i[k - 1].min(r_prv_min + 1)
        } else {
            r_prv_min + 1
        };
        b.pn_max_i[k - 1] = if b.pn_max_i[k - 1] != -1 {
            b.pn_max_i[k - 1].max(nxt_n)
        } else {
            nxt_n
        };
    } else {
        let mut kp = k;
        while kp <= b.hmm_m && b.pn_max_m[kp] < r_prv_min + 1 && b.pn_max_d[kp] < r_prv_min {
            b.pn_min_d[kp] = r_prv_min;
            b.pn_max_d[kp] = r_prv_min;
            kp += 1;
        }
    }
}

/// `HMMBandsFillGap()`.
fn fill_gap(
    b: &mut Bands,
    k: i64,
    min1: i32,
    max1: i32,
    min2: i32,
    max2: i32,
    prv_nd_r_mn: i32,
    prv_nd_r_dn: i32,
) {
    assert!(
        k > 0,
        "HMMBandsFillGap() at node 0 reads r_mn[-1] in Infernal"
    );
    let k = k as usize;
    let right_min = if min1 <= min2 { min2 } else { min1 };
    let left_max = if min1 <= min2 { max1 } else { max2 };
    assert!(right_min - left_max > 1);
    let mut inn = IMAX;
    if prv_nd_r_mn != IMAX {
        inn = inn.min(prv_nd_r_mn + 1);
    }
    if prv_nd_r_dn != IMAX {
        inn = inn.min(prv_nd_r_dn);
    }
    assert!(inn != IMAX);
    let ix = right_min - 1;
    b.pn_min_i[k] = if b.pn_min_i[k] != -1 {
        b.pn_min_i[k].min(inn)
    } else {
        inn
    };
    b.pn_max_i[k] = if b.pn_max_i[k] != -1 {
        b.pn_max_i[k].max(ix)
    } else {
        ix
    };
    assert!(b.pn_min_i[k] <= b.pn_max_i[k]);
}

/// Reachable residue ranges per HMM node (`r_*` of `HMMBandsEnforceValidParse()`).
struct Reach {
    mn: Vec<i32>,
    mx: Vec<i32>,
    inn: Vec<i32>,
    ix: Vec<i32>,
    dn: Vec<i32>,
    dx: Vec<i32>,
    nn_i: Vec<i32>,
    nx_i: Vec<i32>,
    nn_j: Vec<i32>,
    nx_j: Vec<i32>,
}

/// `HMMBandsEnforceValidParse()`.
fn enforce_valid_parse(h: &Cp9, b: &mut Bands, i0: i32, j0: i32, doing_search: bool) -> Reach {
    let hm = b.hmm_m;
    let local = h.local_begin && h.local_end;
    let n1 = hm + 1;
    let mut r = Reach {
        mn: vec![IMAX; n1],
        mx: vec![IMIN; n1],
        inn: vec![IMAX; n1],
        ix: vec![IMIN; n1],
        dn: vec![IMAX; n1],
        dx: vec![IMIN; n1],
        nn_i: vec![IMAX; n1],
        nx_i: vec![IMIN; n1],
        nn_j: vec![IMAX; n1],
        nx_j: vec![IMIN; n1],
    };
    let mut nn_hmm = vec![IMAX; n1];
    let mut nx_hmm = vec![IMIN; n1];
    let (mut begn, mut begx, mut endn, mut endx) = (IMAX, IMIN, IMAX, IMIN);
    let mut was_unr = vec![false; n1];
    let mut filled_gap = vec![false; n1];
    if b.pn_min_m[0] != -1 {
        r.mn[0] = b.pn_min_m[0];
        r.mx[0] = b.pn_max_m[0];
    }
    // the gap test `MIN(x, mx) - MAX(n, mn) < -1`, in wrapping arithmetic
    let gap = |x: i32, mx: i32, n: i32, mn: i32| x.min(mx).wrapping_sub(n.max(mn)) < -1;
    let overlaps = |x: i32, pmax: i32, n: i32, pmin: i32| x.min(pmax) - n.max(pmin) >= 0;
    let mut k: i64 = 0;
    while k <= hm as i64 {
        let ku = k as usize;
        let mut just_filled_gap = false;
        // into I_k from M_k and D_k
        for (sn, sx) in [(r.mn[ku], r.mx[ku]), (r.dn[ku], r.dx[ku])] {
            if sn <= sx && b.pn_min_i[ku] != -1 {
                let mut n = sn + 1;
                let mut x = sx + 1;
                if overlaps(x, b.pn_max_i[ku], n, b.pn_min_i[ku]) {
                    n = n.max(b.pn_min_i[ku]);
                    n = n.min(b.pn_max_i[ku]);
                    x = x.min(b.pn_max_i[ku]);
                    r.inn[ku] = r.inn[ku].min(n);
                    r.ix[ku] = r.ix[ku].max(x);
                }
            }
        }
        if r.inn[ku] <= r.ix[ku] && b.pn_min_i[ku] != -1 {
            if r.inn[ku] <= b.pn_max_i[ku] {
                r.ix[ku] = b.pn_max_i[ku];
            } else {
                r.inn[ku] = IMAX;
                r.ix[ku] = IMIN;
            }
        }
        if ku < hm {
            let k1 = ku + 1;
            // into M_k+1 from M_k, D_k, I_k
            for (src, sn, sx) in [
                (0, r.mn[ku], r.mx[ku]),
                (2, r.dn[ku], r.dx[ku]),
                (1, r.inn[ku], r.ix[ku]),
            ] {
                if sn <= sx && b.pn_min_m[k1] != -1 {
                    let mut n = sn + 1;
                    let mut x = sx + 1;
                    if overlaps(x, b.pn_max_m[k1], n, b.pn_min_m[k1]) {
                        n = n.max(b.pn_min_m[k1]);
                        n = n.min(b.pn_max_m[k1]);
                        x = x.min(b.pn_max_m[k1]);
                        // Infernal skips this test when r_mn[k+1] is unset, except from I_k
                        if (src == 1 || r.mn[k1] != IMAX) && !local && gap(x, r.mx[k1], n, r.mn[k1])
                        {
                            let (pm, pd) = prev(&r, k);
                            fill_gap(b, k, n, x, r.mn[k1], r.mx[k1], pm, pd);
                            just_filled_gap = true;
                        }
                        r.mn[k1] = r.mn[k1].min(n);
                        r.mx[k1] = r.mx[k1].max(x);
                    }
                }
            }
            if h.el && b.pn_min_m[k1] != -1 {
                for &kp in &h.el_from_idx[k1] {
                    if r.mn[kp] <= r.mx[kp] {
                        let mut n = r.mn[kp];
                        let mut x = j0;
                        if overlaps(x, b.pn_max_m[k1], n, b.pn_min_m[k1]) {
                            n = n.max(b.pn_min_m[k1]);
                            n = n.min(b.pn_max_m[k1]);
                            x = x.min(b.pn_max_m[k1]);
                            if r.mn[k1] != IMAX && !local && gap(x, r.mx[k1], n, r.mn[k1]) {
                                let (pm, pd) = prev(&r, k);
                                fill_gap(b, k, n, x, r.mn[k1], r.mx[k1], pm, pd);
                                just_filled_gap = true;
                            }
                            r.mn[k1] = r.mn[k1].min(n);
                            r.mx[k1] = r.mx[k1].max(x);
                        }
                    }
                }
            }
            if local && b.pn_min_m[k1] != -1 {
                if doing_search {
                    r.mn[k1] = r.mn[k1].min(b.pn_min_m[k1]);
                    r.mx[k1] = r.mx[k1].max(b.pn_max_m[k1]);
                } else if b.pn_min_m[k1] == r.mn[0] + 1 {
                    r.mn[k1] = r.mn[k1].min(r.mn[0] + 1);
                    r.mx[k1] = r.mx[k1].max(r.mn[0] + 1);
                }
            }
        }
        if (ku == hm || local) && r.mn[ku] <= r.mx[ku] && h.otsc[ku][o::ME] != NEG_INFTY {
            endn = endn.min(r.mn[ku]);
            endx = endx.max(r.mx[ku]);
        }
        if ku == hm {
            if r.dn[ku] <= r.dx[ku] && h.otsc[ku][o::DM] != NEG_INFTY {
                endn = endn.min(r.dn[ku]);
                endx = endx.max(r.dx[ku]);
            }
            if r.inn[ku] <= r.ix[ku] && h.otsc[ku][o::IM] != NEG_INFTY {
                endn = endn.min(r.inn[ku]);
                endx = endx.max(r.inn[ku]);
            }
        }
        if ku < hm {
            let k1 = ku + 1;
            // into D_k+1 from M_k, I_k, D_k
            for (sn, sx) in [
                (r.mn[ku], r.mx[ku]),
                (r.inn[ku], r.ix[ku]),
                (r.dn[ku], r.dx[ku]),
            ] {
                if sn <= sx && b.pn_min_d[k1] != -1 {
                    let mut n = sn;
                    let mut x = sx;
                    if overlaps(x, b.pn_max_d[k1], n, b.pn_min_d[k1]) {
                        n = n.max(b.pn_min_d[k1]);
                        n = n.min(b.pn_max_d[k1]);
                        x = x.min(b.pn_max_d[k1]);
                        if r.dn[k1] != IMAX && !local && gap(x, r.dx[k1], n, r.dn[k1]) {
                            let (pm, pd) = prev(&r, k);
                            fill_gap(b, k, n, x, r.dn[k1], r.dx[k1], pm, pd);
                            just_filled_gap = true;
                        }
                        r.dn[k1] = r.dn[k1].min(n);
                        r.dx[k1] = r.dx[k1].max(x);
                    }
                }
            }
        }
        if r.mn[ku] <= r.mx[ku] {
            nn_hmm[ku] = nn_hmm[ku].min(r.mn[ku]);
            nx_hmm[ku] = nx_hmm[ku].max(r.mx[ku]);
            let sd = 1;
            if ku != hm {
                r.nn_i[ku + 1] = r.nn_i[ku + 1].min(r.mn[ku] + sd);
                r.nx_i[ku + 1] = r.nx_i[ku + 1].max(r.mx[ku] + sd);
            }
            if ku != 0 {
                r.nn_j[ku - 1] = r.nn_j[ku - 1].min(r.mn[ku] - sd);
                r.nx_j[ku - 1] = r.nx_j[ku - 1].max(r.mx[ku] - sd);
            }
            if (local && ku > 0) || ku == hm {
                if doing_search {
                    r.nn_j[ku] = r.nn_j[ku].min(r.mn[ku]);
                    r.nx_j[ku] = r.nx_j[ku].max(r.mx[ku]);
                } else if r.mx[ku] == j0 {
                    r.nn_j[ku] = r.nn_j[ku].min(j0);
                    r.nx_j[ku] = r.nx_j[ku].max(j0);
                }
            }
            if (local && ku > 0) || ku == 1 {
                if doing_search {
                    r.nn_i[ku] = r.nn_i[ku].min(r.mn[ku]);
                    r.nx_i[ku] = r.nx_i[ku].max(r.mx[ku]);
                    begn = begn.min(r.mn[ku]);
                    begx = begx.max(r.mx[ku]);
                } else if r.mn[ku] == i0 {
                    r.nn_i[ku] = r.nn_i[ku].min(i0);
                    r.nx_i[ku] = r.nx_i[ku].max(i0);
                }
            }
        }
        if r.inn[ku] <= r.ix[ku] {
            nn_hmm[ku] = nn_hmm[ku].min(r.inn[ku]);
            nx_hmm[ku] = nx_hmm[ku].max(r.ix[ku]);
            let sd = 1;
            if ku != hm {
                r.nn_i[ku + 1] = r.nn_i[ku + 1].min(r.inn[ku] + sd);
                r.nx_i[ku + 1] = r.nx_i[ku + 1].max(r.ix[ku] + sd);
            }
            r.nn_j[ku] = r.nn_j[ku].min(r.inn[ku] - sd);
            r.nx_j[ku] = r.nx_j[ku].max(r.ix[ku] - sd);
            if ku == 0 {
                begn = begn.min(r.inn[ku]);
                begx = begx.max(r.ix[ku]);
            }
        }
        if r.dn[ku] <= r.dx[ku] {
            nn_hmm[ku] = nn_hmm[ku].min(r.dn[ku]);
            nx_hmm[ku] = nx_hmm[ku].max(r.dx[ku]);
            if ku != hm {
                r.nn_i[ku + 1] = r.nn_i[ku + 1].min(r.dn[ku] + 1);
                r.nx_i[ku + 1] = r.nx_i[ku + 1].max(r.dx[ku] + 1);
            }
            if ku != 0 {
                r.nn_j[ku - 1] = r.nn_j[ku - 1].min(r.dn[ku]);
                r.nx_j[ku - 1] = r.nx_j[ku - 1].max(r.dx[ku]);
            }
            if ku == 1 {
                begn = begn.min(r.dn[ku] + 1);
                begx = begx.max(r.dx[ku] + 1);
            }
        }
        if !local && r.mn[ku] > r.mx[ku] && r.dn[ku] > r.dx[ku] {
            assert!(ku != 0);
            assert!(
                !was_unr[ku],
                "HMMBandsEnforceValidParse(): node {ku} unreachable in second pass"
            );
            was_unr[ku] = true;
            fix_unreachable(b, ku, nn_hmm[ku - 1]);
            k -= 2;
        } else if just_filled_gap {
            assert!(
                !filled_gap[ku],
                "HMMBandsEnforceValidParse(): node {ku} needed a gap filled in second pass"
            );
            filled_gap[ku] = true;
            k -= 1;
        }
        k += 1;
    }
    if !doing_search {
        begn = i0;
        begx = i0;
        endn = j0;
        endx = j0;
    }
    r.nn_i[1] = r.nn_i[1].min(begn);
    r.nx_i[1] = r.nx_i[1].max(begx);
    r.nn_j[hm] = r.nn_j[hm].min(endn);
    r.nx_j[hm] = r.nx_j[hm].max(endx);
    for k in 0..=hm {
        for (n, x) in [
            (&mut r.mn[k], &mut r.mx[k]),
            (&mut r.inn[k], &mut r.ix[k]),
            (&mut r.dn[k], &mut r.dx[k]),
        ] {
            if *n == IMAX {
                *n = -1;
            }
            if *x == IMIN {
                *x = -2;
            }
        }
        if local {
            for (n, x) in [
                (&mut r.nn_i[k], &mut r.nx_i[k]),
                (&mut r.nn_j[k], &mut r.nx_j[k]),
            ] {
                if *n == IMAX {
                    *n = -1;
                }
                if *x == IMIN {
                    *x = -2;
                }
            }
        }
    }
    r
}

/// `r_mn[k-1]` and `r_dn[k-1]` for `HMMBandsFillGap()`; k is never 0 there (asserted).
fn prev(r: &Reach, k: i64) -> (i32, i32) {
    if k == 0 {
        (IMAX, IMAX) // fill_gap() refuses k == 0
    } else {
        (r.mn[k as usize - 1], r.dn[k as usize - 1])
    }
}

/// `cp9_HMM2ijBands()`, not truncated.
fn hmm2ij(
    cm: &Cm,
    local_cm: bool,
    h: &Cp9,
    map: &Cp9Map,
    b: &mut Bands,
    i0: i32,
    j0: i32,
    doing_search: bool,
    do_trunc: bool,
) {
    let hm = b.hmm_m;
    let hmm_is_localized = h.local_begin || h.local_end || h.el;
    let m = cm.m;
    b.imin.fill(-1);
    b.imax.fill(-2);
    b.jmin.fill(-1);
    b.jmax.fill(-2);
    let r = enforce_valid_parse(h, b, i0, j0, doing_search);
    let (imin, imax, jmin, jmax) = (&mut b.imin, &mut b.imax, &mut b.jmin, &mut b.jmax);
    let (lvalid, rvalid, tvalid) = (&b.lvalid, &b.rvalid, &b.tvalid);
    let jvalid = &mut b.jvalid;
    let mut lpos: i32 = 0;
    let mut rpos: i32 = 0;
    let mut nd_pda: Vec<usize> = vec![0, 0];
    let mut lpos_pda: Vec<i32> = Vec::new();
    let ri = |x: i32| x as usize;
    while let Some(n) = nd_pda.pop() {
        let on_right = nd_pda.pop().unwrap();
        if on_right == 1 {
            match cm.ndtype[n] {
                nd::BIF => {
                    let v = cm.nodemap[n];
                    let w = cm.cfirst[v] as usize;
                    let y = cm.cnum[v] as usize;
                    imin[v] = if imin[w] != -1 { imin[w] } else { imin[y] };
                    imax[v] = if imax[w] != -2 { imax[w] } else { imax[y] };
                    jmin[v] = if jmin[y] != -1 { jmin[y] } else { jmin[w] };
                    jmax[v] = if jmax[y] != -2 { jmax[y] } else { jmax[w] };
                    if !do_trunc
                        && (imin[w] == -1
                            || jmin[w] == -1
                            || imin[y] == -1
                            || jmin[y] == -1
                            || imax[w] == -2
                            || jmax[y] == -2)
                    {
                        for s in [v, w, y, y + 1] {
                            imin[s] = -1;
                            jmin[s] = -1;
                            imax[s] = -2;
                            jmax[s] = -2;
                        }
                    }
                }
                nd::MATP => {
                    lpos = map.nd2lpos[n];
                    rpos = map.nd2rpos[n];
                    let v = cm.nodemap[n];
                    let rp = ri(rpos);
                    jmin[v] = r.mn[rp];
                    jmax[v] = r.mx[rp];
                    jmin[v + 1] = r.dn[rp];
                    jmax[v + 1] = r.dx[rp];
                    jmin[v + 2] = r.mn[rp];
                    jmax[v + 2] = r.mx[rp];
                    jmin[v + 3] = r.dn[rp];
                    jmax[v + 3] = r.dx[rp];
                    jmin[v + 4] = r.nn_j[rp - 1];
                    jmax[v + 4] = r.nx_j[rp - 1];
                    jmin[v + 5] = r.inn[rp - 1];
                    jmax[v + 5] = r.ix[rp - 1];
                    imin[v + 5] = r.nn_i[ri(lpos) + 1];
                    imax[v + 5] = r.nx_i[ri(lpos) + 1];
                    assert!(
                        imin[v + 5] != 0,
                        "cp9_HMM2ijBands(): v {} lpos {lpos}",
                        v + 5
                    );
                }
                nd::MATL => {
                    lpos = map.nd2lpos[n];
                    let v = cm.nodemap[n];
                    let rp = ri(rpos);
                    for s in v..v + 3 {
                        jmin[s] = r.nn_j[rp];
                        jmax[s] = r.nx_j[rp];
                    }
                }
                nd::MATR => {
                    rpos = map.nd2rpos[n];
                    let v = cm.nodemap[n];
                    let (rp, lp) = (ri(rpos), ri(lpos));
                    jmin[v] = r.mn[rp];
                    jmax[v] = r.mx[rp];
                    jmin[v + 1] = r.dn[rp];
                    jmax[v + 1] = r.dx[rp];
                    jmin[v + 2] = r.inn[rp - 1];
                    jmax[v + 2] = r.ix[rp - 1];
                    for s in v..v + 3 {
                        imin[s] = r.nn_i[lp];
                        imax[s] = r.nx_i[lp];
                    }
                }
                nd::BEGL | nd::BEGR => {
                    let v = cm.nodemap[n];
                    imin[v] = IMAX;
                    jmin[v] = IMAX;
                    imax[v] = IMIN;
                    jmax[v] = IMIN;
                    let c0 = cm.cfirst[v] as usize;
                    for y in c0..c0 + cm.cnum[v] as usize {
                        if imin[y] != -1 {
                            imin[v] = imin[v].min(imin[y]);
                            imax[v] = imax[v].max(imax[y]);
                        }
                        if jmin[y] != -1 {
                            jmin[v] = jmin[v].min(jmin[y]);
                            jmax[v] = jmax[v].max(jmax[y]);
                        }
                    }
                    if imin[v] == IMAX {
                        imin[v] = -1;
                        imax[v] = -2;
                    }
                    if jmin[v] == IMAX {
                        jmin[v] = -1;
                        jmax[v] = -2;
                    }
                    if cm.ndtype[n] == nd::BEGR {
                        let v = v + 1;
                        let lp = ri(lpos);
                        imin[v] = r.inn[lp - 1];
                        imax[v] = r.ix[lp - 1];
                        if imin[v - 1] != -1 && imin[v] != -1 {
                            imin[v - 1] = imin[v - 1].min(imin[v]);
                            jmin[v] = if jmin[v - 1] == -1 {
                                -1
                            } else {
                                jmin[v - 1].max(i0)
                            };
                            jmax[v] = jmax[v - 1];
                        } else {
                            imin[v] = -1;
                            jmin[v] = -1;
                            imax[v] = -2;
                            jmax[v] = -2;
                        }
                        lpos = lpos_pda.pop().expect("lpos stack");
                    } else {
                        lpos_pda.push(lpos);
                        lpos = rpos + 1;
                    }
                }
                nd::END => {
                    let v = cm.nodemap[n];
                    let lp = ri(lpos);
                    imin[v] = r.nn_i[lp];
                    imax[v] = if r.nx_i[lp] == -2 {
                        r.nx_i[lp]
                    } else {
                        (r.nx_i[lp] + 1).min(j0 + 1)
                    };
                    if r.inn[lp] != -1 {
                        imin[v] = imin[v].min((r.inn[lp] - 1).max(i0));
                        imax[v] = imax[v].max((r.ix[lp] - 1).max(i0));
                    }
                    rpos = lpos;
                    if imin[v] != -1 {
                        jmin[v] = imin[v] - 1;
                        jmax[v] = imax[v] - 1;
                    }
                }
                nd::ROOT => {
                    assert!(lpos == 1 && rpos == hm as i32);
                    let v = cm.nodemap[n];
                    imin[v] = r.nn_i[1];
                    imax[v] = r.nx_i[1];
                    jmin[v] = r.nn_j[hm];
                    jmax[v] = r.nx_j[hm];
                    let v = v + 1;
                    imin[v] = r.inn[0];
                    imax[v] = r.ix[0];
                    jmin[v] = if r.nn_j[hm] == -1 {
                        -1
                    } else {
                        r.nn_j[hm].max(i0)
                    };
                    jmax[v] = r.nx_j[hm];
                    if r.inn[hm] != -1 {
                        jmin[v] = jmin[v].min(r.inn[hm]);
                        jmax[v] = jmax[v].min(r.ix[hm]);
                    }
                    let v = v + 1;
                    if r.inn[hm] != -1 {
                        imin[v] = r.nn_i[1];
                        imax[v] = r.nx_i[1];
                        if imin[v - 1] != -1 {
                            imin[v] = imin[v].min(imin[v - 1] + 1);
                            imax[v] = imax[v].max(imax[v - 1] + 1);
                        }
                        jmin[v] = r.inn[hm];
                        jmax[v] = r.ix[hm];
                    }
                }
                _ => {}
            }
        } else {
            match cm.ndtype[n] {
                nd::MATP => {
                    lpos = map.nd2lpos[n];
                    let v = cm.nodemap[n];
                    let lp = ri(lpos);
                    imin[v] = r.mn[lp];
                    imax[v] = r.mx[lp];
                    imin[v + 1] = r.mn[lp];
                    imax[v + 1] = r.mx[lp];
                    let dn = if r.dn[lp] == -1 { -1 } else { r.dn[lp] + 1 };
                    let dx = if r.dx[lp] == -2 { -2 } else { r.dx[lp] + 1 };
                    imin[v + 2] = dn;
                    imax[v + 2] = dx;
                    imin[v + 3] = dn;
                    imax[v + 3] = dx;
                    imin[v + 4] = r.inn[lp];
                    imax[v + 4] = r.ix[lp];
                }
                nd::MATL => {
                    lpos = map.nd2lpos[n];
                    let v = cm.nodemap[n];
                    let lp = ri(lpos);
                    imin[v] = r.mn[lp];
                    imax[v] = r.mx[lp];
                    imin[v + 1] = if r.dn[lp] == -1 { -1 } else { r.dn[lp] + 1 };
                    imax[v + 1] = if r.dx[lp] == -2 { -2 } else { r.dx[lp] + 1 };
                    imin[v + 2] = r.inn[lp];
                    imax[v + 2] = r.ix[lp];
                }
                _ => {}
            }
            if cm.ndtype[n] == nd::BIF {
                let v = cm.nodemap[n];
                nd_pda.extend([1, n, 0, cm.ndidx[cm.cnum[v] as usize]]);
                nd_pda.extend([0, cm.ndidx[cm.cfirst[v] as usize]]);
            } else {
                nd_pda.extend([1, n]);
                if cm.ndtype[n] != nd::END {
                    nd_pda.extend([0, n + 1]);
                }
            }
        }
    }
    if do_trunc {
        for v in 0..m {
            if lvalid[v] || tvalid[v] {
                jmin[v] = if jmin[v] == -1 {
                    b.lmarg_jmin
                } else {
                    jmin[v].min(b.lmarg_jmin)
                };
                jmax[v] = if jmax[v] == -2 {
                    b.lmarg_jmax
                } else {
                    jmax[v].max(b.lmarg_jmax)
                };
            }
            if rvalid[v] || tvalid[v] {
                imin[v] = if imin[v] == -1 {
                    b.rmarg_imin
                } else {
                    imin[v].min(b.rmarg_imin)
                };
                imax[v] = if imax[v] == -2 {
                    b.rmarg_imax
                } else {
                    imax[v].max(b.rmarg_imax)
                };
            }
        }
    }
    if !doing_search {
        imin[0] = i0;
        if imin[1] != -1 {
            imin[1] = i0;
        }
        jmax[0] = j0;
        if jmin[1] != -1 {
            jmax[1] = j0;
        }
        if jmin[2] != -1 {
            jmax[2] = j0;
        }
    }
    for v in 0..m {
        if imin[v] == -1 || jmin[v] == -1 {
            imin[v] = -1;
            jmin[v] = -1;
            imax[v] = -2;
            jmax[v] = -2;
        }
        if detached(cm, v) {
            imin[v] = -1;
            jmin[v] = -1;
            imax[v] = -2;
            jmax[v] = -2;
        }
        if do_trunc {
            continue;
        }
        if cm.sttype[v] == st::MP {
            if jmax[v] == i0 {
                imin[v] = -1;
                jmin[v] = -1;
                imax[v] = -2;
                jmax[v] = -2;
            } else if jmin[v] == i0 {
                jmin[v] += 1;
            }
        }
        if state_left_delta(cm.sttype[v]) == 1 && imin[v] != -1 {
            if jmax[v] == i0 - 1 {
                imin[v] = -1;
                jmin[v] = -1;
                imax[v] = -2;
                jmax[v] = -2;
            } else if jmin[v] == i0 - 1 {
                jmin[v] = i0;
            }
        }
    }
    if hmm_is_localized && local_cm {
        if do_trunc {
            jvalid[0] = true;
        }
        if imin[0] == -1 {
            imin[0] = i0;
            imax[0] = i0;
            jmin[0] = j0;
            jmax[0] = j0;
        }
        assert!(cm.nodes != 3, "cp9_HMM2ijBands(): local CM with 3 nodes");
        let mut n = 1;
        if i0 == j0 {
            while n < cm.nodes && cm.ndtype[n] == nd::MATP {
                n += 1;
            }
            assert!(cm.ndtype[n] != nd::END);
        }
        if cm.ndtype[n] == nd::BIF {
            let v = cm.nodemap[n];
            let w = cm.cfirst[v] as usize;
            let y = cm.cnum[v] as usize;
            if do_trunc {
                jvalid[v] = true;
                jvalid[w] = true;
                jvalid[y] = true;
            }
            if imin[v] != -1 && imin[w] != -1 && imin[y] != -1 {
                if !doing_search {
                    imin[v] = imin[v].min(i0);
                    imax[v] = imax[v].max(i0);
                    jmin[v] = jmin[v].min(j0);
                    jmax[v] = jmax[v].max(j0);
                    imin[w] = imin[v];
                    imax[w] = imax[v];
                    jmax[w] = jmax[w].max(j0.min(imax[w]));
                    jmin[y] = jmin[v];
                    jmax[y] = jmax[v];
                    imin[y] = imin[y].min(i0.max(jmin[y]));
                    imin[y] = imin[y].min(i0.max(jmax[w] + 1));
                    imax[y] = imin[y].max(imax[y]);
                } else {
                    imin[y] = imin[y].min(i0.max(jmax[w] + 1));
                    imax[y] = imin[y].max(imax[y]);
                }
            } else if !doing_search {
                imin[v] = i0;
                imax[v] = i0;
                jmin[v] = j0;
                jmax[v] = j0;
                imin[w] = i0;
                imax[w] = i0;
                jmin[w] = j0 - 1;
                jmax[w] = j0 - 1;
                imin[y] = j0;
                imax[y] = j0;
                jmin[y] = j0;
                jmax[y] = j0;
            } else {
                imin[v] = imin[0];
                imax[v] = imin[0];
                jmin[v] = jmax[0];
                jmax[v] = jmax[0];
                imin[w] = imin[0];
                imax[w] = imin[0];
                jmin[w] = jmax[0] - 1;
                jmax[w] = jmax[0] - 1;
                imin[y] = jmax[0];
                imax[y] = jmax[0];
                jmin[y] = jmax[0];
                jmax[y] = jmax[0];
            }
        } else {
            assert!(matches!(cm.ndtype[n], nd::MATL | nd::MATP | nd::MATR));
            let v = cm.nodemap[n];
            if do_trunc {
                jvalid[v] = true;
            }
            if !doing_search {
                if imin[v] == -1 {
                    imin[v] = i0;
                    imax[v] = i0;
                    jmin[v] = j0;
                    jmax[v] = j0;
                } else {
                    imin[v] = imin[v].min(i0);
                    imax[v] = imax[v].max(i0);
                    jmin[v] = jmin[v].min(j0);
                    jmax[v] = jmax[v].max(j0);
                }
            } else if imin[v] == -1 {
                imin[v] = imin[0];
                imax[v] = imax[0];
                jmin[v] = jmin[0];
                jmax[v] = jmax[0];
            } else {
                imin[0] = imin[0].min(imin[v]);
                imax[0] = imax[0].max(imax[v]);
                jmin[0] = jmin[0].min(jmin[v]);
                jmax[0] = jmax[0].max(jmax[v]);
            }
        }
    }
}

/// `Score2Prob(sc, 1.)`.
fn score2prob(sc: i32) -> f32 {
    if sc == NEG_INFTY {
        0.0
    } else {
        (1.0f64 * sre_exp2((sc as f32) as f64 / 1000.0)) as f32
    }
}

/// `cp9_PredictStartAndEndPositions()`: from the posteriors `pmx` (rows 0..=L of `i0..=j0`),
/// the first and last HMM nodes whose occupancy exceeds `thresh1` and `thresh2`, and from
/// their bands the i band of right and j band of left marginal alignments.
fn predict_start_end(pmx: &Cp9Mx, b: &mut Bands, i0: i32, j0: i32) {
    let hm = b.hmm_m as i32;
    let l = (j0 - i0 + 1) as usize;
    let w = pmx.m + 1;
    let unreachable =
        |b: &Bands, k: usize| b.pn_min_m[k] == -1 && b.pn_min_i[k] == -1 && b.pn_min_d[k] == -1;
    let occ = |k: usize| -> f32 {
        let mut iocc = NEG_INFTY;
        for i in 0..=l {
            iocc = il(iocc, il(pmx.mmx[i * w + k], pmx.dmx[i * w + k]));
        }
        score2prob(iocc)
    };
    let mut k = 1i32;
    b.sp1 = -1;
    b.sp2 = -1;
    while k <= hm && (b.sp1 == -1 || b.sp2 == -1) {
        if !unreachable(b, k as usize) {
            let pocc = occ(k as usize);
            if b.sp1 == -1 && pocc > b.thresh1 {
                b.sp1 = k;
            }
            if b.sp2 == -1 && pocc > b.thresh2 {
                b.sp2 = k;
            }
        }
        k += 1;
    }
    if k == hm + 1 {
        if b.sp1 == -1 {
            b.sp1 = hm + 1;
        }
        if b.sp2 == -1 {
            b.sp2 = hm + 1;
        }
    }
    if b.sp1 == hm + 1 && b.sp2 == hm + 1 {
        b.ep1 = 0;
        b.ep2 = 0;
    } else {
        b.ep1 = -1;
        b.ep2 = -1;
        k = hm;
        while k >= 1 && (b.ep1 == -1 || b.ep2 == -1) {
            if !unreachable(b, k as usize) {
                let pocc = occ(k as usize);
                if b.ep1 == -1 && pocc > b.thresh1 {
                    b.ep1 = k;
                }
                if b.ep2 == -1 && pocc > b.thresh2 {
                    b.ep2 = k;
                }
            }
            k -= 1;
        }
        if k == 0 {
            if b.ep1 == -1 {
                b.ep1 = 0;
            }
            if b.ep2 == -1 {
                b.ep2 = 0;
            }
        }
    }
    let (sp1, sp2, ep1, ep2) = (b.sp1, b.sp2, b.ep1, b.ep2);
    // the HMM bands of node k that are set (>= 0); deletes are off by one in j
    let bands_of = |b: &Bands, k: i32, max: bool, del_off: i32| -> [Option<i32>; 3] {
        let k = k as usize;
        let (m, i, d) = if max {
            (b.pn_max_m[k], b.pn_max_i[k], b.pn_max_d[k])
        } else {
            (b.pn_min_m[k], b.pn_min_i[k], b.pn_min_d[k])
        };
        [
            (m >= 0).then_some(m),
            (i >= 0).then_some(i),
            (d >= 0).then_some(d - del_off),
        ]
    };
    if sp1 == hm + 1 {
        b.rmarg_imin = i0;
    } else {
        let mut x = IMAX;
        for kk in [sp1, sp2] {
            if kk != hm + 1 {
                for v in bands_of(b, kk, false, 0).into_iter().flatten() {
                    x = x.min(v);
                }
            }
        }
        if x == IMAX || sp1 == hm + 1 || sp2 == hm + 1 {
            x = i0;
        }
        b.rmarg_imin = x.max(i0).min(j0 + 1);
    }
    if sp1 == hm + 1 {
        b.rmarg_imax = j0;
    } else {
        let mut x = IMIN;
        for kk in [sp1, sp2] {
            if kk != hm + 1 {
                for v in bands_of(b, kk, true, 0).into_iter().flatten() {
                    x = x.max(v);
                }
            }
        }
        if x == IMIN || sp1 == hm + 1 || sp2 == hm + 1 {
            x = j0 + 1;
        }
        b.rmarg_imax = x.max(i0).min(j0 + 1);
    }
    if ep1 == 0 {
        b.lmarg_jmin = i0 - 1;
    } else {
        let mut x = IMAX;
        for kk in [ep1, ep2] {
            if kk != 0 {
                for v in bands_of(b, kk, false, 1).into_iter().flatten() {
                    x = x.min(v);
                }
            }
        }
        if x == IMAX || ep1 == 0 || ep2 == 0 {
            x = i0 - 1;
        }
        b.lmarg_jmin = x.max(i0 - 1).min(j0);
    }
    if ep1 == 0 {
        b.lmarg_jmax = j0;
    } else {
        let mut x = IMIN;
        for kk in [ep1, ep2] {
            if kk != 0 {
                for v in bands_of(b, kk, true, 1).into_iter().flatten() {
                    x = x.max(v);
                }
            }
        }
        if x == IMIN || ep1 == 0 || ep2 == 0 {
            x = j0;
        }
        b.lmarg_jmax = x.max(i0 - 1).min(j0);
    }
}

/// `cp9_MarginalCandidatesFromStartEndPositions()`: for each state, whether joint (J), left
/// (L), right (R) and terminal (T) marginal alignments through it are possible in pass `p`.
fn marginal_candidates(cm: &Cm, emap: &EmitMap, b: &mut Bands, p: usize, local_end: bool) {
    let (allow_l, allow_r, allow_t) = fill_from_pass(p).expect("truncated pass");
    for v in 0..b.cm_m {
        let n = cm.ndidx[v];
        let t = cm.ndtype[n];
        let lpos = if matches!(t, nd::MATP | nd::MATL) {
            emap.lpos[n]
        } else {
            emap.lpos[n] + 1
        };
        let rpos = if matches!(t, nd::MATP | nd::MATR) {
            emap.rpos[n]
        } else {
            emap.rpos[n] - 1
        };
        b.jvalid[v] = lpos >= b.sp1 && rpos <= b.ep1;
        b.lvalid[v] = allow_l && (lpos >= b.sp1 && lpos <= b.ep1) && rpos > b.ep2;
        b.rvalid[v] = allow_r && (rpos <= b.ep1 && rpos >= b.sp1) && lpos < b.sp2;
        b.tvalid[v] = cm.sttype[v] == st::B && allow_t && lpos < b.sp2 && rpos > b.ep2;
    }
    let mut v = 0;
    while v < b.cm_m {
        let (j, l, r, t) = (b.jvalid[v], b.lvalid[v], b.rvalid[v], b.tvalid[v]);
        match cm.sttype[v] {
            st::B => {
                b.jvalid[0] |= j;
                b.lvalid[0] |= l;
                b.rvalid[0] |= r;
                b.tvalid[0] |= t;
            }
            st::MP => {
                b.jvalid[0] |= j;
                b.lvalid[0] |= l;
                b.rvalid[0] |= r;
            }
            st::ML | st::IL => {
                b.jvalid[0] |= j;
                b.lvalid[0] |= l;
            }
            st::MR | st::IR => {
                b.jvalid[0] |= j;
                b.rvalid[0] |= r;
            }
            _ => {}
        }
        if b.jvalid[0] && b.lvalid[0] && b.rvalid[0] && b.tvalid[0] {
            v = b.cm_m;
        }
        v += 1;
    }
    if local_end {
        let m = cm.m;
        b.jvalid[m] = true;
        b.lvalid[m] = true;
        b.rvalid[m] = true;
    }
}

/// Work space for computing bands: the CP9 Forward and Backward matrices.
#[derive(Clone, Debug, Default)]
pub struct BandWork {
    pub fmx: Cp9Mx,
    pub bmx: Cp9Mx,
    /// The model's emit map, for truncated passes.
    pub emap: Option<EmitMap>,
}

/// `cp9_Seq2Bands()` for pipeline pass `p` at tail loss `tau`, for residues `i0..=j0` of
/// `dsq` (1-based), with `h` the CP9 of the pass (`cm->cp9` for the standard pass, else
/// `Rcp9` for 5' truncation, `Lcp9` for 3', `Tcp9` for both). `doing_search`: scanning
/// Forward/Backward (bands for a search), else bands for aligning the whole subsequence; a
/// truncated pass that forces the first (final) residue into hits does not scan Forward
/// (Backward).
pub fn seq2bands(
    c: &Configured,
    h: &Cp9,
    dsq: &[u8],
    i0: usize,
    j0: usize,
    tau: f64,
    doing_search: bool,
    p: usize,
    b: &mut Bands,
    work: &mut BandWork,
) {
    assert!(i0 <= j0 && i0 >= 1);
    assert!(tau <= 0.5);
    let do_trunc = allows_truncation(p);
    let (do_fwd_scan, do_bck_scan) = if doing_search {
        (!enforces_first_res(p), !enforces_final_res(p))
    } else {
        (false, false)
    };
    forward(h, dsq, i0, j0, do_fwd_scan, &mut work.fmx);
    backward(h, dsq, i0, j0, do_bck_scan, &mut work.bmx);
    fb2hmmbands(
        h,
        dsq,
        &work.fmx,
        &mut work.bmx,
        b,
        i0,
        j0,
        1.0 - tau,
        do_fwd_scan,
    );
    if do_trunc {
        predict_start_end(&work.bmx, b, i0 as i32, j0 as i32);
        let emap = work.emap.get_or_insert_with(|| emit_map(&c.cm));
        marginal_candidates(&c.cm, emap, b, p, c.local());
    } else {
        b.jvalid.fill(true);
        b.lvalid.fill(false);
        b.rvalid.fill(false);
        b.tvalid.fill(false);
    }
    hmm2ij(
        &c.cm,
        c.local(),
        h,
        &h.map,
        b,
        i0 as i32,
        j0 as i32,
        doing_search,
        do_trunc,
    );
    b.ij2d(&c.cm.sttype, do_trunc);
    b.tau = tau;
}

/// Why bands could not be computed for an envelope.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TooBig {
    /// Size in Mb of the banded matrix at the largest tau tried.
    pub mb: f32,
}

/// `cp9_IterateSeq2Bands()` for a search (standard pass): bands at `tau`, doubled up to
/// `maxtau` until the HMM banded matrix needs less than `size_limit` Mb. Returns the size
/// (Mb) of the matrix the bands need, or `Err` if it never fit (`eslERANGE`).
pub fn iterate_seq2bands(
    c: &Configured,
    h: &Cp9,
    dsq: &[u8],
    i0: usize,
    j0: usize,
    tau: f64,
    maxtau: f64,
    size_limit: f32,
    do_iterate: bool,
    b: &mut Bands,
    work: &mut BandWork,
) -> Result<f32, TooBig> {
    iterate_seq2bands_pass(
        c,
        h,
        dsq,
        i0,
        j0,
        pass::STD_ANY,
        tau,
        maxtau,
        size_limit,
        do_iterate,
        b,
        work,
    )
}

/// [`iterate_seq2bands`] for pipeline pass `p` with `h` its CP9 (see [`seq2bands`]). In a
/// truncated pass the occupancy thresholds are loosened along with tau (`thresh1` up by
/// 0.02 to 0.5, `thresh2` down by 0.01 to 0.75), from their defaults: `pli_dispatch_cm_search()`
/// restores them after every envelope.
pub fn iterate_seq2bands_pass(
    c: &Configured,
    h: &Cp9,
    dsq: &[u8],
    i0: usize,
    j0: usize,
    p: usize,
    tau: f64,
    maxtau: f64,
    size_limit: f32,
    do_iterate: bool,
    b: &mut Bands,
    work: &mut BandWork,
) -> Result<f32, TooBig> {
    let do_trunc = allows_truncation(p);
    let mut tau = tau;
    let mut tau_at_limit = false;
    let mut thresh1_at_limit = !do_trunc;
    let mut thresh2_at_limit = !do_trunc;
    b.thresh1 = THRESH1;
    b.thresh2 = THRESH2;
    let mb = loop {
        seq2bands(c, h, dsq, i0, j0, tau, true, p, b, work);
        let mb = if do_trunc {
            b.tr_hb_mx_size(j0 + 1 - i0, c.local())
        } else {
            b.hb_mx_size(j0 + 1 - i0, c.local()).1
        };
        if mb < size_limit || !do_iterate {
            break mb;
        }
        if tau_at_limit && thresh1_at_limit && thresh2_at_limit {
            break mb;
        }
        if !tau_at_limit {
            tau *= 2.0;
            if tau >= maxtau {
                tau = maxtau;
                tau_at_limit = true;
            }
        }
        if !thresh1_at_limit {
            b.thresh1 = (b.thresh1 as f64 + 0.02) as f32;
            if b.thresh1 as f64 >= 0.50 {
                b.thresh1 = 0.50;
                thresh1_at_limit = true;
            }
        }
        if !thresh2_at_limit {
            b.thresh2 = (b.thresh2 as f64 - 0.01) as f32;
            if b.thresh2 as f64 <= 0.75 {
                b.thresh2 = 0.75;
                thresh2_at_limit = true;
            }
        }
    };
    if mb > size_limit {
        Err(TooBig { mb })
    } else {
        Ok(mb)
    }
}

/// `pli_mxsize_limit_from_W()`: the HMM banded matrix size limit (Mb) for a model of
/// window length `w`.
pub fn mxsize_limit_from_w(w: usize) -> f32 {
    let mut mx = w as f32 - 1000.0;
    mx /= 3000.0 - 1000.0;
    mx *= 1024.0 - 256.0;
    mx += 256.0;
    mx = mx.min(1024.0);
    mx.max(256.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mxsize_limit_matches_infernal_range() {
        assert_eq!(mxsize_limit_from_w(100), 256.0);
        assert_eq!(mxsize_limit_from_w(1000), 256.0);
        assert_eq!(mxsize_limit_from_w(3000), 1024.0);
        assert_eq!(mxsize_limit_from_w(9000), 1024.0);
    }
}
