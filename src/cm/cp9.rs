//! The CM plan 9 HMM (CP9) that Infernal derives from a covariance model to compute HMM bands:
//! `build_cp9_hmm()` and its helpers (`cp9_modelmaker.c`), `CPlan9Renormalize()` and
//! `CP9Logoddsify()` (`cp9.c`), and the local configuration `cm_Configure()` applies to it
//! (`cp9_sw_config()`, `cp9_EL_local_ends_config()`, `cp9_renormalize_exits()` in
//! `cm_modelconfig.c`).
//!
//! The HMM is built from the model as read, before it is localised, and every value is computed
//! with Infernal's mix of float and double arithmetic so the scores are bit-identical
//! (`dev/ref/cmref_hb.c` dumps Infernal's for comparison).

// public for dev/cmdump_hb_fmt.rs (tests/cm_hb_ref.rs, examples/cmdump_hb.rs), not API
#![doc(hidden)]
#![allow(clippy::needless_range_loop)]

use super::config::{Configured, KP, prob2score, sre_exp2};
use super::file::{fnorm, fsum};
use super::{Cm, NEG_INFTY, nd, sid, st};

const K: usize = 4;

/// CP9 transition indices (`CTMM` ...): out of match 0..4, insert 4..7, delete 7..10.
pub mod ct {
    pub const MM: usize = 0;
    pub const MI: usize = 1;
    pub const MD: usize = 2;
    pub const MEL: usize = 3;
    pub const IM: usize = 4;
    pub const II: usize = 5;
    pub const ID: usize = 6;
    pub const DM: usize = 7;
    pub const DI: usize = 8;
    pub const DD: usize = 9;
}

/// Indices of the transition scores in the order the DP reads them (`cp9O_*`).
pub mod o {
    pub const MM: usize = 0;
    pub const IM: usize = 1;
    pub const DM: usize = 2;
    pub const BM: usize = 3;
    pub const MI: usize = 4;
    pub const II: usize = 5;
    pub const DI: usize = 6;
    pub const MD: usize = 7;
    pub const ID: usize = 8;
    pub const DD: usize = 9;
    pub const ME: usize = 10;
    pub const MEL: usize = 11;
    pub const NTRANS: usize = 12;
}

/// Consensus positions of each node (`CMEmitMap_t`, `CreateEmitMap()` in display.c).
#[derive(Clone, Debug)]
pub struct EmitMap {
    pub lpos: Vec<i32>,
    pub rpos: Vec<i32>,
    pub epos: Vec<i32>,
    pub clen: i32,
}

/// `CreateEmitMap()`.
pub fn emit_map(cm: &Cm) -> EmitMap {
    let n = cm.nodes;
    let mut lpos = vec![-1i32; n];
    let mut rpos = vec![-1i32; n];
    let mut epos = vec![-1i32; n];
    let mut cpos = 0i32;
    let mut pda: Vec<usize> = vec![0, 0];
    while let Some(nd) = pda.pop() {
        let on_right = pda.pop().unwrap();
        let t = cm.ndtype[nd];
        if on_right == 1 {
            rpos[nd] = cpos + 1;
            if t == nd::MATP || t == nd::MATR {
                cpos += 1;
            }
        } else {
            if t == nd::MATP || t == nd::MATL {
                cpos += 1;
            }
            lpos[nd] = cpos;
            if t == nd::BIF {
                let v = cm.nodemap[nd];
                pda.extend([1, nd, 0, cm.ndidx[cm.cnum[v] as usize]]);
                pda.extend([0, cm.ndidx[cm.cfirst[v] as usize]]);
            } else {
                pda.extend([1, nd]);
                if t != nd::END {
                    pda.extend([0, nd + 1]);
                }
            }
        }
    }
    for nd in (0..n).rev() {
        if cm.ndtype[nd] == nd::END {
            cpos = lpos[nd];
        } else if cm.ndtype[nd] == nd::BIF {
            cpos = epos[cm.ndidx[cm.cnum[cm.nodemap[nd]] as usize]];
        }
        epos[nd] = cpos;
    }
    EmitMap {
        clen: rpos[0] - 1,
        lpos,
        rpos,
        epos,
    }
}

/// The map between CM states and CP9 states (`CP9Map_t`). HMM state types: 0 match, 1 insert,
/// 2 delete; -1 means none.
#[derive(Clone, Debug)]
pub struct Cp9Map {
    pub hmm_m: usize,
    pub nd2lpos: Vec<i32>,
    pub nd2rpos: Vec<i32>,
    pub pos2nd: Vec<i32>,
    /// `hns2cs[k][ks]`: the (up to two) CM states that map to HMM node k, state ks.
    pub hns2cs: Vec<[[i32; 2]; 3]>,
    /// `cs2hn[v]`, `cs2hs[v]`: the (up to two) HMM nodes and states CM state v maps to.
    pub cs2hn: Vec<[i32; 2]>,
    pub cs2hs: Vec<[i32; 2]>,
}

impl Cp9Map {
    /// `AllocCP9Map()` and `CP9_map_cm2hmm()`.
    fn new(cm: &Cm, emap: &EmitMap) -> Cp9Map {
        let mut hmm_m = 0;
        for v in 0..cm.m {
            match cm.stid[v] {
                sid::MATP_MP => hmm_m += 2,
                sid::MATL_ML | sid::MATR_MR => hmm_m += 1,
                _ => {}
            }
        }
        let mut map = Cp9Map {
            hmm_m,
            nd2lpos: vec![-1; cm.nodes],
            nd2rpos: vec![-1; cm.nodes],
            pos2nd: vec![-1; hmm_m + 1],
            hns2cs: vec![[[-1; 2]; 3]; hmm_m + 1],
            cs2hn: vec![[-1; 2]; cm.m + 1],
            cs2hs: vec![[-1; 2]; cm.m + 1],
        };
        for n in 0..cm.nodes {
            let t = cm.ndtype[n];
            if t == nd::MATP || t == nd::MATL {
                map.nd2lpos[n] = emap.lpos[n];
                map.pos2nd[emap.lpos[n] as usize] = n as i32;
            }
            if t == nd::MATP || t == nd::MATR {
                map.nd2rpos[n] = emap.rpos[n];
                map.pos2nd[emap.rpos[n] as usize] = n as i32;
            }
        }
        map.helper(cm, 0, 0, 0);
        map.helper(cm, 0, 1, 1);
        let mm = hmm_m;
        for k in 1..=mm {
            let n = map.pos2nd[k] as usize;
            let is_left = map.nd2lpos[n] == k as i32;
            let is_right = !is_left && map.nd2rpos[n] == k as i32;
            let nm = cm.nodemap[n];
            // the insert state that HMM node k's insert maps to, when k's column is a right one
            let right_insert = |map: &mut Cp9Map, k: usize| {
                if k != mm {
                    let nn = map.pos2nd[k + 1] as usize;
                    if map.nd2lpos[nn] == (k + 1) as i32 {
                        let mut n_begr = nn as i64;
                        while n_begr >= 0 && cm.ndtype[n_begr as usize] != nd::BEGR {
                            n_begr -= 1;
                        }
                        assert!(n_begr >= 0, "CP9 map: no BEGR node before node {nn}");
                        map.helper(cm, k, 1, cm.nodemap[n_begr as usize] + 1); // BEGR_IL
                    } else if map.nd2rpos[nn] == (k + 1) as i32 {
                        if cm.ndtype[nn] == nd::MATP {
                            map.helper(cm, k, 1, cm.nodemap[nn] + 5); // MATP_IR
                        } else if cm.ndtype[nn] == nd::MATR {
                            map.helper(cm, k, 1, cm.nodemap[nn] + 2); // MATR_IR
                        }
                    }
                } else {
                    map.helper(cm, k, 1, 2); // ROOT_IR
                }
            };
            match cm.ndtype[n] {
                nd::MATP => {
                    if is_left {
                        map.helper(cm, k, 0, nm); // MP
                        map.helper(cm, k, 0, nm + 1); // ML
                        map.helper(cm, k, 1, nm + 4); // IL
                        map.helper(cm, k, 2, nm + 2); // MR
                        map.helper(cm, k, 2, nm + 3); // D
                    } else if is_right {
                        map.helper(cm, k, 0, nm); // MP
                        map.helper(cm, k, 0, nm + 2); // MR
                        right_insert(&mut map, k);
                        let pk = map.pos2nd[k - 1] as usize;
                        if map.nd2lpos[pk] == (k - 1) as i32 {
                            map.helper(cm, k - 1, 1, nm + 5); // MATP_IR
                        }
                        map.helper(cm, k, 2, nm + 1); // ML
                        map.helper(cm, k, 2, nm + 3); // D
                    }
                }
                nd::MATL => {
                    map.helper(cm, k, 0, nm);
                    map.helper(cm, k, 1, nm + 2);
                    map.helper(cm, k, 2, nm + 1);
                    if k == mm {
                        map.helper(cm, k, 1, 2); // ROOT_IR
                    }
                }
                nd::MATR => {
                    map.helper(cm, k, 0, nm);
                    right_insert(&mut map, k);
                    map.helper(cm, k, 2, nm + 1);
                }
                t => panic!("CP9 map: consensus column {k} is in node {n} of type {t}"),
            }
        }
        map
    }

    /// `map_helper()`.
    fn helper(&mut self, cm: &Cm, k: usize, ks: usize, v: usize) {
        if ks == 1 && cm.sttype[v + 1] == st::E {
            return; // a detached insert
        }
        if self.cs2hn[v][0] == -1 {
            self.cs2hn[v][0] = k as i32;
            self.cs2hs[v][0] = ks as i32;
        } else if self.cs2hn[v][1] == -1 {
            self.cs2hn[v][1] = k as i32;
            self.cs2hs[v][1] = ks as i32;
        } else {
            panic!("CP9 map: CM state {v} maps to more than two HMM states");
        }
        let h = &mut self.hns2cs[k][ks];
        if h[0] == -1 {
            h[0] = v as i32;
        } else if h[1] == -1 {
            h[1] = v as i32;
        } else {
            panic!("CP9 map: HMM node {k} state {ks} has more than two CM states");
        }
    }
}

/// The probability of a local end (EL) used by `cp9_EL_local_ends_config()`: that of the
/// first state that can end locally.
fn to_el_prob(c: &Configured) -> f32 {
    let cm = &c.cm;
    for v in 0..cm.m {
        let n = cm.ndidx[v];
        if matches!(
            cm.ndtype[n],
            nd::MATP | nd::MATL | nd::MATR | nd::BEGL | nd::BEGR
        ) && cm.ndtype[n + 1] != nd::END
            && cm.nodemap[n] == v
        {
            return c.end[v];
        }
    }
    0.0
}

/// A CM plan 9 HMM (`CP9_t`) with its probabilities and scaled integer scores.
#[derive(Clone, Debug)]
pub struct Cp9 {
    /// Number of nodes (consensus columns).
    pub m: usize,
    /// `t[k]` for k in 0..=M, indexed by [`ct`].
    pub t: Vec<[f32; 10]>,
    pub mat: Vec<[f32; K]>,
    pub ins: Vec<[f32; K]>,
    pub begin: Vec<f32>,
    pub end: Vec<f32>,
    pub null: [f32; K],
    pub el_self: f32,
    pub has_el: Vec<bool>,
    /// `el_from_idx[k]`, k in 0..=M+1: the nodes whose EL state can be entered from match k.
    pub el_from_idx: Vec<Vec<usize>>,
    pub local_begin: bool,
    pub local_end: bool,
    /// EL local ends on (`CPLAN9_EL`).
    pub el: bool,
    /// `msc[k][x]`, `isc[k][x]`: match and insert emission scores of residue x.
    pub msc: Vec<[i32; KP]>,
    pub isc: Vec<[i32; KP]>,
    /// `otsc[k][o::*]`.
    pub otsc: Vec<[i32; o::NTRANS]>,
    pub el_selfsc: i32,
    pub map: Cp9Map,
}

/// Index of the transition from CM state `x` to its child `v` (`cm_CreateTransitionMap()`),
/// or None where Infernal's map has no entry (it then reads `t[x][-1]`, the last transition
/// of state x-1, as its arrays are contiguous).
fn tmap(cm: &Cm, x: usize, v: usize) -> Option<usize> {
    let is_insert = matches!(cm.sttype[v], st::IL | st::IR) as usize;
    let ndt = cm.ndtype[cm.ndidx[v] + is_insert];
    use nd::*;
    let ok = match cm.stid[x] {
        sid::BIF_B => matches!(ndt, BEGL | BEGR),
        sid::BEGL_S => matches!(ndt, BIF | MATP),
        sid::BEGR_S | sid::BEGR_IL => matches!(ndt, BIF | MATL | MATP),
        sid::ROOT_S | sid::ROOT_IL | sid::ROOT_IR => matches!(ndt, BIF | MATL | MATP | MATR),
        sid::MATR_D | sid::MATR_MR | sid::MATR_IR => matches!(ndt, BIF | MATP | MATR),
        sid::MATP_MP
        | sid::MATP_ML
        | sid::MATP_MR
        | sid::MATP_D
        | sid::MATP_IL
        | sid::MATP_IR
        | sid::MATL_ML
        | sid::MATL_D
        | sid::MATL_IL => matches!(ndt, BIF | END | MATL | MATP | MATR),
        _ => false,
    };
    if !ok {
        None
    } else if cm.sttype[x] == st::B {
        Some(0)
    } else {
        Some(v - cm.cfirst[x] as usize)
    }
}

fn trans(cm: &Cm, x: usize, v: usize) -> f32 {
    match tmap(cm, x, v) {
        Some(i) => cm.t[x][i],
        None => cm.t[x - 1][super::MAXCONNECT - 1],
    }
}

/// `cm_ExpectedStateOccupancy()` for a model as read (no local ends, no root transitions).
pub fn expected_occupancy(cm: &Cm) -> Vec<f64> {
    let mut psi = vec![0.0f64; cm.m];
    for v in 0..cm.m {
        let is_insert = matches!(cm.sttype[v], st::IL | st::IR);
        if cm.sttype[v] == st::S {
            psi[v] = 1.0;
            continue;
        }
        let final_y = is_insert as i32;
        let mut y = cm.pnum[v] - 1;
        while y >= final_y {
            let x = (cm.plast[v] - y) as usize;
            psi[v] += psi[x] * trans(cm, x, v) as f64;
            y -= 1;
        }
        if is_insert {
            let t0 = cm.t[v][0] as f64;
            psi[v] += psi[v] * (t0 / (1.0 - t0));
        }
    }
    psi
}

struct Builder<'a> {
    cm: &'a Cm,
    map: &'a Cp9Map,
    psi: &'a [f64],
}

impl Builder<'_> {
    fn is_insert(&self, v: usize) -> bool {
        matches!(self.cm.sttype[v], st::IL | st::IR)
    }

    /// `cm2hmm_emit_prob()`.
    fn emit_prob(&self, x: usize, i: usize, k: usize) -> f32 {
        let cm = self.cm;
        let is_left = self.map.nd2lpos[self.map.pos2nd[k] as usize] == k as i32;
        if cm.stid[x] != sid::MATP_MP {
            cm.e[x][i]
        } else {
            let mut p = 0.0f32;
            if is_left {
                for j in i * K..(i + 1) * K {
                    p += cm.e[x][j];
                }
            } else {
                let mut j = i;
                while j < K * K {
                    p += cm.e[x][j];
                    j += K;
                }
            }
            p
        }
    }

    /// `cm_sum_subpaths_cp9()`.
    fn sum_subpaths(&self, start: usize, end: usize, k: usize) -> f32 {
        let cm = self.cm;
        assert!(start <= end);
        if start == end {
            return if self.is_insert(start) {
                cm.t[start][0]
            } else {
                1.0
            };
        }
        let mut sub_psi = vec![0.0f64; end - start + 1];
        sub_psi[0] = 1.0;
        if !self.is_insert(start) && !self.is_insert(end) {
            let mut insert_to_start = 0.0f32;
            let h = self.map.hns2cs[k][1];
            assert!(h[0] != -1, "CP9 HMM node {k} has no insert state");
            if (h[0] as usize) < start {
                let a = h[0] as usize;
                insert_to_start = (self.psi[a] * self.sum_subpaths(a, start, k) as f64) as f32;
            }
            if h[1] != -1 && (h[1] as usize) < start {
                let a = h[1] as usize;
                insert_to_start = (insert_to_start as f64
                    + self.psi[a] * self.sum_subpaths(a, start, k) as f64)
                    as f32;
            }
            sub_psi[0] -= insert_to_start as f64 / self.psi[start];
        }
        for v in start + 1..=end {
            let vi = v - start;
            sub_psi[vi] = 0.0;
            let is_insert = self.is_insert(v);
            if cm.sttype[v] == st::S {
                sub_psi[vi] = sub_psi[vi - 1] * 1.0;
            }
            let c = self.map.cs2hn[v];
            if v != end && is_insert && (c[0] == k as i32 || c[1] == k as i32) {
                continue;
            }
            let mut y = cm.pnum[v] - 1;
            while y >= is_insert as i32 {
                let x = (cm.plast[v] - y) as usize;
                if x >= start {
                    sub_psi[vi] += sub_psi[x - start] * trans(cm, x, v) as f64;
                }
                y -= 1;
            }
            if v != end && is_insert {
                let t0 = cm.t[v][0];
                sub_psi[vi] += sub_psi[vi] * (t0 / (1.0f32 - t0)) as f64;
            }
        }
        sub_psi[end - start] as f32
    }

    /// `hmm_add_single_trans_cp9()`.
    fn add(&self, t: &mut [[f32; 10]], a: i32, b: i32, k: usize, idx: usize) {
        if a == -1 || b == -1 {
            return;
        }
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        let (lo, hi) = (lo as usize, hi as usize);
        t[k][idx] = (t[k][idx] as f64 + self.psi[lo] * self.sum_subpaths(lo, hi, k) as f64) as f32;
    }

    /// All four combinations of the CM states `ap` and `bp`, in Infernal's order.
    fn add4(&self, t: &mut [[f32; 10]], ap: [i32; 2], bp: [i32; 2], k: usize, idx: usize) {
        self.add(t, ap[0], bp[0], k, idx);
        self.add(t, ap[0], bp[1], k, idx);
        self.add(t, ap[1], bp[0], k, idx);
        self.add(t, ap[1], bp[1], k, idx);
    }
}

/// `esl_vec_FScale` with a scale computed in double.
fn fscale(v: &mut [f32], x: f64) {
    let x = x as f32;
    v.iter_mut().for_each(|a| *a *= x);
}

impl Cp9 {
    /// `build_cp9_hmm()`: the CP9 of a model as read (not localised), with probabilities only;
    /// [`Cp9::configure`] sets it up for search and computes its scores.
    pub fn build(cm: &Cm) -> Cp9 {
        let emap = emit_map(cm);
        let map = Cp9Map::new(cm, &emap);
        let m = map.hmm_m;
        let mut hmm = Cp9 {
            m,
            t: vec![[0.0; 10]; m + 1],
            mat: vec![[0.0; K]; m + 1],
            ins: vec![[0.0; K]; m + 1],
            begin: vec![0.0; m + 1],
            end: vec![0.0; m + 1],
            null: cm.null,
            el_self: 0.0,
            has_el: vec![false; m + 1],
            el_from_idx: vec![Vec::new(); m + 2],
            local_begin: false,
            local_end: false,
            el: false,
            msc: Vec::new(),
            isc: Vec::new(),
            otsc: Vec::new(),
            el_selfsc: 0,
            map: map.clone(),
        };
        // CPlan9InitEL
        hmm.el_self = sre_exp2(cm.el_selfsc as f64) as f32;
        for n in 0..cm.nodes {
            if matches!(
                cm.ndtype[n],
                nd::MATP | nd::MATL | nd::MATR | nd::BEGL | nd::BEGR
            ) && cm.ndtype[n + 1] != nd::END
            {
                hmm.el_from_idx[emap.rpos[n] as usize].push(emap.lpos[n] as usize);
                hmm.has_el[emap.lpos[n] as usize] = true;
            }
        }

        let psi = expected_occupancy(cm);
        let b = Builder {
            cm,
            map: &map,
            psi: &psi,
        };
        for i in 0..K {
            hmm.ins[0][i] = cm.e[1][i];
        }
        for k in 1..=m {
            for (ks, dst) in [(0usize, &mut hmm.mat[k]), (1, &mut hmm.ins[k])] {
                let ap = map.hns2cs[k][ks];
                for i in 0..K {
                    dst[i] = (dst[i] as f64
                        + psi[ap[0] as usize] * b.emit_prob(ap[0] as usize, i, k) as f64)
                        as f32;
                    if ap[1] != -1 {
                        dst[i] = (dst[i] as f64
                            + psi[ap[1] as usize] * b.emit_prob(ap[1] as usize, i, k) as f64)
                            as f32;
                    }
                }
            }
        }

        // cm2hmm_special_trans_cp9
        let h = |k: usize, ks: usize| map.hns2cs[k][ks];
        let t = &mut hmm.t;
        b.add4(t, h(0, 0), h(1, 0), 0, ct::MM);
        hmm.begin[1] = t[0][ct::MM];
        t[0][ct::MM] = 0.0;
        b.add4(t, h(0, 0), h(0, 1), 0, ct::MI);
        b.add4(t, h(0, 0), h(1, 2), 0, ct::MD);
        b.add4(t, h(0, 1), h(1, 0), 0, ct::IM);
        b.add4(t, h(0, 1), h(0, 1), 0, ct::II);
        b.add4(t, h(0, 1), h(1, 2), 0, ct::ID);
        t[0][ct::DM] = 0.0;
        t[0][ct::DI] = 0.0;
        t[0][ct::DD] = 0.0;
        let d = fsum(&hmm.begin[1..=m]) + t[0][ct::MI] + t[0][ct::MD];
        fscale(&mut hmm.begin[1..=m], 1.0 / d as f64);
        t[0][ct::MI] /= d;
        t[0][ct::MD] /= d;
        fnorm(&mut t[0][4..7]);

        let last = [(cm.m - 1) as i32, -1];
        b.add4(t, h(m, 0), last, m, ct::MM);
        hmm.end[m] = t[m][ct::MM];
        t[m][ct::MM] = 0.0;
        b.add4(t, h(m, 0), h(m, 1), m, ct::MI);
        t[m][ct::MD] = 0.0;
        b.add4(t, h(m, 1), last, m, ct::IM);
        b.add4(t, h(m, 1), h(m, 1), m, ct::II);
        t[m][ct::ID] = 0.0;
        b.add4(t, h(m, 2), last, m, ct::DM);
        b.add4(t, h(m, 2), h(m, 1), m, ct::DI);
        t[m][ct::DD] = 0.0;
        let d = fsum(&t[m][..4]) + hmm.end[m];
        fscale(&mut t[m][..4], 1.0 / d as f64);
        hmm.end[m] /= d;
        fnorm(&mut t[m][4..7]);
        fnorm(&mut t[m][7..10]);

        // cm2hmm_trans_probs_cp9
        for k in 1..m {
            b.add4(t, h(k, 0), h(k + 1, 0), k, ct::MM);
            b.add4(t, h(k, 0), h(k, 1), k, ct::MI);
            b.add4(t, h(k, 0), h(k + 1, 2), k, ct::MD);
            b.add4(t, h(k, 1), h(k + 1, 0), k, ct::IM);
            b.add4(t, h(k, 1), h(k, 1), k, ct::II);
            b.add4(t, h(k, 1), h(k + 1, 2), k, ct::ID);
            b.add4(t, h(k, 2), h(k + 1, 0), k, ct::DM);
            b.add4(t, h(k, 2), h(k, 1), k, ct::DI);
            b.add4(t, h(k, 2), h(k + 1, 2), k, ct::DD);
            let d = fsum(&t[k][..4]) + hmm.end[k];
            fscale(&mut t[k][..4], 1.0 / d as f64);
            hmm.end[k] /= d;
            fnorm(&mut t[k][4..7]);
            fnorm(&mut t[k][7..10]);
        }
        hmm.renormalize();
        hmm
    }

    /// `CPlan9Renormalize()`.
    fn renormalize(&mut self) {
        let m = self.m;
        self.mat[0] = [0.0; K];
        for k in 1..=m {
            fnorm(&mut self.mat[k]);
        }
        for k in 0..=m {
            fnorm(&mut self.ins[k]);
        }
        let t = &mut self.t;
        let d = fsum(&self.begin[1..=m]) + t[0][ct::MI] + t[0][ct::MD] + t[0][ct::MEL];
        fscale(&mut self.begin[1..=m], 1.0 / d as f64);
        t[0][ct::MI] /= d;
        t[0][ct::MD] /= d;
        t[0][ct::MEL] /= d;
        fnorm(&mut t[0][4..7]);
        t[0][7] = 0.0;
        t[0][8] = 0.0;
        t[0][9] = 0.0;
        for k in 1..=m {
            let d = fsum(&t[k][..4]) + self.end[k];
            fscale(&mut t[k][..4], 1.0 / d as f64);
            self.end[k] /= d;
            fnorm(&mut t[k][4..7]);
            fnorm(&mut t[k][7..10]);
        }
        fnorm(&mut self.null);
    }

    /// `cp9_sw_config(hmm, pentry, pexit, FALSE, ...)` and `cp9_renormalize_exits()`.
    fn sw_config(&mut self, pentry: f32, pexit: f32) {
        let m = self.m;
        let t0 = self.t[0][ct::MI] + self.t[0][ct::MD] + self.t[0][ct::MEL];
        self.begin[1] = ((1.0 - pentry as f64) * (1.0 - t0 as f64)) as f32;
        let b = ((pentry as f64 * (1.0 - t0 as f64)) / (m - 1) as f32 as f64) as f32;
        for k in 2..=m {
            self.begin[k] = b;
        }
        let basep = pexit / (m - 1) as f32;
        for k in 1..m {
            self.end[k] = (basep as f64 / (1.0 - (basep * (k - 1) as f32) as f64)) as f32;
        }
        // cp9_renormalize_exits
        for k in 1..m {
            let d = fsum(&self.t[k][..4]);
            fscale(&mut self.t[k][..4], (1.0 - self.end[k] as f64) / d as f64);
        }
        let d = self.t[m][ct::MI] + self.t[m][ct::MEL];
        if (d as f64).abs() >= 5e-9 {
            let x = (1.0 - self.end[m] as f64) / d as f64;
            self.t[m][ct::MI] = (self.t[m][ct::MI] as f64 * x) as f32;
            self.t[m][ct::MEL] = (self.t[m][ct::MEL] as f64 * x) as f32;
        }
        self.local_begin = true;
        self.local_end = true;
    }

    /// `cp9_EL_local_ends_config()` for a localised model whose local end probability is
    /// `to_el_prob`.
    fn el_config(&mut self, to_el_prob: f32) {
        self.t[0][ct::MEL] = 0.0;
        for k in 1..=self.m {
            if self.has_el[k] {
                self.t[k][ct::MEL] = to_el_prob;
                let norm = (1.0 - (self.t[k][ct::MEL] as f64 / (1.0 - self.end[k] as f64))) as f32;
                self.t[k][ct::MM] *= norm;
                self.t[k][ct::MI] *= norm;
                self.t[k][ct::MD] *= norm;
            }
        }
        self.el = true;
    }

    /// Configure the HMM as `cm_Configure()` does for `cmsearch`: in local mode local begins
    /// and ends (`cp9_sw_config(cp9, pbegin, pbegin)`) and EL local ends, then the scores
    /// (`CP9Logoddsify()`). `c` is the configured model built from the same model as `self`.
    pub fn configure(&mut self, c: &Configured) {
        if c.local() {
            let cm = &c.cm;
            self.sw_config(cm.pbegin, cm.pbegin);
            self.el_config(to_el_prob(c));
        }
        self.logoddsify();
    }

    /// The CP9 HMMs of the truncated passes, `[Lcp9, Rcp9, Tcp9]`, as `cm_Configure()` makes
    /// them with `CM_CONFIG_TRUNC`: copies of the global HMM of `raw` with begins into node 1
    /// and equiprobable ends (L, for 3' truncation), equiprobable begins and ends out of node
    /// M (R, 5' truncation) or both equiprobable (T), with EL local ends in local mode.
    pub fn truncated(raw: &Cm, c: &Configured) -> [Cp9; 3] {
        let base = Cp9::build(raw);
        let m = base.m as f32;
        let sw = ((m as f64 - 1.0) / m as f64) as f32;
        [(0.0, sw), (sw, 0.0), (sw, sw)].map(|(entry, exit)| {
            let mut h = base.clone();
            h.sw_config(entry, exit);
            if c.local() {
                h.el_config(to_el_prob(c));
            }
            h.logoddsify();
            h
        })
    }

    /// Build and configure the CP9 of `raw` (the model as read) for `c`, its configuration.
    pub fn for_model(raw: &Cm, c: &Configured) -> Cp9 {
        let mut h = Cp9::build(raw);
        h.configure(c);
        h
    }

    /// `CP9Logoddsify()`.
    fn logoddsify(&mut self) {
        let m = self.m;
        let null = self.null;
        let vec_sc = |p: &[f32; K]| -> [i32; KP] {
            let mut sc = [0i32; KP];
            sc[K] = NEG_INFTY;
            sc[KP - 1] = NEG_INFTY;
            sc[KP - 2] = NEG_INFTY;
            for x in 0..K {
                sc[x] = prob2score(p[x], null[x]);
            }
            for x in K + 1..=KP - 3 {
                sc[x] = super::config::iexpect(x as u8, &sc[..], &null);
            }
            sc
        };
        self.isc = (0..=m).map(|k| vec_sc(&self.ins[k])).collect();
        self.msc = (0..=m)
            .map(|k| {
                if k == 0 {
                    [0; KP]
                } else {
                    vec_sc(&self.mat[k])
                }
            })
            .collect();
        self.otsc = vec![[0; o::NTRANS]; m + 1];
        for k in 0..=m {
            let t = &self.t[k];
            let s = |i: usize| prob2score(t[i], 1.0);
            let ot = &mut self.otsc[k];
            ot[o::MM] = s(ct::MM);
            ot[o::MI] = s(ct::MI);
            ot[o::MD] = s(ct::MD);
            ot[o::MEL] = s(ct::MEL);
            ot[o::IM] = s(ct::IM);
            ot[o::II] = s(ct::II);
            ot[o::ID] = s(ct::ID);
            if k != 0 {
                ot[o::DM] = s(ct::DM);
                ot[o::DI] = s(ct::DI);
                ot[o::DD] = s(ct::DD);
                ot[o::BM] = prob2score(self.begin[k], 1.0);
                ot[o::ME] = prob2score(self.end[k], 1.0);
            } else {
                ot[o::DM] = NEG_INFTY;
                ot[o::DI] = NEG_INFTY;
                ot[o::DD] = NEG_INFTY;
                ot[o::BM] = NEG_INFTY;
                ot[o::ME] = NEG_INFTY;
            }
        }
        self.el_selfsc = prob2score(self.el_self, 1.0);
    }

    /// Transition score `s` (an [`o`] index) out of node k (`CP9TSC(s, k)`).
    #[inline(always)]
    pub fn tsc(&self, s: usize, k: usize) -> i32 {
        self.otsc[k][s]
    }
}
