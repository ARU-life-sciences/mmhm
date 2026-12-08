//! Forward and Backward on several problems at once (AVX2): the same model against several
//! sequences (or envelopes). A pair of problems shares each 256-bit register, problem A in the
//! low 128-bit half and B in the high half; each half does HMMER's 4-lane arithmetic in HMMER's
//! order ([`F8`]), the transitions are shared, and the special states stay scalar per problem,
//! so every matrix and score is bit for bit what the single kernels in
//! [`crate::dp::fwdback`] give.
//!
//! Much of a row's time goes to serial chains (the D->D passes): their latency, not the
//! instruction count, sets their speed. A pair carries two problems on one chain, and up to
//! [`PAIRS`] pairs run their chains side by side, which the CPU overlaps. Problems stream
//! through the slots: a batch is a queue, and a slot whose problem is done takes the next one,
//! so the slots stay busy whatever the lengths; at the end of a batch fewer pairs run, and the
//! very last problem alone on the 4-lane rows.

use crate::dp::f4::F4;
use crate::dp::f8::F8;
use crate::dp::fwdback::{
    BckJob, BckX, D_, FMatrix, FwdJob, FwdX, I_, M_, Xf, bck_begin, bck_end, bck_rescale, bck_row,
    bck_specials, fwd_begin, fwd_end, fwd_row, fwd_specials, odds, rows2, trans, xc,
};
use crate::oprofile::{OProfile, nqf, ots};

/// The most pairs run side by side.
pub(crate) const PAIRS: usize = 3;
const SLOTS: usize = 2 * PAIRS;

/// Two problems' vectors joined: `a` in the low half, `b` in the high.
#[inline(always)]
fn j(a: F4, b: F4) -> F8 {
    F8::join(a, b)
}

/// The transitions with each vector in both halves, so that products can take them straight
/// from memory.
fn trans8(tq: &[[F4; 7]], tdd: &[F4]) -> (Vec<[F8; 7]>, Vec<F8>) {
    let t8 = tq.iter().map(|t| t.map(|v| F8::both(&v))).collect();
    (t8, tdd.iter().map(F8::both).collect())
}

/// Stores a joined vector's halves.
#[inline(always)]
fn put(a: &mut F4, b: &mut F4, v: F8) {
    *a = v.lo();
    *b = v.hi();
}

// ---------------------------------------------------------------------------------------------
// Forward

/// One problem's view of a Forward row: the previous and current DP rows, the residue's odds,
/// its special transitions and states, and where the row's special cells go.
pub(crate) struct FRow<'a> {
    prev: &'a [[F4; 3]],
    cur: &'a mut [[F4; 3]],
    rv: &'a [F4],
    xf: &'a Xf,
    xmx: &'a mut [f32; 6],
    totscale: &'a mut f32,
    x: &'a mut FwdX,
}

/// Row `i` of `job`, whose specials are `x`.
#[inline(always)]
fn frow<'a>(
    om: &'a OProfile,
    nq: usize,
    job: &'a mut FwdJob,
    i: usize,
    x: &'a mut FwdX,
) -> FRow<'a> {
    let (pr, cr) = (job.mx.row(i - 1), job.mx.row(i));
    let FMatrix {
        dp, xmx, totscale, ..
    } = &mut *job.mx;
    let (prev, cur) = rows2(dp, nq, pr, cr);
    assert!(prev.len() == nq && cur.len() == nq);
    FRow {
        prev,
        cur,
        rv: odds(om, job.dsq[i - 1], nq),
        xf: &job.xf,
        xmx: &mut xmx[i],
        totscale,
        x,
    }
}

/// The match and insert states of a pair's Forward row (the D cells get the M->D moves of
/// the segment before). Returns the M->D vector out of the last segment, and the sum of M.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn fwd_main2(tq: &[[F8; 7]], a: &mut FRow, b: &mut FRow) -> (F8, F8) {
    let nq = tq.len();
    assert!(a.cur.len() == nq && b.cur.len() == nq && a.prev.len() == nq && b.prev.len() == nq);
    assert!(a.rv.len() == nq && b.rv.len() == nq);
    let (pa, pb) = (a.prev, b.prev);
    let mut dcv = F8::zero();
    let mut xev = F8::zero();
    let xbv = F8::splat2(a.x.xb, b.x.xb);
    let last = nq - 1;
    let mut mpv = j(pa[last][M_], pb[last][M_]).shift_in_zero();
    let mut dpv = j(pa[last][D_], pb[last][D_]).shift_in_zero();
    let mut ipv = j(pa[last][I_], pb[last][I_]).shift_in_zero();
    for q in 0..nq {
        let t = &tq[q];
        let mut sv = xbv.mul_ftz_nn(t[ots::BM]);
        sv = sv.plus(mpv.mul_ftz_nn(t[ots::MM]));
        sv = sv.plus(ipv.mul_ftz_nn(t[ots::IM]));
        sv = sv.plus(dpv.mul_ftz_nn(t[ots::DM]));
        sv = sv.mul_ftz_nn(j(a.rv[q], b.rv[q]));
        xev = xev.plus(sv);
        mpv = j(pa[q][M_], pb[q][M_]);
        dpv = j(pa[q][D_], pb[q][D_]);
        ipv = j(pa[q][I_], pb[q][I_]);
        let iv = mpv.mul_ftz_nn(t[ots::MI]).plus(ipv.mul_ftz_nn(t[ots::II]));
        a.cur[q] = [sv.lo(), dcv.lo(), iv.lo()];
        b.cur[q] = [sv.hi(), dcv.hi(), iv.hi()];
        dcv = sv.mul_ftz_nn(t[ots::MD]);
    }
    (dcv, xev)
}

/// Forward rows of `P` pairs.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn fwd_rows<const P: usize>(tq: &[[F8; 7]], tdd: &[F8], check: bool, mut r: [[FRow; 2]; P]) {
    let nq = tdd.len();
    let mut v = [F8::zero(); P];
    let mut xm = [F8::zero(); P];
    for p in 0..P {
        let [a, b] = &mut r[p];
        let (dcv, xev) = fwd_main2(tq, a, b);
        v[p] = dcv.shift_in_zero();
        xm[p] = xev;
        a.cur[0][D_] = F4::zero();
        b.cur[0][D_] = F4::zero();
    }
    // D->D paths: one full pass adding M->D and D->D, then up to three more
    for q in 0..nq {
        let t = tdd[q];
        for p in 0..P {
            let [a, b] = &mut r[p];
            let d = v[p].plus(j(a.cur[q][D_], b.cur[q][D_]));
            put(&mut a.cur[q][D_], &mut b.cur[q][D_], d);
            v[p] = d.mul_ftz_nn(t);
        }
    }
    let cur = r.each_mut().map(|[a, b]| [&mut *a.cur, &mut *b.cur]);
    let xev = fwd_dd_rest(cur, tdd, v, xm, check);
    for p in 0..P {
        let (xea, xeb) = xev[p].hsum2();
        for (s, xe) in r[p].iter_mut().zip([xea, xeb]) {
            *s.xmx = fwd_specials(s.xf, xe, s.x, s.cur, s.totscale);
        }
    }
}

/// Steps of a D->D pass between checks for chains that have died out.
const BLK: usize = 4;

/// Is every lane of every chain +0? Then the rest of the D->D passes would add +0 to each D,
/// leaving it as it is (a D is never -0), and they can stop.
#[inline(always)]
fn dead<const P: usize>(v: &[F8; P]) -> bool {
    v.iter().fold(F8::zero(), |a, &b| a.or(b)).is_zero()
}

/// D->D passes 2-4 of the Forward rows of `P` pairs (`cur`; `v`: their chains from pass 1), as
/// `fwd_dd_rest` in [`crate::dp::fwdback`] does them for one problem; returns each pair's sum
/// of E, `xm` (the sum of M) plus every D cell, added in HMMER's order.
///
/// With the early exit (`check`, M >= 100) a half whose pass changed nothing is done: its
/// chain is zeroed, so the passes the other halves still need add +0 to its D values, which
/// leaves them as they are (they are never -0). The sums of D are taken in every pass; the last
/// pass run, after which no D value changes, gives the final ones. The passes also stop once
/// every chain is +0 ([`dead`]), after summing the rest of that pass's D values.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
pub(crate) fn fwd_dd_rest<const P: usize>(
    mut cur: [[&mut [[F4; 3]]; 2]; P],
    tdd: &[F8],
    mut v: [F8; P],
    xm: [F8; P],
    check: bool,
) -> [F8; P] {
    let nq = tdd.len();
    for [a, b] in cur.iter() {
        assert!(a.len() == nq && b.len() == nq);
    }
    let mut live = [F8::halves_mask(true, true); P];
    let mut xev = xm;
    for _ in 1..4 {
        let mut cv = [F8::zero(); P];
        let mut xs = xm;
        for p in 0..P {
            v[p] = v[p].shift_in_zero();
            if check {
                v[p] = v[p].and(live[p]);
            }
        }
        let mut lo = 0;
        while lo < nq {
            if dead(&v) {
                for q in lo..nq {
                    for p in 0..P {
                        let [a, b] = &cur[p];
                        xs[p] = j(a[q][D_], b[q][D_]).plus(xs[p]);
                    }
                }
                return xs;
            }
            let hi = (lo + BLK).min(nq);
            for q in lo..hi {
                let t = tdd[q];
                for p in 0..P {
                    let [a, b] = &mut cur[p];
                    let dq = j(a[q][D_], b[q][D_]);
                    let sv = v[p].plus(dq);
                    if check {
                        cv[p] = cv[p].or(sv.gt_mask(dq));
                    }
                    put(&mut a[q][D_], &mut b[q][D_], sv);
                    xs[p] = sv.plus(xs[p]);
                    v[p] = v[p].mul_ftz_nn(t);
                }
            }
            lo = hi;
        }
        xev = xs;
        if check {
            let m = cv.map(|c| c.movemask());
            if m.iter().all(|&m| m == 0) {
                break;
            }
            live = m.map(|m| F8::halves_mask(m & 0x0f != 0, m & 0xf0 != 0));
        }
    }
    xev
}

/// A problem in a slot: its job, the row it does next, and its special states (Forward: rows
/// count up from 1; Backward: down from L-1).
#[derive(Clone, Copy)]
struct Slot<X> {
    job: usize,
    i: usize,
    x: X,
}

/// Takes Forward jobs from `next` on until one has rows to do (finishing empty ones at once).
fn fwd_take(nq: usize, jobs: &mut [FwdJob], next: &mut usize, full: bool) -> Option<Slot<FwdX>> {
    while *next < jobs.len() {
        let k = *next;
        *next += 1;
        let jb = &mut jobs[k];
        let l = jb.dsq.len();
        let x = fwd_begin(nq, &jb.xf, l, jb.mx, full);
        if l == 0 {
            jb.sc = fwd_end(&jb.xf, jb.mx, &x, 0);
        } else {
            return Some(Slot { job: k, i: 1, x });
        }
    }
    None
}

/// The jobs and slots named by `sel` (slot numbers), in that order.
fn gather<'a, J, X>(
    jobs: &'a mut [J],
    slots: &'a mut [Option<Slot<X>>; SLOTS],
    sel: &[usize],
) -> (Vec<&'a mut J>, Vec<&'a mut Slot<X>>) {
    let pos = |k: usize| sel.iter().position(|&s| s == k);
    let mut ss: Vec<(usize, &mut Slot<X>)> = slots
        .iter_mut()
        .enumerate()
        .filter_map(|(k, s)| Some((pos(k)?, s.as_mut()?)))
        .collect();
    ss.sort_by_key(|e| e.0);
    let ks: Vec<usize> = ss.iter().map(|e| e.1.job).collect();
    let mut js: Vec<(usize, &mut J)> = jobs
        .iter_mut()
        .enumerate()
        .filter_map(|(k, jb)| Some((ks.iter().position(|&x| x == k)?, jb)))
        .collect();
    js.sort_by_key(|e| e.0);
    (
        js.into_iter().map(|e| e.1).collect(),
        ss.into_iter().map(|e| e.1).collect(),
    )
}

/// Forward rows of the problems in slots `sel` (2P of them), as pairs, until one of them is
/// done.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn fwd_run<const P: usize>(
    om: &OProfile,
    tq: &[[F8; 7]],
    tdd: &[F8],
    check: bool,
    jobs: &mut [FwdJob],
    slots: &mut [Option<Slot<FwdX>>; SLOTS],
    sel: &[usize],
) {
    let nq = tdd.len();
    let (mut js, mut ss) = gather(jobs, slots, &sel[..2 * P]);
    let n = js
        .iter()
        .zip(&ss)
        .map(|(jb, s)| jb.dsq.len() + 1 - s.i)
        .min()
        .unwrap();
    for _ in 0..n {
        let mut ji = js.iter_mut();
        let mut si = ss.iter_mut();
        let mut next = || {
            let (jb, s) = (ji.next().unwrap(), si.next().unwrap());
            let i = s.i;
            s.i += 1;
            frow(om, nq, jb, i, &mut s.x)
        };
        let r: [[FRow; 2]; P] = std::array::from_fn(|_| [next(), next()]);
        fwd_rows(tq, tdd, check, r);
    }
}

/// [`crate::dp::fwdback::forward_batch`] on AVX2.
///
/// # Safety
/// AVX2 must be available.
#[target_feature(enable = "avx2")]
pub(crate) unsafe fn forward_batch_avx2(om: &OProfile, jobs: &mut [FwdJob], full: bool) {
    let nq = nqf(om.m);
    let (tq, tdd) = trans(om, nq);
    let (t8, d8) = trans8(tq, tdd);
    let check = om.m >= 100;
    let mut next = 0;
    let mut slots: [Option<Slot<FwdX>>; SLOTS] = [None; SLOTS];
    loop {
        for s in slots.iter_mut() {
            if s.is_none() {
                *s = fwd_take(nq, jobs, &mut next, full);
            }
        }
        let act: Vec<usize> = (0..SLOTS).filter(|&s| slots[s].is_some()).collect();
        match act.len() / 2 {
            3 => fwd_run::<3>(om, &t8, &d8, check, jobs, &mut slots, &act),
            2 => fwd_run::<2>(om, &t8, &d8, check, jobs, &mut slots, &act),
            1 => fwd_run::<1>(om, &t8, &d8, check, jobs, &mut slots, &act),
            _ => {
                let Some(&a) = act.first() else { break };
                // the last one: alone, on the 4-lane rows
                let s = slots[a].as_mut().unwrap();
                let jb = &mut jobs[s.job];
                for i in s.i..=jb.dsq.len() {
                    let rv = odds(om, jb.dsq[i - 1], nq);
                    fwd_row(tq, tdd, rv, check, &jb.xf, jb.mx, i, &mut s.x);
                }
                s.i = jb.dsq.len() + 1;
            }
        }
        for slot in slots.iter_mut() {
            if let Some(s) = slot {
                let jb = &mut jobs[s.job];
                let l = jb.dsq.len();
                if s.i > l {
                    jb.sc = fwd_end(&jb.xf, jb.mx, &s.x, l);
                    *slot = None;
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Backward

/// One problem's view of a Backward row `i` < L: rows i+1 and i, the odds of residue i+1, its
/// special transitions and states, Forward's scale factor for the row, and where the row's
/// special cells go.
pub(crate) struct BRow<'a> {
    nxt: &'a [[F4; 3]],
    cur: &'a mut [[F4; 3]],
    rv: &'a [F4],
    xf: &'a Xf,
    fwd_scale: f32,
    xmx: &'a mut [f32; 6],
    own: &'a mut bool,
    totscale: &'a mut f32,
    x: &'a mut BckX,
}

/// Row `i` of `job`, whose specials are `x`.
#[inline(always)]
fn brow<'a>(
    om: &'a OProfile,
    nq: usize,
    job: &'a mut BckJob,
    i: usize,
    x: &'a mut BckX,
) -> BRow<'a> {
    let (cr, pr) = (job.bck.row(i), job.bck.row(i + 1));
    let FMatrix {
        dp,
        xmx,
        totscale,
        has_own_scales,
        ..
    } = &mut *job.bck;
    let (nxt, cur) = rows2(dp, nq, pr, cr);
    assert!(nxt.len() == nq && cur.len() == nq);
    BRow {
        nxt,
        cur,
        rv: odds(om, job.dsq[i], nq),
        xf: &job.xf,
        fwd_scale: job.fwd.xmx[i][xc::SCALE],
        xmx: &mut xmx[i],
        own: has_own_scales,
        totscale,
        x,
    }
}

/// The match, delete and insert states of a pair's Backward row before the D->D paths and
/// E's contributions. Returns the sum of the B->M moves.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn bck_main2(tq: &[[F8; 7]], a: &mut BRow, b: &mut BRow) -> F8 {
    let nq = tq.len();
    assert!(a.cur.len() == nq && b.cur.len() == nq && a.nxt.len() == nq && b.nxt.len() == nq);
    assert!(a.rv.len() == nq && b.rv.len() == nq);
    let (na, nb) = (a.nxt, b.nxt);
    // segment 0's vectors shifted, for k+1 of the last segment
    let mut tmmv = tq[0][ots::MM].shift_out_zero();
    let mut timv = tq[0][ots::IM].shift_out_zero();
    let mut tdmv = tq[0][ots::DM].shift_out_zero();
    let mut mpv = j(na[0][M_], nb[0][M_])
        .mul_ftz_nn(j(a.rv[0], b.rv[0]))
        .shift_out_zero();
    let mut xbv = F8::zero();
    for q in (0..nq).rev() {
        let t = &tq[q];
        let ipv = j(na[q][I_], nb[q][I_]);
        let iv = ipv.mul_ftz_nn(t[ots::II]).plus(mpv.mul_ftz_nn(timv));
        let dv = mpv.mul_ftz_nn(tdmv);
        let mcv = ipv.mul_ftz_nn(t[ots::MI]).plus(mpv.mul_ftz_nn(tmmv));
        mpv = j(na[q][M_], nb[q][M_]).mul_ftz_nn(j(a.rv[q], b.rv[q]));
        a.cur[q] = [mcv.lo(), dv.lo(), iv.lo()];
        b.cur[q] = [mcv.hi(), dv.hi(), iv.hi()];
        tdmv = t[ots::DM];
        timv = t[ots::IM];
        tmmv = t[ots::MM];
        xbv = xbv.plus(mpv.mul_ftz_nn(t[ots::BM]));
    }
    xbv
}

/// Backward rows of `P` pairs.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn bck_rows<const P: usize>(tq: &[[F8; 7]], tdd: &[F8], mut r: [[BRow; 2]; P]) {
    let nq = tdd.len();
    let mut xb = [[0f32; 2]; P];
    let mut xe = [[0f32; 2]; P];
    let mut xev = [F8::zero(); P];
    for p in 0..P {
        let [a, b] = &mut r[p];
        let (xba, xbb) = bck_main2(tq, a, b).hsum2();
        xb[p] = [xba, xbb];
        xe[p] = [bck_specials(a.xf, xba, a.x), bck_specials(b.xf, xbb, b.x)];
        xev[p] = F8::splat2(xe[p][0], xe[p][1]);
    }

    // pass 1: D->D, with E's contributions to M and D
    let mut dpv = [F8::zero(); P];
    for p in 0..P {
        let [a, b] = &r[p];
        dpv[p] = j(a.cur[0][D_], b.cur[0][D_]).plus(xev[p]).shift_out_zero();
    }
    let mut v = [F8::zero(); P];
    for q in (0..nq).rev() {
        let t = tdd[q];
        for p in 0..P {
            let [a, b] = &mut r[p];
            v[p] = dpv[p].mul_ftz_nn(t);
            let d = j(a.cur[q][D_], b.cur[q][D_]).plus(v[p].plus(xev[p]));
            put(&mut a.cur[q][D_], &mut b.cur[q][D_], d);
            dpv[p] = d;
            let m = j(a.cur[q][M_], b.cur[q][M_]).plus(xev[p]);
            put(&mut a.cur[q][M_], &mut b.cur[q][M_], m);
        }
    }
    let cur = r.each_mut().map(|[a, b]| [&mut *a.cur, &mut *b.cur]);
    bck_dd_rest(cur, tq, tdd, v);
    for p in 0..P {
        for (k, s) in r[p].iter_mut().enumerate() {
            *s.xmx = bck_rescale(
                s.fwd_scale,
                xb[p][k],
                xe[p][k],
                s.x,
                s.cur,
                s.own,
                s.totscale,
            );
        }
    }
}

/// D->D passes 2-4 of the Backward rows of `P` pairs (`v`: their chains from pass 1), and
/// then M's move into the D of the next node (`M += D(k+1) * tMD(k)`), as `bck_dd_rest` and
/// the pass after it in [`crate::dp::fwdback`] do them for one problem.
///
/// The moves into D are taken within the last pass, as each D becomes final. The passes stop
/// once every chain is +0 ([`dead`]): what is left of them would add +0 to every D.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
pub(crate) fn bck_dd_rest<const P: usize>(
    mut cur: [[&mut [[F4; 3]]; 2]; P],
    tq: &[[F8; 7]],
    tdd: &[F8],
    mut v: [F8; P],
) {
    let nq = tdd.len();
    assert!(tq.len() == nq);
    for [a, b] in cur.iter() {
        assert!(a.len() == nq && b.len() == nq);
    }
    // the segments q < md whose M still lacks its move into D(k+1)
    let mut md = nq - 1;
    let mut alive = true;
    for _ in 1..3 {
        if alive {
            alive = bck_pass::<P, false>(&mut cur, tq, tdd, &mut v, &mut md);
        }
    }
    if alive {
        bck_pass::<P, true>(&mut cur, tq, tdd, &mut v, &mut md);
    }
    for q in 0..md {
        let t = tq[q][ots::MD];
        for p in 0..P {
            let [a, b] = &mut cur[p];
            let dn = j(a[q + 1][D_], b[q + 1][D_]);
            let m = j(a[q][M_], b[q][M_]).plus(dn.mul_ftz_nn(t));
            put(&mut a[q][M_], &mut b[q][M_], m);
        }
    }
    // the last segment's D(k+1) is segment 0's, shifted
    let t = tq[nq - 1][ots::MD];
    for p in 0..P {
        let [a, b] = &mut cur[p];
        let dn = j(a[0][D_], b[0][D_]).shift_out_zero();
        let m = j(a[nq - 1][M_], b[nq - 1][M_]).plus(dn.mul_ftz_nn(t));
        put(&mut a[nq - 1][M_], &mut b[nq - 1][M_], m);
    }
}

/// One of [`bck_dd_rest`]'s passes (the last one, with the moves into D, if `LAST`); false if
/// it stopped because the chains died.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn bck_pass<const P: usize, const LAST: bool>(
    cur: &mut [[&mut [[F4; 3]]; 2]; P],
    tq: &[[F8; 7]],
    tdd: &[F8],
    v: &mut [F8; P],
    md: &mut usize,
) -> bool {
    let nq = tdd.len();
    for p in 0..P {
        v[p] = v[p].shift_out_zero();
    }
    let mut dn = [F8::zero(); P];
    let mut hi = nq;
    while hi > 0 {
        if dead(v) {
            return false;
        }
        let lo = hi.saturating_sub(BLK);
        for q in (lo..hi).rev() {
            let t = tdd[q];
            let tmd = tq[q][ots::MD];
            for p in 0..P {
                let [a, b] = &mut cur[p];
                v[p] = v[p].mul_ftz_nn(t);
                let d = j(a[q][D_], b[q][D_]).plus(v[p]);
                put(&mut a[q][D_], &mut b[q][D_], d);
                if LAST && q + 1 < nq {
                    let m = j(a[q][M_], b[q][M_]).plus(dn[p].mul_ftz_nn(tmd));
                    put(&mut a[q][M_], &mut b[q][M_], m);
                }
                dn[p] = d;
            }
        }
        if LAST {
            *md = (*md).min(lo);
        }
        hi = lo;
    }
    true
}

/// Takes Backward jobs from `next` on until one has rows L-1..1 to do; jobs without them
/// (L = 1) are finished at once.
fn bck_take(
    om: &OProfile,
    tq: &[[F4; 7]],
    tdd: &[F4],
    jobs: &mut [BckJob],
    next: &mut usize,
    full: bool,
) -> Option<Slot<BckX>> {
    let nq = tdd.len();
    while *next < jobs.len() {
        let k = *next;
        *next += 1;
        let jb = &mut jobs[k];
        let l = jb.dsq.len();
        let x = bck_begin(tq, tdd, &jb.xf, l, jb.fwd, jb.bck, full);
        if l == 1 {
            jb.sc = bck_end(tq, odds(om, jb.dsq[0], nq), &jb.xf, jb.bck, &x, l);
        } else {
            return Some(Slot {
                job: k,
                i: l - 1,
                x,
            });
        }
    }
    None
}

/// Backward rows of the problems in slots `sel` (2P of them), as pairs, until one of them is
/// done.
#[inline(always)]
fn bck_run<const P: usize>(
    om: &OProfile,
    tq: &[[F8; 7]],
    tdd: &[F8],
    jobs: &mut [BckJob],
    slots: &mut [Option<Slot<BckX>>; SLOTS],
    sel: &[usize],
) {
    let nq = tdd.len();
    let (mut js, mut ss) = gather(jobs, slots, &sel[..2 * P]);
    let n = ss.iter().map(|s| s.i).min().unwrap();
    for _ in 0..n {
        let mut ji = js.iter_mut();
        let mut si = ss.iter_mut();
        let mut next = || {
            let (jb, s) = (ji.next().unwrap(), si.next().unwrap());
            let i = s.i;
            s.i -= 1;
            brow(om, nq, jb, i, &mut s.x)
        };
        let r: [[BRow; 2]; P] = std::array::from_fn(|_| [next(), next()]);
        bck_rows(tq, tdd, r);
    }
}

/// [`crate::dp::fwdback::backward_batch`] on AVX2.
///
/// # Safety
/// AVX2 must be available.
#[target_feature(enable = "avx2")]
pub(crate) unsafe fn backward_batch_avx2(om: &OProfile, jobs: &mut [BckJob], full: bool) {
    let nq = nqf(om.m);
    let (tq, tdd) = trans(om, nq);
    let (t8, d8) = trans8(tq, tdd);
    let mut next = 0;
    let mut slots: [Option<Slot<BckX>>; SLOTS] = [None; SLOTS];
    loop {
        for s in slots.iter_mut() {
            if s.is_none() {
                *s = bck_take(om, tq, tdd, jobs, &mut next, full);
            }
        }
        let act: Vec<usize> = (0..SLOTS).filter(|&s| slots[s].is_some()).collect();
        match act.len() / 2 {
            3 => bck_run::<3>(om, &t8, &d8, jobs, &mut slots, &act),
            2 => bck_run::<2>(om, &t8, &d8, jobs, &mut slots, &act),
            1 => bck_run::<1>(om, &t8, &d8, jobs, &mut slots, &act),
            _ => {
                let Some(&a) = act.first() else { break };
                let s = slots[a].as_mut().unwrap();
                let jb = &mut jobs[s.job];
                for i in (1..=s.i).rev() {
                    let rv = odds(om, jb.dsq[i], nq);
                    bck_row(tq, tdd, rv, &jb.xf, jb.fwd, jb.bck, i, &mut s.x);
                }
                s.i = 0;
            }
        }
        for slot in slots.iter_mut() {
            if let Some(s) = slot
                && s.i == 0
            {
                let jb = &mut jobs[s.job];
                let l = jb.dsq.len();
                jb.sc = bck_end(tq, odds(om, jb.dsq[0], nq), &jb.xf, jb.bck, &s.x, l);
                *slot = None;
            }
        }
    }
}

#[cfg(test)]
#[path = "fwdpair_tests.rs"]
mod tests;
