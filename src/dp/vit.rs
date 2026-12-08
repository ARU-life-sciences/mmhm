//! The Viterbi filter (`impl_sse/vitfilter.c`): local Viterbi in saturating 16-bit words, with
//! the N, C and J loops approximated as free (the -3 nat allowance) and Farrar's "lazy F" D->D
//! evaluation.
//!
//! Lazy F is reproduced as HMMER decides it: D->D paths are closed over only when
//! `max_k D(i,k) + ddbound_w > xB(i)`, the maximum taken over the M->D values (including
//! `M(M) + -32768` for the transition out of the last node that the striped code computes).
//! When HMMER skips them, they are skipped here too, so the scores agree even where the bound
//! would not be exact.

use crate::dp::FilterScore;
use crate::oprofile::{OProfile, ots, oxs};
use crate::profile::xs;

/// `p7_ViterbiFilter`, node order. Local modes only, as in HMMER.
pub fn vit_filter_scalar(om: &OProfile, dsq: &[u8]) -> FilterScore {
    const NEG: i16 = -32768;
    let m = om.m;
    let xw = &om.xw;
    // per-node transitions: into node k (BM MM IM DM) and out of it (MD MI II DD)
    let tw: Vec<[i16; 8]> = (0..=m)
        .map(|k| {
            if k == 0 {
                [NEG; 8]
            } else {
                std::array::from_fn(|t| om.tw(k, t))
            }
        })
        .collect();
    let mut mm = vec![NEG; m + 1];
    let mut ii = vec![NEG; m + 1];
    let mut dd = vec![NEG; m + 2];
    let (mut nm, mut ni, mut nd) = (mm.clone(), ii.clone(), dd.clone());

    let wrap = |v: i32| v as i16; // C stores int results in int16_t
    let mut xn: i16 = om.base_w;
    let mut xb: i16 = wrap(xn as i32 + xw[xs::N][oxs::MOVE] as i32);
    let mut xj: i16 = NEG;
    let mut xc: i16 = NEG;

    for &x in dsq {
        let x = x as usize;
        let mut xe = NEG;
        let mut dmax = NEG;
        nd[1] = NEG;
        for k in 1..=m {
            let t = &tw[k];
            let mut sv = xb.saturating_add(t[ots::BM]);
            sv = sv.max(mm[k - 1].saturating_add(t[ots::MM]));
            sv = sv.max(ii[k - 1].saturating_add(t[ots::IM]));
            sv = sv.max(dd[k - 1].saturating_add(t[ots::DM]));
            sv = sv.saturating_add(om.rw(k, x));
            nm[k] = sv;
            xe = xe.max(sv);
            // M->D into node k+1 (for k = M the transition is -32768, but HMMER's Dmax sees it)
            let dcv = sv.saturating_add(t[ots::MD]);
            nd[k + 1] = dcv;
            dmax = dmax.max(dcv);
            ni[k] = mm[k]
                .saturating_add(t[ots::MI])
                .max(ii[k].saturating_add(t[ots::II]));
        }
        if xe == i16::MAX {
            return FilterScore::Overflow;
        }
        xn = wrap(xn as i32 + xw[xs::N][oxs::LOOP] as i32);
        xc = wrap(
            (xc as i32 + xw[xs::C][oxs::LOOP] as i32).max(xe as i32 + xw[xs::E][oxs::MOVE] as i32),
        );
        xj = wrap(
            (xj as i32 + xw[xs::J][oxs::LOOP] as i32).max(xe as i32 + xw[xs::E][oxs::LOOP] as i32),
        );
        xb = wrap(
            (xj as i32 + xw[xs::J][oxs::MOVE] as i32).max(xn as i32 + xw[xs::N][oxs::MOVE] as i32),
        );
        // lazy F: close over D->D paths only if they could beat B->M on the next row
        if dmax as i32 + om.ddbound_w as i32 > xb as i32 {
            for k in 1..m {
                let v = nd[k].saturating_add(tw[k][ots::DD]);
                nd[k + 1] = nd[k + 1].max(v);
            }
        }
        std::mem::swap(&mut mm, &mut nm);
        std::mem::swap(&mut ii, &mut ni);
        std::mem::swap(&mut dd, &mut nd);
    }
    if xc > NEG {
        let sc = xc as f32 + xw[xs::C][oxs::MOVE] as f32 - om.base_w as f32;
        let sc = sc / om.scale_w;
        FilterScore::Score((sc as f64 - 3.0) as f32)
    } else {
        FilterScore::Score(f32::NEG_INFINITY)
    }
}
