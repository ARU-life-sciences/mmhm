//! HMM banded truncated scanners: Infernal's `TrCYKScanHB()` and `FTrInsideScanHB()`
//! (`cm_dpsearch_trunc.c`), for the pipeline passes that look for hits truncated at the ends
//! of the target (see [`super::trunc`]).
//!
//! (Interface only so far: the port is in progress.)

#![allow(clippy::too_many_arguments)]

use super::config::Configured;
use super::hmmband::Bands;
use super::scan::Scan;
use super::trunc::TrPenalties;

/// An HMM banded truncated DP matrix (`CM_TR_HB_MX`): J, L, R and T decks for the states
/// the bands mark valid.
#[derive(Clone, Debug, Default)]
pub struct TrHbMx {}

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
    let _ = (c, trp, b, mx, p, dsq, i0, j0, cutoff, null3, env_cutoff);
    unimplemented!("TrCYKScanHB")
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
    let _ = (c, trp, b, mx, p, dsq, i0, j0, cutoff, null3, env_cutoff);
    unimplemented!("FTrInsideScanHB")
}
