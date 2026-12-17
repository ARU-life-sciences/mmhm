//! HMM banded truncated alignment: Infernal's `cm_TrAlignHB()` (`cm_dpalign_trunc.c`), the
//! alignment of hits found by the truncated pipeline passes (see [`super::trunc`]).
//!
//! (Interface only so far: the port is in progress.)

#![allow(clippy::too_many_arguments)]

use super::align_hb::{AlignTooBig, HbAlignment};
use super::config::Configured;
use super::hmmband::Bands;
use super::trunc::TrPenalties;

/// Reusable matrices for [`tr_align_hit`] (`cm->trhb_mx`, `trhb_omx`, `trhb_shmx`,
/// `trhb_emx`).
#[derive(Clone, Debug, Default)]
pub struct TrAlignWork {}

/// `pli_align_hit()` for a hit `start..=stop` of `dsq` (residue p is `dsq[p-1]`) found in
/// truncated pass `p` with mode `mode` (the scan's), with bands `scan_bands` (those of the
/// envelope the hit came from, which this does not change): `cp9_ShiftCMBands(.., TRUE)`,
/// then `cm_TrAlignHB()` optimally accurate with posteriors, or HB TrCYK if that is too big
/// for `mxsize` megabytes. The score is before null3. Returns the alignment and its mode.
pub fn tr_align_hit(
    c: &Configured,
    trp: &TrPenalties,
    scan_bands: &Bands,
    dsq: &[u8],
    start: i64,
    stop: i64,
    mode: u8,
    p: usize,
    mxsize: f32,
    work: &mut TrAlignWork,
) -> Result<(HbAlignment, u8), AlignTooBig> {
    let _ = (c, trp, scan_bands, dsq, start, stop, mode, p, mxsize, work);
    unimplemented!("cm_TrAlignHB")
}
