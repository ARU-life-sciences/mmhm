//! mmhm-trnascan: tRNAscan-SE 2.0.12 ported to Rust, its Infernal searches run in-process on
//! mmhm's reimplementation of Infernal 1.1.5. The aim is tRNAscan-SE's output, byte for byte,
//! in its Infernal-based modes; the legacy searches (-L, -C, -t, -e: tRNAscan 1.4, EufindtRNA
//! and COVE) are refused.
//!
//! GPL-3.0-or-later, as a work based on tRNAscan-SE (Chan, Lin and Lowe); see NOTICE.

pub mod analyze;
pub mod cm;
pub mod cmresult;
pub mod conf;
pub mod fpresult;
pub mod gcode;
pub mod getopt;
pub mod hcfilter;
pub mod intresult;
pub mod io;
pub mod log;
pub mod modes;
pub mod multiresult;
pub mod opts;
pub mod output;
pub mod perl;
pub mod run;
pub mod search;
pub mod seq;
pub mod stats;
pub mod trna;
pub mod utils;

/// A Perl `die`: the message (printed as is on standard error) and the exit status, which is
/// Perl's `$!` (errno) at the time, or 255 when that is 0.
#[derive(Debug)]
pub struct Die {
    pub msg: Vec<u8>,
    pub code: i32,
}

impl Die {
    pub fn new(msg: Vec<u8>, code: i32) -> Die {
        Die { msg, code }
    }
}

/// The exit status of a `die` after a failed open of a missing file (ENOENT).
pub const ERRNO_DIE: i32 = 2;
