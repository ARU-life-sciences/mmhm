//! mmhm-trnascan: tRNAscan-SE 2.0.12 ported to Rust, its Infernal searches run in-process on
//! [mmhm](https://docs.rs/mmhm)'s reimplementation of Infernal 1.1.5. The aim is tRNAscan-SE's
//! output, byte for byte, in its Infernal-based modes; the legacy searches (-L, -C, -t, -e:
//! tRNAscan 1.4, EufindtRNA and COVE) are refused.
//!
//! This crate is the `mmhm-trnascan` command:
//!
//! ```sh
//! cargo install mmhm-trnascan
//! mmhm-trnascan -c /path/to/tRNAscan-SE.conf -E --thread 8 -o trnas.out genome.fa
//! ```
//!
//! It reads tRNAscan-SE's covariance models and configuration file from a tRNAscan-SE 2.0.12
//! installation. The options, output files and messages are tRNAscan-SE's; the
//! [README](https://github.com/ARU-life-sciences/mmhm/tree/main/trnascan) describes them.
//!
//! The library target exists so that the command, its tests and its examples share code. It has
//! no public API: its modules follow tRNAscan-SE's Perl modules and change with them, so they
//! are hidden from these docs and may change in any release. For tRNA searches from Rust, run
//! the command, or use [mmhm](https://docs.rs/mmhm)'s cmsearch and cmscan.
//!
//! GPL-3.0-or-later, as a work based on tRNAscan-SE (Chan, Lin and Lowe); see NOTICE.

#![warn(missing_docs)]
#![warn(rustdoc::broken_intra_doc_links)]

// The modules are public for the command (src/main.rs), the tests and the hcfilter example,
// not as API; hidden from the docs.
#[doc(hidden)]
pub mod analyze;
#[doc(hidden)]
pub mod cm;
#[doc(hidden)]
pub mod cmresult;
#[doc(hidden)]
pub mod conf;
#[doc(hidden)]
pub mod fpresult;
#[doc(hidden)]
pub mod gcode;
#[doc(hidden)]
pub mod getopt;
#[doc(hidden)]
pub mod hcfilter;
#[doc(hidden)]
pub mod intresult;
#[doc(hidden)]
pub mod io;
#[doc(hidden)]
pub mod log;
#[doc(hidden)]
pub mod modes;
#[doc(hidden)]
pub mod multiresult;
#[doc(hidden)]
pub mod opts;
#[doc(hidden)]
pub mod output;
#[doc(hidden)]
pub mod perl;
#[doc(hidden)]
pub mod run;
#[doc(hidden)]
pub mod search;
#[doc(hidden)]
pub mod seq;
#[doc(hidden)]
pub mod stats;
#[doc(hidden)]
pub mod trna;
#[doc(hidden)]
pub mod utils;

/// A Perl `die`: the message (printed as is on standard error) and the exit status, which is
/// Perl's `$!` (errno) at the time, or 255 when that is 0.
#[doc(hidden)]
#[derive(Debug)]
pub struct Die {
    /// The message, printed as is on standard error.
    pub msg: Vec<u8>,
    /// The exit status.
    pub code: i32,
}

impl Die {
    /// A `die` with this message and exit status.
    pub fn new(msg: Vec<u8>, code: i32) -> Die {
        Die { msg, code }
    }
}

/// The exit status of a `die` after a failed open of a missing file (ENOENT).
#[doc(hidden)]
pub const ERRNO_DIE: i32 = 2;
