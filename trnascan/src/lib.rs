//! mmhm-trnascan: tRNAscan-SE 2.0.12 ported to Rust, its Infernal searches run in-process on
//! mmhm's reimplementation of Infernal 1.1.5. The aim is tRNAscan-SE's output files, byte for
//! byte, in its Infernal-based modes; the legacy modes (-L, -C, and -O without -I, which uses
//! COVE) are refused.
//!
//! GPL-3.0-or-later, as a work based on tRNAscan-SE (Chan, Lin and Lowe); see NOTICE.

pub mod hcfilter;
