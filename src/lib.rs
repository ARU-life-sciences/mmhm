//! mmhm: minimal profile-HMM search.
//!
//! Fast, pure-Rust searches with HMMER 3 profile HMMs: read HMMER's `.hmm` files, search DNA
//! (nhmmer/nhmmscan-style, both strands) and protein (hmmsearch/hmmscan-style) sequences, and
//! write HMMER-compatible `--tblout`/`--domtblout` tables. The scope is in `docs/scope.md` and
//! the design, including how results are kept bit-identical to HMMER 3.4, in `docs/design.md`.

pub mod alphabet;
pub mod bg;
pub mod dp;
pub mod error;
pub mod float;
pub mod hmm;
pub mod hmmfile;
pub mod oprofile;
pub mod profile;

pub use alphabet::Alphabet;
pub use bg::Bg;
pub use error::{Error, Result};
pub use hmm::Hmm;
pub use hmmfile::HmmReader;
pub use oprofile::OProfile;
pub use profile::{Mode, Profile};
