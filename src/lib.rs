//! mmhm: minimal profile-HMM search.
//!
//! Fast, pure-Rust searches with HMMER 3 profile HMMs: read HMMER's `.hmm` files, search DNA
//! (nhmmer/nhmmscan-style, both strands) and protein (hmmsearch/hmmscan-style) sequences, and
//! write HMMER-compatible `--tblout`/`--domtblout` tables. The scope is in `docs/scope.md` and
//! the design, including how results are kept bit-identical to HMMER 3.4, in `docs/design.md`.

pub mod align;
pub mod alphabet;
pub mod bg;
pub mod build;
pub mod cfmt;
pub mod cm;
pub mod domaindef;
pub mod dp;
pub mod error;
pub mod evd;
pub mod float;
pub mod hmm;
pub mod hmmfile;
pub mod logsum;
pub mod oprofile;
pub mod pipeline;
pub mod press;
pub mod profile;
pub mod rng;
pub mod seqfile;
pub mod spensemble;
pub mod tblout;
pub mod tophits;
pub mod trace;

pub use alphabet::Alphabet;
pub use bg::Bg;
pub use error::{Error, Result};
pub use hmm::Hmm;
pub use hmmfile::HmmReader;
pub use oprofile::OProfile;
pub use profile::{Mode, Profile};
