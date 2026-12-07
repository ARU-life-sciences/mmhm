//! mmhm: minimal profile-HMM search.
//!
//! Fast, pure-Rust searches with HMMER 3 profile HMMs: read HMMER's `.hmm` files, search DNA
//! (nhmmer/nhmmscan-style, both strands) and protein (hmmsearch/hmmscan-style) sequences, and
//! write HMMER-compatible `--tblout`/`--domtblout` tables. The scope, and what is deliberately
//! left out, is in `docs/scope.md`; the plan for the first session is in the hub handover
//! (`~/hub/handovers/mmhm.md`).
