# mmhm

Minimal profile-HMM search in pure Rust. mmhm reads HMMER 3 model files and writes HMMER's
`--tblout`/`--domtblout` tables, for the parts of HMMER the user's projects use: DNA profile search
(`nhmmer`/`nhmmscan`) and protein profile search (`hmmsearch`/`hmmscan`). It aims for the same hits
and E-values as HMMER 3.4, and to be faster: AVX2, better threading, and no per-call overhead.

Status: nothing is implemented yet. The scope, the build order and the compatibility contract are in
[`docs/scope.md`](docs/scope.md).

License: MIT.
