# mmhm

Minimal profile-HMM search in pure Rust. mmhm reads HMMER 3 model files and writes HMMER's
`--tblout`/`--domtblout` tables, for the parts of HMMER the user's projects use: DNA profile search
(`nhmmer`/`nhmmscan`) and protein profile search (`hmmsearch`/`hmmscan`). It aims for the same hits
and E-values as HMMER 3.4, and to be faster: AVX2, better threading, and no per-call overhead.

Status: `mmhm hmmsearch` and `mmhm nhmmer` work, with HMMER's options, and their tables are
byte-identical to HMMER 3.4's on every case compared so far (the golden cases in `tests/data`, and
farm comparisons over Pfam-A, Dfam, rRNA and telomere-repeat models against proteins, organelle
genomes and whole assemblies; `dev/README.md` has the details). hmmscan and nhmmscan are not
written yet. The scope, the build order and the compatibility contract are in
[`docs/scope.md`](docs/scope.md).

Like every mm* tool, mmhm writes a provenance line (`#mm {json}`: tool, version, commit, arguments,
input fingerprints; [mm-io](https://github.com/ARU-life-sciences/mmio)) as the first line of each
output file, above HMMER's own header. HMMER-style readers skip `#` lines. It is never written
into a pipe or the terminal, and `--no-provenance` or `MM_NO_PROVENANCE=1` leaves it out, as byte
for byte comparisons with HMMER need.

License: MIT.
