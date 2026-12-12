# Changelog

## Unreleased

- Compressed sequence files: gzip (BGZF and multi-member gzip included) and zstd, recognised from
  their first bytes, for targets and queries of all four programs. They are decoded by mmft on up
  to four threads. On the same `.gz` files the tables are identical to HMMER 3.4's. A truncated or
  damaged file is an error (HMMER exits 0 with what `gzip -dc` gave it); bzip2 and xz are
  refused with a message. libdeflate and zstd are C, so mmhm is no longer pure Rust.
- Faster builds without AVX2 (Apple silicon, and `MMHM_PORTABLE=1` on x86): striped SSV, MSV and
  Viterbi filters on 16-byte vectors (NEON, or SSE2 on x86), with the SSV kept in registers in
  bands of diagonals, as the AVX2 build does. On aarch64 the Forward/Backward float vectors and
  Easel's vector `expf` use NEON instead of four scalar lanes. Built for SSE2 only (a stand-in
  for NEON) on an x86 node, one thread now takes 56 s for nhmmer tr52 x organelles (was 78 s;
  HMMER 56 s) and 100 s for hmmsearch Pfam-A x 200 proteins (was 230 s; HMMER 146 s), with
  tables identical to HMMER's. Not yet timed on Apple silicon.

## 0.1.0 (Thinopyrum)

The first release. Each subcommand takes the HMMER 3.4 program's options and writes its
`--tblout` and `--domtblout` tables byte for byte as HMMER 3.4 does, apart from the trailer's
option, directory and date lines:

- `mmhm hmmsearch`: protein profiles against a protein sequence database.
- `mmhm nhmmer`: DNA/RNA profiles against a DNA/RNA sequence database, both strands.
- `mmhm hmmscan`: protein sequences against a protein profile database.
- `mmhm nhmmscan`: DNA/RNA sequences against a DNA/RNA profile database, both strands.
- `mmhm hmmpress DB.hmm`: writes a cache of the database (`DB.hmm.mmhm`, one file), which the
  scans read instead of the text while it matches the database; a stale or damaged cache is never
  used. It is mmhm's own format: HMMER's `.h3m/.h3f/.h3p/.h3i` files are neither read nor written.

HMMER's long text report (`-o`) and alignments (`-A`) are not written; `-o` gets a short
per-query summary instead.

Every output file starts with a provenance line (`#mm {json}`: tool, version, commit, arguments,
input fingerprints), which HMMER-style readers skip as a comment. `--no-provenance` or
`MM_NO_PROVENANCE=1` leaves it out.

Checked against HMMER 3.4: 177 tables from Pfam-A, Dfam, rRNA and telomere-repeat models against
proteins, ORFs, organelle genomes, *Arabidopsis thaliana* and a 1 Gb plant assembly, at 1 and 4
threads and nearly all at 16 too, all identical. Most cases run faster than HMMER; memory per
thread is higher than HMMER's.

Binaries are built for Linux x86_64 and macOS (Intel and Apple silicon). On x86_64 the SSE, AVX2
and AVX-512 kernels are used where the CPU has them. Apple silicon runs portable versions of
every kernel (plain Rust that the compiler vectorizes for NEON), which give the same tables but
are slower; building with `MMHM_PORTABLE=1` makes an x86_64 build use them too, which is how they
were checked: 172 tables from all four programs, identical to HMMER's. On one x86_64 node, one
thread: nhmmer, 52 Dfam models against a 12 Mb genome, portable 53 s, AVX2 15 s, HMMER 31 s;
hmmsearch, Pfam-A against 200 proteins, portable 156 s, AVX2 40 s, HMMER 82 s. They have not been
timed on Apple silicon itself. As in HMMER, `exp` and `log` come from the C library, and macOS's
rounds a few results differently from glibc's, so a score can in rare cases differ in its last
printed digit from a Linux run; the test suite's tables are identical to HMMER's on the macOS CI
runners (Apple silicon and Intel).

mmhm is MIT-licensed. It reimplements parts of HMMER 3.4 and its Easel library, whose BSD
three-clause licences are in `LICENSE-HMMER`.
