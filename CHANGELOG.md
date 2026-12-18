# Changelog

## 0.1.4 (Euryops)

- Truncated hits: `cmsearch` and `cmscan` now find hits cut off by the ends of the sequences
  (Infernal's default: its 5'-only, 3'-only and 5'-and-3' passes over the first and last maxW
  residues, the truncated HMM filters, TrCYK and TrInside, truncated alignments and their
  `<[n]*` display), so the default pipeline, `--mid` and `--rfam` no longer need `--notrunc`.
  `--anytrunc` (truncated hits anywhere) is refused with a message. On the farm, cmsearch gave
  158 identical cases of 170 on targets cut for it (2,464 truncated hits; the other 12 are the
  refused local searches of snR75), and the whole release check again 164 of 176. cmscan gave 73
  identical cases of 77 on queries cut for it (15,965 truncated hits; the other 4 are refused
  local searches that reach snR75), each also at four threads, and six new goldens. With mmhm
  running every call, the truncated-tRNA search included, tRNAscan-SE wrote the same output as
  with Infernal in 61 of 61 runs. The truncated searches are 1.0 to 1.3 times as fast as
  Infernal's on one thread.

## 0.1.3 (Cupania)

- New subcommand `cmsearch`: Infernal 1.1.5's cmsearch for covariance models (RNA families),
  without truncated hits. It reads Infernal 1.1 CM files (calibrated, as E-values need) and
  writes Infernal's text report (hit list, alignments with posterior probabilities, pipeline
  statistics) and `--tblout`, local or glocal (`-g`), with Infernal's default pipeline (HMM
  filters, then the HMM-banded CYK filter, Inside and optimal-accuracy alignment), `--mid`,
  `--rfam`, `--nohmm` or `--max`, and the threshold, strand, filter and output options of
  those. Reports and tables are identical to Infernal 1.1.5's apart from the banner's version
  lines and the CPU time: 20 reports and 8 tables under `cargo test`, and on the farm 11 model
  files x 16 option sets, 164 cases identical and 12 refused (below). Truncated hits are not
  offered yet, so the filtered pipelines need `--notrunc` (`--nohmm` and `--max` never look
  for them), and a local search of a model without base pairs, which Infernal runs with its
  HMM alone, is refused with a message (`-g` searches it with the CM). These are the searches
  tRNAscan-SE runs, apart from its truncated-tRNA search: with mmhm as its cmsearch for the
  rest, tRNAscan-SE 2.0.12 wrote the same files as with Infernal in 61 of 61 runs (plant
  organelles, an archaeal genome, pieces of two eukaryote genomes; `-O`, `-E`, `-B`, `-A`, `-M`,
  with `--mid` and `--max`; `dev/trnascan/`). One thread, the
  *M. ruminantium* genome and a tRNA model: the local default pipeline 1.34 s against
  Infernal's 1.49 s, `-g --mid` 2.45 s against 3.04 s; with `--nohmm` and `--max` 1.6 and 1.5
  times faster at 4 threads (`dev/README.md` has the tables). The scanners run each window and
  strand as a task on `--cpu` threads.
- New subcommand `cmscan`: Infernal 1.1.5's cmscan on the same terms, each query sequence
  against every model of a CM database with cmsearch's pipelines and options, the report and
  `--tblout` in formats 1, 2 and 3 (format 2 marks hits that overlap a better one of another
  model; `--clanin`, `--oclan`, `--oskip`). It reads the database's text and needs no `cmpress`.
  Reports and tables are identical to Infernal's: 16 cases under `cargo test`, and on the farm
  98 of 102 cases (7 databases, among them tRNAscan-SE's four isotype databases, 14-15 option
  sets each), also at `--cpu 4`; the other 4 are refused as in cmsearch (a local filtered search
  reaching a model without base pairs). tRNAscan-SE's isotype search (440 tRNAs against the 22
  eukaryotic isotype models, `-g --mid --toponly --notrunc`) takes 58.6 s against Infernal's
  75.6 s on one thread and 25.6 s against 51.2 s on four, in up to twice Infernal's memory
  (79 MB against 42 MB on one thread). With mmhm as its cmscan as well, tRNAscan-SE wrote the
  same files as with Infernal in the 17 runs of `dev/trnascan/` that have an isotype step.
- mmft 0.9.0 and mm-io 0.2.1: `--log FILE` is refused when FILE is one of the inputs, instead of
  emptying it. The tables are unchanged.

## 0.1.2 (Quasiantennaria)

- A run log on stderr, mm-io 0.2's, as every mm* tool now writes: a start line (version,
  subcommand, threads, inputs and their sizes), steps with the time taken, progress (through
  the sequence file nhmmer, hmmscan and nhmmscan stream, counted as it is searched rather than
  as it is read ahead: a percentage for plain text, an amount and a rate for compressed files
  and stdin; in models for hmmsearch), and a summary with wall time, CPU time and peak
  memory. `-q` or `MM_LOG=quiet` leaves warnings and errors only, `-v` adds details and `-vv`
  debug lines, and `--log FILE` writes everything with clock times. Warnings now start `mmhm: warning:` and
  errors `mmhm: error:`, and a failed run prints its summary before the error, `-q` included.
  The tables are unchanged.
- mm-io 0.2 (was 0.1); the provenance line is unchanged.

## 0.1.1 (Discocleidion)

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
  tables identical to HMMER's. On Apple silicon the test suite passes, including bit-for-bit
  checks of each NEON operation against SSE's; not yet timed there.
- nhmmer can hold domain definition's matrices to a budget shared by its threads, as nhmmscan
  does: `MMHM_MATRIX_SETS=K` allows K full-length hits of the longest model at once (nhmmscan
  reads it too; its older `MMHM_SCAN_SETS` still works). It is off by default. Each thread
  then keeps its own matrices, about as much as one of HMMER's threads (0.8 GB for a
  6,500-node Dfam model), but mmhm keeps every thread busy where HMMER's nhmmer stops
  scaling at about two, so at the same `--cpu` it holds more. At 8 threads on an x86 node,
  barrnap x Arabidopsis takes 314 s and 4.0 GB without a budget and 437 s and 2.6 GB with
  K = 2 (HMMER: 452 s, 2.8 GB); te40's 40 Dfam models x 2 Mb of Arabidopsis 131 s and 4.6 GB,
  or 159 s and 3.0 GB (HMMER 185 s, 2.6 GB). Tables are the same either way.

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
