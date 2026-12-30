# Changelog

## 0.1.5 (Seidlitzia)

- New subcommand `hmmbuild`: HMMER 3.4's hmmbuild for Stockholm (multi-alignment, Pfam) and
  aligned FASTA input, with HMMER's construction, weighting (`--wpb`, `--wnone`, `--wgiven`),
  effective sequence number (`--eent`, `--enone`, `--eset`), prior, calibration and window-length
  options. Models are byte-identical to HMMER's apart from DATE: 53,275 of 53,275 Pfam 39 seed
  models, 840 of 840 TE protein models from MAFFT alignments, and 138 of 138 DNA models. On one
  thread it built the Pfam seeds in 1,613 s against HMMER's 5,149 s, and it scales with `--cpu`.
  `--wgsc`, `--wblosum`, `--eclust`, `--eentexp`, `--singlemx` and A2M, Clustal, PHYLIP and
  SELEX input are refused with a message.
- New subcommand `hmmfetch`: HMMER 3.4's hmmfetch by name or accession (`-f`, `-o`, `-O`), with
  byte-identical output. `--index` writes HMMER's own SSI index byte for byte, so the two tools
  share indexes. On Pfam-A.hmm it indexes in 4.4 s against 77 s, and without an index it fetches
  2,000 keys in 7 s against 81 s.
- New subcommand `hmmalign`: HMMER 3.4's hmmalign, byte-identical alignments in all ten output
  formats (Stockholm with PP/RF/MM annotation, Pfam, A2M, PSIBLAST, SELEX, AFA, Clustal,
  Clustallike, PHYLIP, PHYLIPS), with `-o`, `--trim`, `--amino/--dna/--rna`, `--outformat`, stdin
  and compressed FASTA, aligning sequences on all threads. `--mapali` and non-FASTA `--informat`
  are refused. On the farm, 72 of 72 cases on telomerase RNA loci of 35 species and 138 of 138
  cases on 4,800 emitted sequences were identical at 1 and 4 threads; HMMER's speed on
  one thread, 1.4 to 3 times as fast on four.
- cmsearch and cmscan search models without base pairs as Infernal does: in local mode with the
  HMM filters they use the filter HMM alone (mdl `hmm` in `--tblout`), and such models need no
  calibration. Also new: `--hmmonly`, `--nohmmonly`, `--hmmmax`, `--hmmF1/F2/F3`, `--hmmnobias`,
  `--hmmnonull2`. `--anytrunc` (hits truncated anywhere, Infernal's pass 5) is offered in both
  commands. On the farm cmsearch gave 176 of 176 identical cases (was 164) and cmscan 193 of 193
  (was 185); the new `--hmmonly` and `--anytrunc` option sets were all identical (cmsearch
  102 + 102, cmscan 42 + 35).
- mmhm run under the name of one of its subcommands (a link named `cmsearch`, `cmscan`,
  `hmmscan`...) is that program, so tools that run Infernal's or HMMER's programs by name can use
  it. tRNAscan-SE 2.0.12 runs on mmhm through a directory of two links named in a copy of its
  configuration file (`docs/trnascan.md`), with output identical to Infernal 1.1.5's in all 61
  test cases. Through a link the run log on stderr is off unless `-v` or `MM_LOG` asks for it.
- hmmscan streams a large pressed database (over 512 MiB of cache, e.g. Pfam-A) from its cache
  instead of holding it: Pfam-A x 2,000 ORFs takes 94 MB instead of 1.5 GB on one thread (300 MB
  instead of 1.7 GB on 16), and runs 10-30% faster; `MMHM_SCAN_STREAM=never` holds it as before.
- cmsearch and cmscan share one HMM-banded matrix between scan and alignment, as Infernal does:
  tRNAscan-SE's `--mid` searches take 19-32% less memory.
- hmmpress peaks at 30 MB instead of 150 MB on one thread.
- nhmmer: trace ensembles sample domains straight from the Forward matrix (no traces built; null2
  skipped where nhmmer never uses it), and the per-envelope Forward emissions are rebuilt with an
  eight-wide AVX2 expf. 52 telomere-repeat models x 49 organelle genomes with `--max`: 299.6 to
  213.2 s on one thread (HMMER 3.4: 290.1 s), 121 to 87.5 s on four; output unchanged.
  hmmsearch and hmmscan are 3-8% faster on the TE and Pfam cases.
- cmsearch reads its target file in windows of 100,000 residues plus the model's window, as
  Infernal does, instead of holding the whole file: snR75 against a 166 Mb genome peaks at
  11-19 MB instead of 326 MB on one thread (Infernal 1.1.5: 10 MB), at the same speed or faster.
  A target on stdin is held whole, and a gzipped target searched with several models (which
  Infernal refuses) is still accepted. `MMHM_CMSEARCH_STREAM=never` holds the target as before.
- Forward and Backward skip the software flush-to-zero on rows where bounds on the cells prove no
  product can be subnormal, so every output is unchanged. The one-problem kernels take 32-49%
  less time per cell (faster than HMMER 3.4's), the paired kernels 9-16% less. hmmbuild is
  22-31% faster (1,000 Pfam seed alignments: 43.4 to 30.8 s on one thread; HMMER 117.7 s), and
  hmmsearch with long models 17-22%. hmmbuild's calibration scores its Forward samples 32 at a
  time, which costs `--dna` 10 MB more.
- At the quiet level (`-q`, `MM_LOG=quiet`, and run through a link such as tRNAscan-SE's) a
  failed run prints its error line alone, without the `mmhm failed after ...` summary. With
  `--log FILE` the summary is still written, to stderr and the file.
- mmhm-trnascan (`trnascan/`): tRNAscan-SE 2.0.12 ported to Rust, its Infernal searches run
  in-process on mmhm. It is a separate GPL-3.0-or-later crate, not published, and not in mmhm's
  package or binaries. In every Infernal-based mode its output files, messages and exit codes
  are tRNAscan-SE's byte for byte: 0 of 2,498 files differ in 295 corpus runs, at 1 and at 4
  threads. At 4 threads it is 2.2 to 3.3 times as fast as tRNAscan-SE on Infernal 1.1.5 on
  bacterial, archaeal and eukaryotic inputs (1.3 times on a plant mitogenome). It is also
  tRNAscan-SE's two high-confidence filters (837 of 837 runs identical). The legacy `-L`, `-C`,
  `-t` and `-e` searches are refused.
- The library is documented: a guide and a cookbook on the crate's front page (hmmsearch,
  hmmscan, nhmmer, nhmmscan, hmmpress, hmmbuild, hmmalign and cmsearch, each a tested example
  against HMMER's or Infernal's output), and every public item, with `# Errors` and `# Panics`
  sections and 92 doctests. Items public only for the command, tests and benchmarks (SIMD
  kernels, DP matrices, band and truncation machinery, pipeline plumbing) are hidden from the
  docs; nothing was made private, so 0.1.x code still builds. `MsaError`, `BuildError` and
  `AlignError` implement `std::error::Error`.
- Compressed input is read with mmft 0.10.0 (what is read does not change).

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
