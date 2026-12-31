# dev: reference checks against HMMER 3.4

These scripts compare mmhm with HMMER at a scale or with dependencies (pyhmmer) that `cargo test`
doesn't have. The Python scripts ran in a virtual environment, `pyhmmer-venv`, with pyhmmer
0.12.3 and numpy. Paths written `WORK/...` were in a work directory outside the repository;
those scripts and outputs are not part of it.

## Model reader: `hmm_dump.py` and `examples/hmm_dump.rs`

Both print one line per model: header fields, every float as its bit pattern, and checksums of
the emission and transition arrays (sum of bits[i] × (2i+1) mod 2^64, which changes with any one
value). Equal output means bit-identical models. `hmm_dump_fmt.rs` holds the Rust side's format and
is shared with `tests/hmmfile_ref.rs`, which checks the fixtures against `tests/data/ref/hmm_dump.tsv`.

    pyhmmer-venv/bin/python dev/hmm_dump.py MODELS.hmm > want.tsv
    cargo run --release --example hmm_dump -- MODELS.hmm > got.tsv
    cmp want.tsv got.tsv

Results:
- 2026-12-08: the 18 fixture models, and all 24,736 Pfam-A models
  (`Pfam-A.hmm`), are identical. Two fixes came out of the Pfam
  run: numbers are read with `atof`'s prefix rule (Pfam writes `GA 21.1 21.1;`), and descriptions
  lose trailing whitespace (`esl_strchop`; 256 Pfam models have it). pyhmmer's Pfam dump is kept
  in `WORK/pfam_parse/pyhmmer.tsv`.
- The earlier note here, "mmhm 19 s against 5 s for pyhmmer", was wrong about pyhmmer: HMMER, and
  so pyhmmer, silently reads the pressed `Pfam-A.hmm.h3m` when it sits next to the text file, so
  those 5 s were a binary read. On text (a 3,000-model, 247 MB Pfam subset, on a shared Intel Broadwell server)
  pyhmmer took 4.7 s and the first mmhm reader 2.15 s.

## Model reader speed: `examples/bench_read.rs`

    cargo run --release --example bench_read -- [--all] MODELS.hmm   # models, nodes, seconds

Without `--all` the models are read one at a time (`HmmReader::read`); with it, `read_all` parses
32 MB batches in parallel on rayon's pool (`RAYON_NUM_THREADS`) while the next batch is read.
LSF job 367624 timed all of Pfam-A (1.88 GB, 24,736 models) from node-local /tmp on one 16-core
AMD EPYC 7713 node, three alternating repeats after a warm-up. The node was busy (the `prev`
binary took 4.4-4.7 s on an earlier job's node), so compare within this table only.

| reader                                | seconds (3 runs)   | peak RSS |
|---------------------------------------|--------------------|----------|
| 02d7341, serial                       | 18.1, 28.9, 17.9   |          |
| first rewrite, serial                 | 7.8, 8.5, 11.0     |          |
| current, serial                       | 6.5, 6.6, 6.4      | 12 MB    |
| current, `read_all`, 1 thread         | 7.6, 7.5, 6.2      | 848 MB   |
| current, `read_all`, 4 threads        | 2.6, 1.7, 2.1      |          |
| current, `read_all`, 8 threads        | 1.37, 1.36, 1.37   | 848 MB   |
| current, `read_all`, 16 threads       | 2.2, 2.4, 1.7      |          |

The same job re-checked the parallel path: all 24,736 Pfam-A models are bit-identical to
pyhmmer's dump. `read_all` keeps every model in memory, hence its RSS. Most of the remaining
time is in the body lines: about 200 million `%.5f` tokens. Each `expf` is looked up in a shared
table, but timing with the table switched off showed it makes little difference.

## Profiles, striped profiles and scores: `ref/p7ref.c` and `examples/p7dump.rs`

`p7ref` is linked against the reference build (HMMER 3.4's source tree, `HMMER_SRC` in `ref/build.sh`: `libhmmer.a`,
`libeasel.a`, impl_sse, gcc -O3) and only prints what HMMER computed: it does no float
arithmetic of its own. `p7dump` writes the same format from mmhm (`p7dump_fmt.rs`, shared with
`tests/profile_ref.rs`).

    dev/ref/build.sh                                  # -> target/p7ref
    target/p7ref profile MODELS.hmm > want.tsv        # per model: generic profile (L=100, local
    cargo run --release --example p7dump -- profile MODELS.hmm > got.tsv   # multihit), MSV/SSV
    cmp want.tsv got.tsv                              # bytes, Viterbi words, Forward floats,
                                                      # bias-filter HMM, length reconfiguration
    target/p7ref scores MODELS.hmm SEQS.fa            # per model x sequence: see below
    target/p7ref domains MODELS.hmm SEQS.fa           # domain definition, per model x sequence
    dev/ref/regen.sh                                  # rewrites tests/data/ref/{profile_dump,scores,domains}.tsv

`scores` columns: model, sequence, L, null1 and bias-filter scores (raw bits); SSV, MSV, Viterbi
and Forward-parser filters as `status:bits` (0 ok, 16 eslERANGE = overflow, 19 eslENORESULT =
SSV undecided); then, after a successful Forward parser, the Backward parser score, whether it
chose its own scale factors (0/1), a weighted bit sum of domain decoding's btot|etot|mocc, full
Forward and Backward scores, and bit sums of the full Forward matrix, the full Backward matrix
(from row 1: HMMER writes row 0 only in debugging builds) and the posterior matrix as
`p7_Decoding(om, fwd, bck, bck)` leaves it. `p7dump` takes the AVX2 filters when the CPU has
them; `MMHM_SCALAR=1` takes the node-order ones.

`domains` columns: model, sequence, L, then (when the Forward and Backward parsers succeed) the
status of `p7_domaindef_ByPosteriorHeuristics`, nexpected (bits), the numbers of regions,
clustered regions, overlaps, envelopes and domains, a bit sum of null2's per-residue scores, and
per domain `ienv-jenv,iali-jali,hmmfrom-hmmto,N,envsc,domcorrection,oasc` (N = residues in the
OA trace's domain; scores as bits). The RNG is Easel's fast one with seed 42, as in hmmsearch.

`tests/profile_ref.rs` checks the fixtures against those files (`score_pairs.txt` lists the
model x sequence pairs; `seqs/stress_protein.fa` has consensus repeats and long targets).
`tests/filters_avx2.rs` checks the AVX2 filters against the node-order ones on every fixture
model with random targets of awkward lengths (around the 32-lane segment and SSV band
boundaries) and consensus targets that overflow, and requires every outcome to occur.

`target/p7ref bench MODELS SEQS` and `examples/bench_filters.rs` time the MSV (SSV first) and
Viterbi filters alone on one thread, every model against every sequence.

Results:
- 2026-12-08, LSF job 368107: profile dumps identical for 26,568 models (584,496 lines): all
  24,736 Pfam-A models, `te_refdb/hmms/te_hmms.hmm` (1,712), LTR_retriever's `TEfam.hmm` (102),
  barrnap's 17 rRNA models (RNA alphabet, M up to about 3,000) and one DNA model. Null1 and
  bias-filter scores match for the 549 fixture model x sequence pairs.
- 2026-12-08, LSF array 368991 (node-order filters): null1, bias filter, SSV, MSV, Viterbi and
  Forward parser identical for 234,200 pairs: 990 Pfam-A models (every 25th) and 172 TE models
  x 200 TE proteins, 17 rRNA and 1 DNA model x 100 TE DNA sequences. Among them 5,544 undecided
  SSV results, 1,926 MSV and 1,567 Viterbi overflows; no Forward failures.
- 2026-12-08, LSF job 369858, AMD EPYC 7713, one thread, 990 Pfam models x 200 proteins (198,000
  pairs), three alternating rounds:

  | filter            | HMMER 3.4 SSE (s)   | mmhm AVX2 (s)       |
  |-------------------|---------------------|---------------------|
  | MSV (SSV first)   | 0.969, 0.925, 0.872 | 0.536, 0.528, 0.574 |
  | Viterbi           | 17.09, 15.84, 14.04 | 10.22, 10.27, 11.75 |

  Same pass counts (94 MSV, 89 Viterbi above 0 nats).
- 2026-12-08, LSF array 370948 (AVX2 filters): the same 234,200 pairs also identical for the
  Backward parser (score and whether it took its own scale factors), domain decoding
  (btot/etot/mocc), full Forward and Backward matrices and posterior decoding. The own-scales path
  never occurred.
- 2026-12-08, LSF array 371801 (`domains`): identical for the same 234,200 pairs; HMMER found
  154,068 regions, 11,354 of them clustered by stochastic traceback, 2,835 overlaps and 156,656
  domains. mmhm took about twice HMMER's time (p7dump 186, 102, 93, 87 s against p7ref 57, 54,
  53, 46 s on the four Pfam parts; 562 against 239 s on the TE models), so this path is the
  next to optimise.

## C's printf: `ref/cfmt_ref.c`, `cfmt_ref.sh`

`src/cfmt.rs` writes `%9.2g`, `%6.1f`, `%5.1f` and `%4.2f` as glibc does. `dev/cfmt_ref.sh`
prints 200,000 values (E-value magnitudes, two-decimal scores, exact binary ties, random float
bit patterns) with glibc into `target/cfmt_ref.tsv`;
`MMHM_CFMT_REF=target/cfmt_ref.tsv cargo test --lib cfmt` compares them all (identical on
2026-12-08, glibc 2.35).

## hmmsearch end to end

`tests/golden.rs` (library) and `tests/cli.rs` (the binary at `--cpu` 0, 1, 3 and 8) compare the
`--tblout` and `--domtblout` of the 12 hmmsearch cases in `tests/data/cases.tsv` with HMMER's,
byte for byte apart from the trailer's `# Option settings`, `# Current dir` and `# Date` lines.
`# Date` is written in UTC. Since the mm-io provenance line (2026-12-09), every comparison with
HMMER runs the binary with `MM_NO_PROVENANCE=1` (the farm runners too, for binaries from then on);
`provenance_line_in_output_files` checks that the line is there by default and that nothing else
changes.

At scale, `WORK/search_ref/run.sh` (an LSF array
over `cases.txt` there) runs HMMER's hmmsearch with `--cpu 0` and a frozen mmhm with `--cpu 0` and
`--cpu 4` on the same node, and compares the two tables the same way.

Cases (`cases.txt`): the four Pfam parts and the 172 TE models against the 200 TE proteins with
`--max -E 1e6 --domE 1e6` (every pair through domain definition, every hit reported); all of
Pfam-A (24,736 models) against them with the defaults, with `--cut_ga`, and with `--nonull2
--nobias -E 100 --domE 100 -Z 1000 --domZ 50`; the TE models with `-T 20 --domT 10 --incT 25
--incdomT 12 --F1 0.05 --F2 0.01 --F3 1e-4`.

Results:
- 2026-12-08, LSF array 373031: 7 of 9 cases identical. The TE cases differed on 11 lines:
  HMMER printed E-value `0` where mmhm printed `1.9e-320`. HMMER runs with FTZ, so a subnormal
  `exp(lnP)` comes out as zero; mmhm now flushes it too (`evd::evalue`), and
  `tests/data` case p12 (one TE model, two Dfam peptides) keeps it that way.
- 2026-12-08, LSF array 375803 (with that fix, and the faster Forward/Backward below): all 9
  cases identical at `--cpu 0` and `--cpu 4`: 135,322 `--tblout` and 174,878 `--domtblout`
  rows. Times, one thread, same node per
  row (nodes are shared, so compare within a row):

  | case                 | HMMER 3.4 (s) | mmhm (s) | mmhm `--cpu 4` (s) |
  |----------------------|---------------|----------|--------------------|
  | Pfam-A, defaults     | 84.7          | 47.2     | 21.4               |
  | Pfam-A, `--cut_ga`   | 117.4         | 62.9     | 31.4               |
  | Pfam-A, `--nonull2 --nobias` ... | 104.1 | 68.4  | 30.5               |
  | TE, `-T 20` ... `--F1 0.05` ... | 70.7 | 84.9   | 32.8               |
  | Pfam part 1, `--max` | 56.0          | 84.2     | 29.8               |
  | Pfam part 2, `--max` | 40.2          | 60.8     | 17.9               |
  | Pfam part 3, `--max` | 61.7          | 106.2    | 36.2               |
  | Pfam part 4, `--max` | 44.9          | 70.1     | 38.7               |
  | TE models, `--max`   | 209.6         | 282.3    | 92.6               |

  With the usual filters mmhm is about twice as fast as HMMER (its SSV/MSV/Viterbi filters are
  AVX2); where most pairs reach Forward/Backward (`--max`, TE models with many hits) it is
  1.2-1.7 times slower. The `--cpu 4` column predates two changes to the binary: models are now
read one batch ahead on their own thread, and a batch with at least as many queries as threads
runs one query per thread instead of splitting every query over the targets (248 Pfam models x
200 proteins on a shared Intel Broadwell server: 0.68 s on one thread, 0.21 s on four).

## Forward/Backward speed

On 25 Pfam models x 200 TE proteins with `--max` (a shared Intel Broadwell server, one thread; HMMER 5.9-6.4 s),
Forward and Backward take 92% of mmhm's time. What has been tried:

| change                                                                    | time (s)   |
|---------------------------------------------------------------------------|------------|
| 412253f + pipeline                                                        | 12.4-13.2  |
| transitions and emissions as vectors in `OProfile` (no per-call `tvec`), rows as `[[F4; 3]]` slices so bounds checks go, one instruction less per flush for non-negative products (`mul_ftz_nn`) | 10.4 |
| + VEX (AVX) encoding by runtime dispatch, vector `or` for the D-pass check | 9.3-9.6 |
| flushing each D-chain contribution instead of each chain step (exact, as tDD <= 1) | 12.2 (reverted: subnormals in the chain hit x86's microcode assists) |

The rest of the gap is the FTZ emulation: HMMER gets flush-to-zero from MXCSR for free, mmhm
spends two instructions per product (a compare and an and-not), and the D->D passes are serial
chains whose latency that lengthens. Rust can't set MXCSR soundly. So mmhm runs several
problems at once (`src/dp/fwdpair.rs`): two in each 256-bit register, one per 128-bit half,
each half doing HMMER's 4-lane arithmetic in HMMER's order ([`F8`](../src/dp/f8.rs)), the
transitions shared and the special states scalar per problem. Every matrix and score is bit for
bit the single kernel's (`fwdpair_tests.rs`: 2916 seeded pairs against the 4-lane kernels, every
matrix cell, with rescaling, own scales, overflow/underflow errors and lengths 0-2600; and the D
passes on crafted and 6000 random row sets). The 4-lane kernels stay as the oracle, as the
fallback without AVX2 (or with `MMHM_NOPAIR=1`) and for the last problem of a batch.

| change (p25 x prot200 `--max`, one thread)                                | time (s)   |
|---------------------------------------------------------------------------|------------|
| 7a7fab1 (Broadwell)                                                        | 9.1-9.3    |
| parsers of targets past the filters in batches of up to 64, two per register (Broadwell) | 6.9 |
| two pairs side by side, their D-chains overlapping (Broadwell)             | 6.0        |
| up to three pairs; problems stream through six slots; Forward's sum of E taken in the D passes, Backward's M += D*tMD folded into its last pass; envelope rescoring batched per sequence (196bfd8, be7c7bf; EPYC 7713) | 5.05 (HMMER 5.6) |
| D passes stop once every chain is +0 (13-21% of the steps); transitions duplicated into both halves so products read them from memory (69e23d5; EPYC) | 4.8 |
| parsers' rows interleaved in a pool for the batch, so a pair's vector is one load or store, not two (80a8ab4) | see below |

The last step mattered most on Intel: the kernels there are limited by how many instructions
the front end can issue, and joining two halves on every read (`vinsertf128`) and splitting
them on every write (`vextractf128`) cost about a fifth of the main loops' instructions and a
third of the D passes'. Full matrices (envelopes) keep the split layout, as decoding needs each
problem's rows.

Same-node timings (one thread, p25 x prot200 `--max`, 3 reps, fb_ref/time_p25.sh):

| node                 | HMMER 3.4 | 7a7fab1 | 69e23d5 | 80a8ab4 |
|----------------------|-----------|---------|---------|---------|
| Xeon Gold 6242       | 5.24      | 10.07   | 4.91    | 4.06    |
| EPYC 7713            | 4.54      | 6.79    | 3.59    | 3.03    |

The nine hmmsearch cases of `search_ref` (fb_ref/run.sh, array job 409557; every table
IDENTICAL to HMMER's at `--cpu 0` and `--cpu 4`; seconds, HMMER, 7a7fab1 and 80a8ab4 one after
another on the same node):

| case          | node          | HMMER | 7a7fab1 | 80a8ab4 | 80a8ab4 `--cpu 4` |
|---------------|---------------|-------|---------|---------|-------------------|
| max_p1        | EPYC 7713     | 42.5  | 61.3    | 27.5    | 12.5              |
| max_p2        | EPYC 7713     | 47.8  | 67.4    | 24.5    | 8.2               |
| max_p3        | EPYC 7713     | 45.9  | 62.6    | 29.2    | 9.7               |
| max_p4        | Intel Gold    | 41.7  | 80.1    | 34.3    | 12.7              |
| max_te        | Intel Gold    | 239.3 | 398.2   | 242.6   | 72.8              |
| pfam_default  | Intel Gold    | 88.2  | 50.9    | 48.2    | 22.2              |
| pfam_cutga    | Intel Gold    | 91.3  | 51.5    | 49.1    | 23.5              |
| pfam_nonull2  | Intel Gold    | 191.3 | 102.1   | 92.7    | 45.1              |
| te_T          | Intel Gold    | 68.9  | 144.7   | 88.8    | 33.9              |

The two te10 cases (models of 150-2400 nodes, long targets) are still not ahead of HMMER on
Intel: there domain definition outside the paired kernels (posterior decoding, optimal
accuracy, stochastic traces and null2 of the envelopes, and the regions' full Forward on the
4-lane kernel) is about 55% of the time (perf on te_T, Broadwell).

Tried and dropped: a scaled D-chain with a periodic flush (inexact in a 2^-151 window near the
smallest normal); an integer-compare flush (no faster, and a signed compare flushes HMMER's
-NaN); retrying the raw D-chain without flushing (microcode assists, above). An exact early
exit for Backward's D passes, as Forward's, would differ from HMMER, which always runs all
three; the +0-chain exit above is exact because adding +0 changes no D.

### Domain definition

The te10 cases, and nhmmer's rRNA and Dfam models, spend much of their time in domain
definition. What was done there, each step keeping every table and stage dump identical:
- Posterior decoding and the optimal accuracy alignment in one pass over the rows
  (`dp::optacc::decoding_optacc`): both are memory-bound passes over the same two full
  matrices, so the fused pass reads them once (test: the separate passes' bits on 202 cases).
- null2 by trace sums the odds only over the segments the trace used: every other term is +0
  and the sums are never -0 (test against the full sums).
- `fnorm` in the stochastic traceback runs its Kahan chain without flushes when every input is
  0 or at least 2^-102, as then no step can be subnormal (test: 2M vectors against the flushed
  chain).
- The stochastic traceback prefetches the cells the next M states would read, 8 steps down the
  diagonal: each M step reads a new row of a matrix far larger than the caches. The trace
  ensembles' time on 40 Dfam models x one plastid genome fell by 36%.
- hmmsearch's envelope batches may hold 1M DP vectors (was 256k): on te10 x 50 TE proteins
  the envelope cells rescored alone fell from 67% to 27% (the rest are targets with a single
  envelope). A full batch's matrices are 96 MB.

What is left is the kernels themselves. HMMER's own benchmark (`impl_sse/fwdback.c` built with
`-Dp7FWDBACK_BENCHMARK` and FTZ switched on as hmmsearch does) on a 5,583-node Dfam model and
1,200-residue random sequences takes 4.1-4.5 ns a cell for Forward on full matrices and 2.6-3.0
on parsers (Broadwell). mmhm's 4-lane kernel takes 6.2-6.9 and 4.0, the paired kernel 5.1-5.6
and 3.2-3.5. With plain multiplies in place of the flushing ones (timing only) mmhm's kernels
take 15-28 ns a cell: subnormals are common in these matrices, and without FTZ each costs a
microcode assist, so computing without flushes and redoing the rows that underflowed would redo
most rows. Only running the kernels with MXCSR's FTZ/DAZ bits set, as HMMER does, would close
this gap, and that has so far been ruled out as unsound in Rust.

Decided 2026-12-09: mmhm keeps the software flush. Switching MXCSR around the kernels in unsafe
Rust would be undefined behaviour (Rust and LLVM assume the default floating-point mode, and may
fold, move or inline float operations across the switch), and a C kernel through FFI (sound) was
not wanted either. The gain would have been about 20-30% on Forward/Backward-heavy runs, where
mmhm is already faster than HMMER apart from `--max` on short models. Since then the rows where
bounds prove that no product can be subnormal skip the flush (below, "Forward/Backward without
the flush where it changes nothing").

## nhmmer

### Stage by stage: `p7ref longtarget` and `p7dump longtarget`

`ref/p7ref_lt.c` (included by `p7ref.c`) runs nhmmer's serial loop over a FASTA file: blocks
of 256 kb read with `esl_sqio_ReadWindow` (each overlapping the last by the model's
`max_length`), each block then its reverse complement, with nhmmer's default settings. The
stages of `p7_Pipeline_LongTarget` are static functions in `p7_pipeline.c`, so they are copied
into `p7ref_lt.c` with print hooks (FM-index branches removed); every filter and DP routine
they call is HMMER's own. As a check on the copy, every block also goes through the real
`p7_Pipeline_LongTarget` on a second copy of the model, and their hits must agree (p7ref exits 3
otherwise). Per block it prints the SSV threshold and raw SSV windows, the merged windows,
each merged window's MSV null and filter scores and P-value, the bias filter's score and P,
the Viterbi threshold and windows (raw, then merged and split), each Viterbi window's Forward
score and P, every domain (envelope, alignment, model span, envsc, domcorrection, oasc) and
hit (sequence coordinates, score, lnP, bias), and a checksum of the profile's Forward
emissions after the block; then the final list after nhmmer's E-values, duplicate removal and
thresholds. `cargo run --release --example p7dump -- longtarget M.hmm S.fa` prints the same
from mmhm, so `cmp` checks every stage.

Identical (2026-12-08) for MADE1, mixed_dna (5 models), `dna.hmm` (1) and `rna.hmm`
(17, RNA) against `dna_target.fa`. `tests/longtarget_ref.rs` keeps MADE1 and mixed_dna
(`tests/data/ref/longtarget.tsv`).

What had to be matched, beyond the filters themselves:
- **Forward emission drift.** Domain definition reparameterises the profile for each envelope
  (null2 from the envelope's composition) and reverts it to emissions captured from the profile
  at the start of the block (`p7_oprofile_GetFwdEmissionArray`). Capture and rebuild don't
  round-trip exactly, so every block that rescores an envelope leaves the profile one rounding
  "generation" on, and later scores depend on how many such blocks came before. The generations
  reach a fixed point: for every DNA/RNA model tried at once or after one step
  (`examples/lt_gens.rs`: 40 Dfam TE models 0 steps, 52 telomere-repeat models 0 or 1,
  barrnap's 17 models 1, mixed_dna 0 or 1); the same code on protein emissions (the 172 TE
  protein models of `scores_ref/in/te10.hmm`, in C) takes 4-15. mmhm computes the generations up front
  (`pipeline::longtarget::Generations`), runs the filters on every block at once, scores blocks
  in order until the fixed point is reached, and then scores the rest at once. Results are
  therefore the same at any `--cpu`, and the same as nhmmer's serial loop (`--cpu 0`).
- `--max` keeps F1 at 0.02: `p7_pipeline_Create` sets 0.3, then nhmmer resets it.
- Window arithmetic in C's types: `P7_HMM_WINDOW` has int64 n, int32 length, int16 k, and
  `p7_hmmwindow_new` takes uint32/uint16 arguments.
- Duplicate removal compares each hit's name with its predecessor's but its position with the
  last hit kept.
- Both of nhmmer's sorts start from the order the hits were found (`th->unsrt`), not from the
  previous sort, and glibc's `qsort` is a stable merge sort. A hit and a longer one from the
  same start (the next block's overlap finding it again) tie in the final sort, so they stay
  in the order found. Duplicates aren't printed, so only the stage dump's final list showed
  this (40 Dfam TE models on the organelles: 6 of 3,571 final hits swapped). Reproduced on 2
  models x 2 organelles (`nhmmer_ref/in/tie_copia2.hmm`, `tie_org2.fa`); unit test
  `final_ties_keep_the_order_hits_were_found`.

### AVX2 window scans

`dp::longtarget::ssv_longtarget_avx2` keeps the SSV row in node order, 32 nodes a vector, each
node fed by its diagonal predecessor one byte lane down (a permute and an `alignr`), and checks
the row maximum against the threshold once a row. `vit_longtarget_avx2` is the striped AVX2
Viterbi filter with nhmmer's trigger: on a row whose maximum reaches the threshold, a window per
node at that maximum, in the order of HMMER's 8-lane striping. `tests/longtarget_avx2.rs`
checks both against the node-order versions (which the dumps check against HMMER): 720 scans,
510,730 SSV and 4,513,323 Viterbi windows. `MMHM_SCALAR=1` selects the node-order scans.

On `dna_target.fa`, one thread, a shared Intel Broadwell server: 17 barrnap models 44.5 s with the node-order
scans, 1.5 s with AVX2 (HMMER 1.6 s); 52 telomere-repeat models 21.1 s, 1.3 s (HMMER 1.2 s).

### Where the time goes, and what was done about it

With the AVX2 scans, what is left depends on the models (perf, one thread, a shared Intel Broadwell server):
- **Telomere-repeat models** (M 123-317) on a genome: SSV 42%, Viterbi 13%, Forward 12%.
  mmhm is faster than HMMER here (52 models x 5 Mb of Arabidopsis: 12.7 s, HMMER 17.2 s).
- **rRNA models** (barrnap, M up to 3729) on organelles: Forward and Backward 59%, decoding
  and optimal accuracy 16%; HMMER spends 57% in the same two. mmhm's Forward/Backward is the
  FTZ-emulating code that hmmsearch uses (see above), so this is where nhmmer is slower than
  HMMER (17 models x 2 organelle genomes: 21.5 s, HMMER 17.9 s), and any gain there carries over.
- **Dfam TE models** (M up to 6560): Viterbi 19%, Forward/Backward 46%; level with HMMER
  (40 models x 2 organelle genomes: 84.6 s, HMMER 91.9 s).
- **`--max`** sends every window through domain definition: on the telomere-repeat models
  the stochastic traceback (`DomainDef::region_trace_ensemble`, 34%) and Forward/Backward
  (35%) take most of the time, each about twice HMMER's (52 models x 1 Mb: 74.4 s, HMMER
  50.9 s). The traceback is shared with hmmsearch and was left alone here.

Changes beyond the scans, each keeping tables and dumps identical:
- Envelope rescoring's full DP matrices (hundreds of MB for an rRNA model) are kept per thread
  from one workspace to the next instead of being allocated and zeroed for each: minor page
  faults on the barrnap run 778k -> 286k (HMMER 387k), 24.5 s -> 22.7 s.
- The Forward emissions rebuilt after each rescored envelope (`update_fwd_emissions`) take
  `expf` four nodes at a time, as HMMER does (`oprofile::sse_expf4`, equal to the scalar
  `sse_expf` for all 2^32 inputs): Dfam TE run 90.6 s -> 84.6 s.
- When a Viterbi row reaches the threshold, the nodes at its maximum are found with vector
  compares and sorted into HMMER's 8-lane order, instead of a scalar look (with a division)
  at every node; with `--max` rows trigger every few residues (Viterbi 10.9% -> 1.9% of the
  time, the 1 Mb run above 81.8 s -> 74.4 s).
- Once the emissions are at their fixed point, every remaining window of every block is
  scored at once, not block by block, so blocks with thousands of windows (rDNA arrays,
  telomeric repeats) don't each hold one thread.
- Threads: queries are read and searched in batches of 2 x threads, each over all of its
  blocks at once, so a small target (an organelle) still uses every thread.

Domain definition on the paired kernels (round 2):
- Windows past the Viterbi filter are scored 8 at a time (`score_windows`): the Forward parser
  of every window on the paired kernels, the F3 verdicts, then the Backward parser of those that
  pass.
- A window's domain definition is split into finding its envelopes (`plan_long`: domain
  decoding, the regions, and each multi-domain region's full Forward and trace ensemble) and
  rescoring them (`rescore_long_batch`), so the envelopes of the whole batch of windows are
  rescored together, up to 6 (and 1M DP vectors) at a time: their Forward and Backward with
  each envelope's own reparameterised match odds (batch jobs carry their own emission table),
  the same on the trimmed envelope, and the bias-correction Forward with the reverted odds.
  This gives HMMER's results because every envelope is rescored against the same reverted
  profile whatever came before it in the window, the RNG is reseeded for each region, and the
  overlap and envelope counts are replayed in order (`finish_long`); a region's Forward after
  an envelope uses the reverted odds, as in the one-at-a-time order.
- The regions' full Forwards run several at a time when the emissions can't change under them
  (no null2, or past the fixed point); on Dfam models a region's matrix is usually bigger than
  the budget, so most still run alone.

Per stage on 40 Dfam models x one plastid genome (perf samples at 499 Hz, Broadwell, df3ffbd):
HMMER's Forward 6,642, Backward 5,532, Viterbi 5,540, optimal accuracy and decoding 4,610,
stochastic traces 3,221; mmhm's Forward 7,946 (4,040 paired, 3,906 on the 4-lane kernel: the
regions and the envelopes too big to pair), Backward 5,916, Viterbi 3,943, decoding and optimal
accuracy 3,456, traces 3,067, and rebuilding the Forward emissions 906. Forward and Backward are
where nhmmer is still behind, for the reason given under "Forward/Backward speed".

Same node, one thread, HMMER 3.4, the round's start (a6adc5d) and its end (df3ffbd), one after
another in one job (`opt_dd/bigtime.sh`, array 472007, EPYC 7713; every table identical to
HMMER's). Seconds, and peak RSS in MB:

| case                          | HMMER  | a6adc5d | df3ffbd | RSS HMMER / a6adc5d / df3ffbd |
|-------------------------------|--------|---------|---------|-------------------------------|
| te_T (hmmsearch)              | 59.5   | 49.3    | 43.9    | 117 / 274 / 359               |
| max_te (hmmsearch)            | 168.1  | 161.8   | 151.8   | 145 / 203 / 333               |
| barrnap x organelles          | 261.1  | 266.3   | 191.5   | 293 / 304 / 651               |
| tr52 x organelles `--max`     | 267.7  | 362.1   | 355.0   | 29 / 57 / 97                  |
| barrnap x Arabidopsis         | 1031.7 | 860.7   | 684.4   | 366 / 479 / 796               |
| Dfam (40) x organelles        | 1462.5 | 1528.7  | 1173.7  | 725 / 852 / 1220              |

The telomere-repeat models with `--max` are still a third slower than HMMER: their time is in
the trace ensembles and in Forward/Backward on small models, where the flush emulation costs
most. Peak memory roughly doubles on the rRNA and Dfam cases (8 windows' parser matrices and
the envelope batches per thread).

Memory: mmhm reads the whole target into memory (139 Mb of Arabidopsis: 275 MB; HMMER reads
it in blocks, 36 MB), and with large models each thread keeps its own envelope matrices: 40
Dfam models x 2 organelle genomes take 416 MB on one thread, 1.29 GB on four and 2.35 GB on
eight (HMMER `--cpu 4`: 704 MB). The envelope batches of round 2 add up to 96 MB a thread
while a batch runs (1M DP vectors of Forward and Backward), and keep up to 128 MB a thread
between batches; regions batched together take their Forward matrices from the same pool.

### End to end on the farm

`WORK/nhmmer_ref/run.sh` (LSF array over
`cases.txt` there; inputs from `make_inputs.sh` and `make_te.sh`) runs HMMER's nhmmer with
`--cpu 0` and a frozen mmhm with `--cpu 0` and `--cpu 4` on the same node, and compares
`--tblout` apart from the three trailer lines. Cases whose options are `dump` compare `p7ref
longtarget` with `p7dump longtarget` instead. `run2.sh` does the same for a later frozen
binary (`mmhm2`), keeping HMMER's tables in `hmmer_tbl/` so they are computed once. Models: the
17 barrnap models (RNA), the 52 telomere-repeat models of a telomere-repeat survey
(its `library.hmm`), 40 Dfam 4.0 TE consensi of Ricinus communis through
`hmmbuild --dna` (M 3544 on average, up to 6560), and `dna.hmm`. Targets: 49 organelle contigs
(20 mitogenomes and 20 plastomes from plant_organellar_database, 12 Mb), Arabidopsis thaliana
ddAraThal4.1 (139 Mb) and Ailanthus altissima drAilAlti1.1 (939 Mb).

Results (2026-12-08; `table.sh` there prints them, `table.sh time` only the runs where HMMER
and mmhm shared a job and so a node). All 18 table cases that finished are identical at
`--cpu 0` and `--cpu 4`: 39,980 `--tblout` rows over the barrnap, telomere-repeat, Dfam and
`dna.hmm` models, on the organelles, Arabidopsis and Ailanthus, with the defaults, `--max`,
`-E`, `-Z`, `--watson`, `--crick`, `--nonull2`, `--nobias` and `--crick -Z` (binary 2a4046b;
the Ailanthus case cb8b1db). The three stage dumps are identical: 482,983 lines (telomere
repeats), 57,659 (barrnap) and 181,049 (Dfam; this one first showed the final-sort ties above).
Earlier binaries were identical on the same cases, apart from that dump. Still running when
this was written: the Dfam models and `--max` on Arabidopsis (cases 19 and 21). Same node, one
thread unless marked (s):

| case | rows | HMMER | mmhm | mmhm `--cpu 4` |
|------|------|-------|------|----------------|
| 17 barrnap x organelles | 2,120 | 329 | 494 | 139 |
| 17 barrnap x organelles `--max` | 2,187 | 564 | 833 | 309 |
| 52 telomere repeats x organelles | 210 | 38.5 | 27.2 | 11.1 |
| 52 telomere repeats x organelles `--max` | 430 | 317 | 701 | 272 |
| 52 telomere repeats x organelles `--nobias` | 278 | 56.3 | 41.1 | 13.0 |
| 40 Dfam TEs x organelles | 1,308 | 2,274 | 2,353 | 767 |
| 17 barrnap x Arabidopsis | 22,649 | 974 | 1,023 | 307 |
| 52 telomere repeats x Arabidopsis | 220 | 506 | 371 | 99 |
| 52 telomere repeats x Arabidopsis `--crick -Z 100` | 208 | 223 | 153 | 48 |
| `dna.hmm` x Arabidopsis | 21 | 28.0 | 22.7 | 8.9 |
| 52 telomere repeats x Ailanthus (939 Mb) `--dna` | 203 | 3,315 | 2,320 | 834 |

These are binary cb8b1db; 2a4046b's Viterbi trigger change makes the `--max` rows faster
(above). Nodes are shared and differ: the same mmhm binary took 296 s to 494 s on the first row
on different nodes, so compare within a row only. Memory at `--cpu 4`: 1.1 GB (barrnap,
organelles), 2.7-2.8 GB (Dfam), 275 MB (Arabidopsis, telomere repeats), 1.9 GB (Ailanthus, the
whole genome held in memory); HMMER `--cpu 0` 15 MB to
725 MB.

drAilAlti1.1 opens with telomeric repeats, so the first 4000 residues have no G and HMMER
can't guess the file's alphabet ("Unable to guess alphabet for target sequence database
file"); mmhm ran regardless. mmhm now makes Easel's guess the same way and fails alike
(`tests/cli.rs` checks the 4000-residue boundary), and that case passes `--dna`.


## nhmmer `--max` with small models (round 3, December 2026)

The aim: the 52 telomere-repeat models x the 49 organelle contigs with `--max`, one thread,
the row of the table above where mmhm was slowest against HMMER, at least as fast as HMMER
with the tables unchanged. The 355 s there is df3ffbd's; by 0.1.4 (1eb20f6) later rounds had
already brought it under HMMER on the nodes measured: HMMER 352.4 s, 1eb20f6 319.5 s (node-13-15,
LSF 770566), and 360.2 against 339.9 s on node-14-14 (LSF 769613). This round takes it well
below, on that case and on the others that run trace ensembles.

Where the time went (perf, cpu-clock, both programs on node-13-15 in LSF 770566). 1eb20f6:
the region trace ensembles 41% (`region_trace_ensemble` 32.2%, `Trace::append`, `index` and
`reverse` 8.9%), Forward and Backward on the regions 25.4%, rebuilding the Forward emissions
for each envelope (`update_fwd_emissions`) 8.8%, decoding and optimal accuracy 5.6%,
clustering the ensemble 3.1%, the filters about 7%. HMMER: Forward 15.9%, Backward 13.1%, the
ensembles about 36% (`esl_rnd_FChoose` 7.4, `esl_vec_FNorm` 7.2, `p7_StochasticTrace` 5.5,
`p7_Null2_ByTrace` 5.0, `p7_trace_Reverse` 3.9, `link_spsamples` 3.8, `p7_trace_Append` 2.3,
`p7_trace_Index` 2.0), the emissions about 10% (`esl_abc_FExpectScVec` 3.1, `esl_sse_expf`
3.1, `log` 1.9, `p7_oprofile_UpdateFwdEmissionScores` 1.7), SSV 5.9%, Viterbi 3.8%.

What changed, each step keeping every table identical:

- **Domains sampled straight from the Forward matrix** (`dp/stotrace.rs`, `Sampler`). For each
  of a region's 200 samples HMMER builds a stochastic trace, reverses it, indexes it and keeps
  only the domains' coordinates. The sampler walks the same path with the same random numbers
  but builds no trace: it records the domains (backwards) as it passes E and B states, and
  stops at the first N state (the rest is N states down to S, with no draws). The choices are
  `esl_rnd_FChoose`'s, worked out with fewer operations: the thresholds of C, J and B
  (running sums of the normalised path probabilities over their total, summed as `fchoose`
  sums them) depend only on the row and are computed once a row for all samples; E(i)'s cell is
  found by binary search on the row's kept running sums (they never fall, every term being
  +0 or more; rows with a negative or NaN cell, or a number past the last sum, take HMMER's
  scan); and an M, D or I state's thresholds depend only on its cell, so they are kept in an
  open-addressing table for the region (77% of the M, D and I steps revisit a cell: 33.1M
  visits to 7.5M cells on four genomes; 160 KB to 10 MB, reset per region).
  `sampler_matches_stochastic_traces` checks it against `stochastic_trace` + `Trace::index`
  on 87,600 samples (fixture models, random and repeat targets) and
  `kept_e_sums_draw_as_the_scan` the E search against the scan, negative rows included.
- **No null2 in the long-target ensembles.** HMMER's nhmmer never reads `n2sc` after a region's
  ensemble (null2 comes from the envelopes' own decoding), so the sampler counts null2 only for
  the protein pipelines (hmmsearch, hmmscan), during the walk (`Null2Work::count`).
- **Clustering** (`spensemble.rs`): members grouped by a counting sort instead of a scan per
  cluster, and `link` returns at once when two samples don't overlap and an overlap is required.
- **Forward emissions per envelope** (`update_fwd_emissions`): the degenerate codes'
  denominators once per call, each residue's score x frequency once per node, the degenerate
  sums one code at a time over all nodes (residues added in ascending order, as
  `esl_abc_FExpectScVec`), and HMMER's striped `esl_sse_expf` eight lanes at a time with AVX2
  (`dp/expf8.rs`: the same steps in the same order with no FMA, flushing only the input and
  the final product, the only places a subnormal can change the result; bit for bit
  `sse_expf4` on all 2^32 floats, `cargo test --release -- --ignored expf8_all_inputs`, 15 s on
  16 threads). 142 to 72 us a call at M = 317 (microbenchmark);
  `rebuilt_emissions_match_the_first_version` compares 234 cases with the first version.

### Checks

`cargo test --release` (every target, `golden`, `longtarget_ref` and `longtarget_vector`
among them) and the debug library tests pass; fmt and clippy are clean. On the farm, binary
b8fab7e at `--cpu 0` and `--cpu 4`, tables compared byte for byte apart from the trailer's
option, directory and date lines:

- `opt_par/run2.sh`'s 32 cases (LSF 774074 and 774075): the hmmsearch cases of
  `fb_ref/cases.txt` against HMMER rerun on the node, 36 of 36 comparisons identical (620,400
  `--tblout` and `--domtblout` rows, summed over the comparisons as below); the nhmmer cases of
  `nhmmer_ref/cases.txt` against HMMER's cached tables, 40 of 40 identical (98,624 rows; te40 x
  Arabidopsis 9,095 rows a table, mmhm 30,306 s at `--cpu 0` and 15,888 s at `--cpu 4` with
  6.7 GB, HMMER 31,330 s at `--cpu 0`); the three stage dumps against `p7ref`, identical
  (482,983, 57,659 and 181,049 lines).
- `scan_ref`'s 11 hmmscan cases (LSF 774076): 44 of 44 identical (296,682 rows).
- `nhscan_ref`'s 12 nhmmscan cases (LSF 774077): 24 of 24 identical (62,406 rows).

### Timings

LSF 774078: each case on one node, HMMER 3.4 at `--cpu 0` once, then 1eb20f6 (0.1.4) and
b8fab7e in turn, three rounds at `--cpu 0` and three at `--cpu 4` (the order swapped each
round); medians in seconds, every table identical to HMMER's. Cases 1-6 are `opt_dd/bigtime.sh`'s
(the table above), then the telomere repeats on Arabidopsis and Pfam-A with the defaults.

| case | node | HMMER | 1eb20f6 | b8fab7e | change | 1eb20f6 `--cpu 4` | b8fab7e `--cpu 4` | change |
|------|------|-------|---------|---------|--------|-------------------|-------------------|--------|
| te_T (hmmsearch) | 13-10 | 91.8 | 54.6 | 50.3 | -7.9% | 17.3 | 17.9 | +3.6% |
| max_te (hmmsearch) | 14-11 | 235.6 | 148.8 | 142.3 | -4.4% | 68.5 | 68.1 | -0.6% |
| Pfam-A defaults (hmmsearch) | 14-12 | 76.8 | 36.5 | 35.5 | -3.0% | 17.4 | 17.7 | +1.5% |
| barrnap x organelles | 11-4-4 | 303.9 | 268.3 | 261.5 | -2.5% | 109.0 | 107.2 | -1.6% |
| **tr52 x organelles `--max`** | 11-5-1 | 290.1 | 299.6 | **213.2** | -28.8% | 121.0 | 87.5 | -27.7% |
| tr52 x Arabidopsis | 13-25 | 351.6 | 184.0 | 169.9 | -7.6% | 71.2 | 64.2 | -9.9% |
| barrnap x Arabidopsis | 14-09 | 1488.6 | 879.6 | 874.0 | -0.6% | 230.6 | 222.4 | -3.5% |
| Dfam (40) x organelles | 13-07 | 1745.5 | 1241.6 | 1224.8 | -1.4% | 428.2 | 430.1 | +0.5% |

On the target case b8fab7e takes 26.5% less time than HMMER (1eb20f6 was 3% slower than HMMER on
this node, 6-9% faster on the two above: nodes differ). The other gains are the cases whose
ensembles or envelopes count; at `--cpu 4` the short cases spread by more than the differences
(te_T 13.8 to 18.4 s, and one Dfam run took 706 s). Peak memory at one thread: tr52 x
organelles 134 to 142 MB, tr52 x Arabidopsis 259 to 294 MB (the sampler's kept E sums, at most
16 MB, and its cell table, at most 10 MB, per thread), the rest within the runs' spread (HMMER:
29 and 40 MB on those two). Within the round, 74db409 (the sampler, clustering and the first
emission changes) against b8fab7e (the eight-wide expf and the degenerate sums), alternating
three times on node-13-24 (LSF 772712): 279.8 and 263.6 s.

Where the time goes now (perf on Broadwell, b8fab7e, the 52 models x the Acaena mitogenome
`--max`: 5.4 s, HMMER 10.0 s on the same machine): Forward and Backward on the regions 29.7%,
on the envelopes 15.2%, the ensembles 11.9%, decoding and optimal accuracy 8.6%, the filters
11.6%, the emissions 4.1% (`log` included). Forward/Backward is what is left to gain, as under
"Forward/Backward speed".

## Threads, memory and filters (round 2, December 2026)

Every change below keeps the tables identical to HMMER 3.4's at any `--cpu`; how that was
checked is at the end of the section.

### hmmsearch: no barrier between batches of queries

Models used to be read one at a time on a reader thread and searched in batches of 4 x
threads, each batch waiting for its slowest query. The reader now takes batches of complete
models out of its buffer and parses them in parallel on the pool (`HmmReader::read_batch`;
on a broken model it returns the models before it, then `read`'s error). Each query is one
rayon task, started as soon as its model arrives and at most four per thread ahead of the
oldest unwritten one; results go through a reorder buffer and are written in file order, so
the output streams as before. When the file has fewer queries than threads, each query is
split over the targets instead (`search`), all of them at once. `OProfile::convert` takes the
Forward exponentials four at a time (`sse_expf4`, already checked against `sse_expf` for all
2^32 inputs), which was 15% of one-thread time on Pfam-A x 200 proteins.

A bug found on the way: a short batch was taken for the end of the file, so a broken model
after a short batch went unreported (`tests/cli.rs`
`hmmsearch_writes_the_models_before_a_broken_one`, at `--cpu` 0, 1, 2, 3 and 8, for a cut
model and for a model of the other alphabet: the 40 queries before it are written, then the
error).

### nhmmer: the target streamed in segments

nhmmer reads a target in blocks of `block_length` new residues, each with up to `max_length`
residues of the block before. The new-residue ranges don't depend on the query, so
`pipeline::ltstream` cuts the target into segments of 64 whole blocks per sequence (16 Mb by
default), keeping the batch's longest `max_length` of a sequence as context for the next
segment, and each query makes the blocks of a segment exactly as `calls()` makes them of the
whole sequence. A reader thread parses the FASTA a piece at a time (`seqfile::FastaStream`,
the same records and errors as `parse_fasta`, line numbers included), digitises it,
complements the bottom strand once for all queries, and reads the next segment while one is
searched. Per segment, every block of every query goes through the filters as one flat task
list; then each query scores its blocks in order until its Forward emissions reach their
fixed point (as `nhmmer()` does for the whole target); then every remaining window of every
query is one flat list again. A thread so holds one workspace at a time (with nested
per-query loops a thread waiting in one query's loop could start another query's workspace
on top of its own). The sequence lengths in the hits are filled in when a sequence ends. Each
pass over the target takes 4 queries a thread (all of them from stdin), and a model file
that breaks part way writes the queries before the break, then fails, as nhmmer does.

`ltstream::tests::segments_match_the_whole_target` checks the streamed search against
`nhmmer()` on the whole target: 6 models, a target cut into records shorter than, equal to
and longer than a block and an empty one, block lengths 20,011-50,000, both strands, `--watson`,
`--crick`, `--max`, segments of 1, 2, 3 and 64 blocks, 1 and 4 threads (whole `LongResult`s
equal). `tests/cli.rs` `nhmmer_streams_the_target` checks stdin, a broken model file, and a
bad residue's line number.

### Filters

The long-target SSV scan (`dp::ssvlt`) is striped: node k in vector (k-1) mod Q, lane
(k-1)/Q, so a node's diagonal predecessor is the same lane of the vector before and only
vector 0 needs a cross-lane shift (one per row). Rows of up to 10 vectors (AVX2, M <= 320)
or 24 (AVX-512BW, M <= 1536) are kept in registers with const generics; longer rows go
through memory. Hits are picked at the row maximum in HMMER's SSE order (`ssv_pick`), so the
windows don't depend on the width. tr52 x 5 Mb, one thread, a shared Intel Broadwell server: 1.86x faster on
AVX2 than the node-order-row scan it replaces; on a Xeon Gold 6226R, AVX-512 is another 1.2x
(10.6 s against 12.7-13.4 s with `MMHM_NO_AVX512=1`). `tests/longtarget_avx2.rs`
`striped_ssv_scans_match_node_order_at_every_size` checks every width against node order (M
1-70 and boundaries up to 2500, three parameter sets, 12 thresholds, over 10,000 windows).

hmmsearch's SSV also has an AVX-512BW version (`dp::avx512`, the AVX2 band scan on 64 lanes),
but it is off unless `MMHM_AVX512=1`: on the Xeon Gold 6226R it is slower than AVX2 (Pfam-A x
200 proteins, one thread, 66.4 s against 60.7 s; 10 Dfam TE models 88.7 s against 79.9 s;
tables identical). A Pfam-sized row is 4 vectors of 64 instead of 7 of 32, but 512-bit
integer work issues on two ports instead of three and lowers the clock. `tests/filters_avx2.rs`
`avx512_ssv_matches_node_order` checks it (and MSV as `Filters` dispatches it) against node
order on every fixture model and on models stretched to three bands; it ran on an Intel node.

### Farm checks and timings

Frozen binaries in `WORK/opt_par/`:
`mmhm_base` (a6adc5d, before this round) and `mmhm_head` (version in `mmhm_head.version`).
`run2.sh` (an LSF array: indices 1-9 the hmmsearch cases of `fb_ref/cases.txt` with HMMER rerun
on the node, 10-32 the nhmmer cases of `nhmmer_ref/cases.txt` against HMMER's cached tables or
the stage dumps) runs mmhm at `--cpu` 0, 4 and 16 and compares the tables byte for byte apart
from the trailer's option/dir/date lines; `table.sh check` summarises it. The first frozen
binary of the round (309554f, `run.sh`) was identical in all 9 hmmsearch cases on both an
Intel_Platinum (Xeon Gold 6226R, AVX-512) and an EPYC7713 node at all three thread counts
(108 table comparisons), and in the first barrnap cases (117 comparisons, 1.88 million rows).
The later commits change only the nhmmer scheduling and pass size and an opt-in AVX-512 path.
The final binary's run (19fdd79; LSF 465119 on Intel, 465120 on EPYC, basement queue) was still
waiting for 16-slot nodes when this was written; `table.sh check` reports it.

`bench.sh` times HMMER, `mmhm_base` and `mmhm_head` in one job on one node and checks every
run's table against the first (`table.sh bench`). Xeon Gold 6226R, 16 slots, 2026-12-09
(seconds, peak MB; HMMER at `--cpu 16`):

| workload | HMMER 16 | base 1 | new 1 | base 4 | new 4 | base 16 | new 16 |
|----------|----------|--------|-------|--------|-------|---------|--------|
| hmmsearch Pfam-A x 200 proteins | 222.6 / 47 | 49.3 / 36 | 48.1 / 34 | 17.2 / 51 | 13.9 / 50 | 7.8 / 117 | 6.2 / 111 |
| hmmsearch 10 Dfam TE models x 200 proteins | 70.3 / 228 | 79.5 / 207 | 79.1 / 238 | 29.7 / 659 | 22.8 / 614 | 12.6 / 1820 | 10.6 / 1955 |
| nhmmer 52 telomere repeats x A. thaliana (139 Mb) | 58.1 / 317 | 371.4 / 275 | 285.0 / 216 | 100.5 / 275 | 73.6 / 276 | 39.3 / 378 | 27.5 / 365 |
| nhmmer `--dna` 52 telomere repeats x Ailanthus (939 Mb) | 3,315 (`--cpu 0`, cached) | | | 785.1 / 1,811 | 666.2 / 729 | 308.0 / 2,587 | 293.7 / 1,609 |

On Ailanthus the new binary took 426.4 s / 1,025 MB at 8 threads. Both binaries stop scaling
there at about 300 s, which looks like a critical path of a few long windows (telomeric arrays)
whose Forward, Backward and domain definition run on one thread each; this wasn't profiled.

Scaling of the new binary (speed-up over one thread): Pfam-A 1, 1.97, 3.46, 5.75 and 7.79 at
1, 2, 4, 8 and 16 threads (base 1, 1.71, 2.86, 4.58, 6.35); the 10 TE models, fewer than the
threads and so each split over the targets, 1, 1.78, 3.47, 6.12 and 7.46 (base 1, 1.59, 2.68, 4.41, 6.33);
telomere repeats x Arabidopsis 1, 1.94, 3.87, 6.75 and 10.38 (base 1, 1.96, 3.70, 6.09, 9.45).
HMMER's hmmsearch is slower at 16 threads than mmhm on one here: its threads split each query's
targets, and 200 targets don't pay for the hand-offs.

Memory: for a genome larger than a few hundred Mb, nhmmer now holds a few 16 Mb segments
instead of the genome (Ailanthus: 729 MB against 1.8 GB at 4 threads, 1.6 GB against 2.6 GB at 16; the rest is
per-thread matrices, below). On Arabidopsis the segments, the reader's buffers and
the per-thread allocator arenas come to about what the genome took (216-365 MB). The large
per-thread figures (TE models in hmmsearch, rRNA models in nhmmer: 4.1 GB at 16 threads for
barrnap x organelles, HMMER `--cpu 0` 292 MB) are the Forward/Backward and domain-definition
matrices each thread keeps for models of thousands of nodes; they are as before.

## hmmscan

`mmhm hmmscan [options] <hmmdb> <seqfile>` is HMMER's `p7_SCAN_MODELS` pipeline: the queries
are sequences, the targets models, and `--tblout`/`--domtblout` are byte for byte HMMER 3.4's
(apart from the trailer's option/dir/date lines and, by default, the `#mm` provenance line).
`-A` and `--pfamtblout` are refused, as in mmhm hmmsearch; `--qformat` takes only `fasta`.

### What HMMER does with the pressed files, and what mmhm does instead

HMMER reads the pressed database (`.h3m/.h3f/.h3p/.h3i`) once per query: for each model,
`p7_pli_NewModel` (models seen + 1 is the pipeline's Z unless `-Z`; the bias filter takes the
model's composition, `p7_bg_SetFilter(M, compo)`), the length set to the query's, MSV and the
bias filter on the `.h3f` part, and only then the rest of the profile (`.h3p`) and
`p7_pli_NewModelThresholds`. mmhm reads none of these files and writes none: it parses the
`.hmm` text once (or reads its own cache, below), configures every model (`Profile::config` at L = 100, where hmmpress uses
400: every length-dependent value is set again per query) and keeps it in memory; the queries
are streamed in blocks of 512 (or 128 k residues). What depends on the pressing is kept:

- a database hmmpress would refuse (a parse error anywhere, models of two alphabets, no models)
  fails before any output;
- with `--cut_ga/tc/nc`, a model without that cutoff fails only when a query passes its bias
  filter ("GA bit thresholds unavailable on model X"): the queries before it are written, no
  trailer (case s19);
- the pipeline's Z for model i is i + 1 (what `p7_pli_TargetReportable` sees), the final
  threshold's the number of models; with a cutoff, hits are flagged by their own model's
  cutoffs as they are found and `p7_tophits_Threshold` only counts;
- `--domtblout`'s tlen is the model's M and qlen the query's length.

### The pipeline core

`pipeline/search.rs` is split so both programs share it: `Model` (the configured side: striped
profile, filters, E-value parameters, thresholds, name, and for hmmscan the model's index,
accession, description and missing cutoff) and `Work` (one thread's matrices, domain
definition, hits and per-target counts). hmmsearch is unchanged (all its goldens pass); hmmscan
(`pipeline/scan.rs`) holds a `ScanModel` per model and a `Work` + `Bg` per thread.

Per block, the models are cut into runs of consecutive models of about equal nodes, 32 runs per
thread (`TASKS_PER_THREAD`); a task is one run against the whole block, model by model (the
model's vectors stay in cache across the queries). Runs are joined in model order, so hits,
ties and errors come out as in HMMER's loop: the first query that fails wins, and its error is
the first model's. A database with fewer models than 4 per thread is copied (while the copies
fit in 1 GiB) and the block split between the copies.

### Speed and memory, and what was done about them

- Loading: the reader parses the next 512 models while the pool configures the batch before.
  Pfam-A (1.88 GB text, 24,736 models): 26.6 s -> 19.0 s on one thread, 9.9 s -> 4-6 s on
  eight (a shared Intel Broadwell server). Parsing (`probs_into`, 19 %) and configuring (`convert`,
  `config`, `expf`, the AVX2 profile: 36 %) are spread evenly over the threads (perf).
- Memory: a striped profile carries arrays the protein pipeline never reads; a `ScanModel`
  drops the float Forward parameters (`rfv`, `tfv`: the kernels read `rf4`, `tf4`) and, when the
  filters have AVX2 vectors of their own, the byte and word scores. Pfam-A held whole: 2.82 GB
  -> 1.52 GB (HMMER: 13 MB, as it reads the pressed files per query).
- Length: `p7_oprofile_ReconfigLength` and `p7_bg_NullOne` depend only on the query's length
  and constants every model shares (scales, `nj`), so `Model::set_length` works them out once
  per query (keyed on all of them) and copies them into each model (no logs per model).
- Scheduling: with 8 runs per thread a few models with many hits held up each block (Pfam-A x
  2,000 ORFs at `--cpu 16`: 8.9 s; 32 runs: 5.3 s; 128: 5.9 s; blocks of 4,096 queries: 5.1 s
  with more memory). A bug found on the way: `chunk_bounds` stopped cutting when nearly as many
  runs as models were asked for, so 248 models ran as one task (regression test
  `chunk_bounds_gives_the_runs_asked_for`).
- Loading was still a quarter of a one-thread Pfam-A run over 200 proteins and half or more of a
  16-thread one (farm table below): hence the cache, next.

### The cache: `mmhm hmmpress` (decided 2026-12-09)

`mmhm hmmpress [-f] DB.hmm` writes one file, `DB.hmm.mmhm`, next to the database (not HMMER's
four: the team's file-count quota); `src/press.rs`. Without `-f` it refuses to replace a cache,
as hmmpress does, and it refuses what hmmpress refuses (no models, two alphabets, a format
error). It writes under a temporary name in the same folder and renames into place, so a
reader sees the old cache or the new one, never part of one; it checks the source didn't change
while it was read. No provenance line: it is a binary index, not output.

What to cache was measured first (`examples/bench_scan_load.rs`, Pfam-A, one thread, on
a shared Intel Broadwell server): parsing the text 17.8 s, `Profile::config` 3.4 s, `OProfile::convert` 5.0 s,
`Filters::new` 1.4 s. All but the last are length-independent, so the cache holds each model as
parsed and, for a protein database, hmmscan's striped profile (`scan_profile`: local multihit at
L = 100, then convert; without `rfv`/`tfv`, which a `ScanModel` drops). Loading it reads the
records, checks them and builds only the filters' AVX2 vectors (which depend on the CPU and
`MMHM_SCALAR`). A DNA database's cache holds the models only: nhmmscan reads them from it (`press::load_models`) and configures them its own way.
As with HMMER's pressed files, the striped values are those computed where the database was
pressed (the same glibc `log`/`exp` on every farm node).

Layout: a 72-byte header (magic `MMHMCACH`, format version 2, flags, the source's size, mtime,
alphabet, mm-io's quick fingerprint: xxh3-64 of the size and the first and last MiB; models; the
index's offset; xxh3-64 of those 64 bytes), then per model a record: length, xxh3-64 of the
payload, payload (the model's fields, small ones first, floats as their bits, little-endian;
then the striped profile); then the index: each record's offset and their xxh3-64, ending the
file. Loading reads runs of 64 records with one positioned read per task, in parallel. A cache
is used only if the header and index are intact, the file ends where the index says, the header
names the source as it is now, and every record's checksum holds; otherwise the scan
parses the text and warns once ("cache DB.hmm.mmhm is out of date or unreadable; parsing DB.hmm;
rerun mmhm hmmpress -f"). `--no-cache` parses the text without looking.

API: `press::press(db, force)`, `press::load_models(db, use_cache) -> (Vec<Hmm>, LoadedFrom)` (for
nhmmscan, which isn't wired to it yet), `ScanDb::open(db, opts, use_cache)` (hmmscan),
`press::load_cached` (checks). Tests: `tests/press.rs`, `tests/scan.rs` (`tests/data/README.md`).

On the farm (`scan_ref/cache_prep2.sh`, LSF 582021, EPYC 7713, 16 slots, one node; caches
just written, so both the text and the cache are in the page cache):

| | from the text | from the cache |
|---|---|---|
| `mmhm hmmpress` Pfam-A, `--cpu 0` / `16` | | 16.0 s / 6.3 s, 152 / 181 MB peak |
| size | 1,878.8 MB (`Pfam-A.hmm`) | 2,116.7 MB (`Pfam-A.hmm.mmhm`, x 1.13) |
| loading Pfam-A, `--cpu 0` | 12.2 s | 3.1-3.7 s |
| loading Pfam-A, `--cpu 16` | 2.4-2.6 s | 1.7-1.9 s |
| Pfam-A x 200 proteins, `--cpu 0` / `16` | 39.6 s / 5.1 s | 32.3 s / 4.5 s |
| Pfam-A x 2,000 ORFs, `--cpu 0` / `16` | 46.9 s / 6.4 s | 42.9 s / 4.9 s |

(Loading twice each; peak memory 1.47-1.73 GB either way.) What was tried on the way, on
another node (LSF 579895): the first format, read record by record on one thread, loaded in
2.8-3.6 s at `--cpu 0` but 3.0-3.2 s at `--cpu 16`, no better than the text (2.8-3.3 s): hence
the index and the parallel reads. A cache of the parsed models only (782 MB) loaded in 11.0-11.6
s at `--cpu 0` (configuring is most of it) and 2.7-3.2 s at `--cpu 16`: the striped profiles
pay.

Checks: `cache_roundtrip` (dev/cache_cmp.rs) found Pfam-A's 24,736 models and 24,736 striped
profiles, the Pfam part's 248 and the TE models' 172 identical to the text's, field by field and
bit for bit (both formats). The 10 farm cases (`run3.sh`, HMMER at `--cpu 16`, mmhm from the
cache at `--cpu 0, 4, 16`, a stale cache failing the run): LSF 579897 (format 1, adacde3) 60
of 60 tables identical to HMMER's; LSF 582022 (format 2, dff2789) 60 of 60, with no stale-cache
warning; there mmhm's eight Pfam-A cases took 2.2–6.0 s at `--cpu 16` from the cache, HMMER's 80–1,243 s
at `--cpu 16` (all on one 16-slot node each). The
cached and text runs above gave identical tables (1,396/1,994 and 1,977/3,117 rows).

### Farm checks and timings

In `WORK/scan_ref/`, `run2.sh BIN` (an LSF array
over `cases.txt`) runs HMMER 3.4's hmmscan at `--cpu 0` on the database pressed there, then the
frozen mmhm loading the database alone (an empty query file) and searching at `--cpu` 0, 4 and
16, all on one node with `MM_NO_PROVENANCE=1`, and compares `--tblout` and `--domtblout` byte for
byte apart from the trailer's option/dir/date lines; `table.sh mmhm_scan_v3` summarises it.
Queries: 200 TE proteins (`prot200.fa`), 2,000 and 20,000 Prodigal ORFs sampled from a nettle
assembly's proteins (with `*` and Prodigal headers), 110 plant TERT regions.

- LSF 560015 (bce9c91, the first binary): cases 1-10 identical at all three thread counts (60
  comparisons).
- LSF 565423 (52d80f5, the final binary; EPYC 7713, 16 slots): cases 1-10 identical at all three
  thread counts, 60 comparisons, 39,902 `--tblout` and 54,695 `--domtblout` rows. Case 11
  (20,000 ORFs x Pfam-A, LSF 565425, long queue) was still waiting for a node when this was
  written; `table.sh mmhm_scan_v3` reports it.

Seconds / peak MB (one node per row; nodes are shared, so compare within a row; "load" is
mmhm's loading alone, at 1 / 4 / 16 threads):

| case | rows tbl / dom | HMMER `--cpu 0` | mmhm 1 | mmhm 4 | mmhm 16 | load (s) |
|------|----------------|-----------------|--------|--------|---------|----------|
| Pfam-A x 200 proteins, defaults | 1,396 / 1,994 | 208.0 / 14 | 39.0 / 1,481 | 10.2 / 1,521 | 4.3 / 1,646 | 9.7 / 3.4 / 2.1 |
| ditto, `--cut_ga` | 620 / 600 | 249.4 / 13 | 46.6 / 1,481 | 12.2 / 1,523 | 5.8 / 1,645 | 12.1 / 4.5 / 3.9 |
| ditto, `-E 100 --domE 100` | 1,477 / 2,228 | 175.7 / 13 | 35.9 / 1,481 | 9.7 / 1,526 | 4.5 / 1,642 | 10.5 / 3.4 / 2.3 |
| ditto, `-Z 1000 --domZ 50 --nonull2 --nobias` | 5,648 / 11,420 | 239.1 / 36 | 59.3 / 1,538 | 18.8 / 1,663 | 6.7 / 1,998 | 17.9 / 4.0 / 3.0 |
| Pfam part 1 (248 models), `--max -E 1e6 --domE 1e6` | 25,175 / 30,435 | 43.2 / 19 | 26.6 / 130 | 7.0 / 191 | 3.0 / 392 | 0.3 / 0.1 / 0.1 |
| Pfam-A x 2,000 ORFs, defaults | 1,977 / 3,117 | 848.4 / 15 | 52.1 / 1,481 | 12.9 / 1,507 | 5.7 / 1,652 | 13.0 / 3.8 / 2.6 |
| ditto, `--cut_ga` | 479 / 509 | 917.8 / 14 | 50.2 / 1,481 | 13.2 / 1,506 | 7.2 / 1,653 | 11.3 / 3.5 / 3.5 |
| ditto, `-E 1e-5 --domE 1e-5` | 494 / 560 | 868.5 / 16 | 42.9 / 1,481 | 12.0 / 1,509 | 5.2 / 1,652 | 9.7 / 3.5 / 1.9 |
| Pfam-A x 110 TERT regions | 350 / 575 | 109.1 / 6 | 25.4 / 1,481 | 8.5 / 1,483 | 5.0 / 1,485 | 13.5 / 4.6 / 4.3 |
| 172 TE models x 200 proteins, `-T 20 --domT 10 --incT 25 --incdomT 12` | 2,286 / 3,257 | 82.7 / 129 | 55.3 / 399 | 16.8 / 1,104 | 6.5 / 2,876 | 0.9 / 0.3 / 0.3 |

On one thread mmhm is 4-5 times faster than HMMER against Pfam-A with 200 proteins and 16-20
times with 2,000 ORFs (HMMER reads the pressed database again for every query), and 1.5-1.6
times on the `--max` and TE cases, where Forward/Backward dominate. Against Pfam-A, loading is
a quarter of a one-thread run and half or more of a 16-thread one. The first binary (bce9c91,
before the memory, loading and scheduling changes) took 42.5 / 12.1 / 7.3 s and 2.75-2.91 GB on the Pfam-A
defaults row and 58.0 / 15.5 / 9.3 s on the 2,000 ORFs. Memory is the database (1.48 GB for
Pfam-A) plus each thread's matrices: the TE models' thousands of nodes make those large (2.9 GB
at 16 threads), as in hmmsearch.

## nhmmscan

`mmhm nhmmscan [options] <hmmdb> <seqfile>` searches each query sequence against every model of
a DNA/RNA database (`src/pipeline/nhmmscan.rs`, on nhmmer's code). The `.hmm` text is read
(every model held in memory, configured once); no pressed file is read or written, while HMMER
needs `hmmpress` first. Its `--tblout` is HMMER 3.4's byte for byte, apart from the trailer's
option, directory and date lines and the `#mm` provenance line.

### What HMMER's nhmmscan does, and mmhm with it

Read from `nhmmscan.c` and `p7_pipeline.c`, and each point checked against HMMER's tables:
- Each query is read whole, and each model afresh from the pressed files for each query, so
  the Forward emissions start at generation 0 for every (query, model) pair and drift as
  envelopes are rescored: first on the reverse complement (start n, end 1), then on the top
  strand. mmhm keeps each model's chain of generations (`Generations`, computed once per
  model, in parallel) and gives every pair its own place in it.
- Per model, `lnP += log((float) seq_len / (float) om->max_length)` with `seq_len` the query's
  length times the strands searched; after all models, `lnP += log(nmodels)`. Then the hits
  are sorted by model name and position, duplicates removed (`seqidx` 0 for every hit, names
  the models'), sorted by sortkey, and thresholded on `exp(lnP)` (`-Z` changes nothing in
  the table). The table's `modlen` column is the model's M, its target columns the model's.
- `--max` sets F1 0.3 (nhmmer resets it to 0.02, nhmmscan doesn't), F2 = F3 = 1, no bias
  filter. `--w_length` and `--w_beta` are checked (window length >= 4, beta in [0, 1]) and
  never used: the window length is the model's MAXL.
- The rest of a model (thresholds, so GA/TC/NC) is read only when SSV gives windows: a
  missing `--cut_ga` threshold is an error only for a query that reaches it. mmhm filters
  such a model with the stage record on and raises the same error at the same query.
- HMMER checks MAXL on the first model only; mmhm refuses a database where any model lacks it
  (the conservative choice: HMMER would use an unset max_length for the others).

### Scheduling, and why the tables don't depend on it

A batch of queries (up to 8 Mb or 4,096 records) is searched at once:
1. every (query, model, strand) call through SSV, the bias filter and Viterbi, costliest
   first;
2. each pair whose emissions can still move (null2 on, generation 0 not a fixed point): its
   calls in order, each call's windows one at a time up to the first that rescores an
   envelope;
3. every other window in batches of one model in one state, on the paired parser kernels;
4. each query's hits model by model, then the post-processing above.

Step 2 is enough because of how the emissions move inside one call: the emissions are
captured at the call's start, and every revert installs the generation computed from them. So
once a call has rescored an envelope, every later window of that call sees the same next
generation, and those windows don't depend on each other. They join the batches in an "after
rescore" state (`State = (generation, rescored)`). A pair's generation moves at most once per
call, so it stays below 3. `nhmmscan_schedules_match_whole_calls` checks the batched and the
one-at-a-time schedules against every call scored whole in HMMER's order (hits, envelopes, bit
scores, lnP and the pipeline counts, at five settings).

Batches hold up to 8 windows and at most 2^25 residue x node cells (`TASK_COST`), so a big
model's windows spread over the threads. Filters, serial pairs and batches are taken
costliest first, one at a time (`par_bridge`): `par_iter` over a sorted list gave one thread
a block of the costliest. One plastome x the 114 oatkDB plastid families (Broadwell): 4
threads 26.5 s -> 12.3 s, 16 threads 15.9 s -> 7.3 s. Before that, the tail at 16 threads was
two batches of 7 and 6 windows of one M = 5,822 family taking 11 s and 8.6 s. The first commit,
which scored a pair's calls whole until the emissions reached their fixed point, took 30.7 s at
4 threads (HMMER 30.3 s).

What is left: per core, the same kernels as nhmmer (see "Forward/Backward speed"). On one
thread mmhm is about level with HMMER on rRNA models (barrnap x organelles 259.2 s, HMMER 257.0
s; the first commit took 271 s), and up to 9% slower on a single mitogenome, where most of the
work is a few pairs' first windows. nhmmscan pays more of the kernel gap than nhmmer does,
because every pair restarts at generation 0 and its first windows run alone. The envelopes of models of thousands of nodes are too big for
the envelope batches (2^20 cells), so they run on the single 4-lane kernels. At 16 threads
the wall time is one big model's chain: its serial windows, then its costliest window. Ideas
not tried: score the serial windows of different queries against one model together
(`score_windows` treats a batch as consecutive windows of one call, so this needs a "fresh
call per window" entry point), and run steps 2 and 3 as one queue (about 12% at 16 threads
on the plastome, nothing at 2).

### Farm comparison

`WORK/nhscan_ref/` (`run.sh`, `cases.txt`,
`table.py JOBID`; the pressed databases were deleted afterwards). Each case runs in one LSF job
on one node: HMMER 3.4's nhmmscan at `--cpu 0` (the reference table), then at 4 and 16 (2 as
well for poa's cases), then mmhm at the same thread counts with `MM_NO_PROVENANCE=1`, and the
binary before it (`run.sh BINARY full BEFORE`). Every table is compared byte for byte with
HMMER `--cpu 0`'s, apart from the trailer's option, dir and date lines. `sets.sh` runs the
memory budget sweep below.

Inputs:
- poa's oatkDB families: `viridiplantae_mito_v20250217` (76 models, M up to 3,681) and
  `viridiplantae_pltd_v20260928` (114 models, M up to 6,886).
- barrnap's 17 rRNA models, with repeated names and accessions given `_2`, `_3`... so that
  hmmpress takes them.
- The telomere survey's 52 repeat models.
- Queries: 27 mitochondrial contigs (8.7 Mb) and 22 plastid contigs (3.3 Mb) from
  `nhmmer_ref/in/org.fa`, all 49 together (`org.fa`), three mitogenomes for `--max`, and
  Arabidopsis pieces (two 1.5 Mb chromosome ends; 1 Mb for `--max`).

poa runs `nhmmscan --cpu 2 --tblout X family.fam contig.fa` per organelle genome:
`poa_mito` is one mitogenome (Acaena ovalifolia, 365 kb) against the mito families,
`poa_pltd` one plastome (156 kb) against the plastid families.

Final binary 5bbd668 (HEAD differs only in `--help` text), LSF arrays 595996 and 602664 (the
three tRNA-repeat cases, resubmitted with less memory so they would start), all on EPYC 7713
nodes; "before" is 736a26d, without the memory budget, on the same node at the same thread
counts. 102 table comparisons, all IDENTICAL: 38 of mmhm (about 94,000 rows), 38 of 736a26d
and 26 of HMMER's threaded runs against its own `--cpu 0`. Seconds / peak GB (one node per
case, so compare within a row; some nodes ran a case 10-40% slower at one thread than array
569161's did):

| case | rows | HMMER 0 | before 0 | mmhm 0 | HMMER 2 | before 2 | mmhm 2 | HMMER 4 | before 4 | mmhm 4 | HMMER 16 | before 16 | mmhm 16 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| poa_mito | 447 | 12.5 / 0.33 | 14.6 / 0.49 | 13.6 / 0.59 | 6.4 / 0.44 | 7.5 / 0.87 | 7.1 / 0.69 | 4.3 / 0.63 | 3.7 / 1.14 | 3.8 / 0.96 | 3.2 / 1.12 | 3.0 / 1.99 | 2.7 / 1.64 |
| poa_pltd | 272 | 24.2 / 1.06 | 33.7 / 1.34 | 32.3 / 1.33 | 20.9 / 1.83 | 18.3 / 2.19 | 17.7 / 2.32 | 20.2 / 2.40 | 9.1 / 3.04 | 10.2 / 2.50 | 18.0 / 3.35 | 6.6 / 6.38 | 7.4 / 4.55 |

| case | queries x models, options | rows | HMMER 0 | before 0 | mmhm 0 | HMMER 4 | before 4 | mmhm 4 | HMMER 16 | before 16 | mmhm 16 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| mito_def | 27 mito x 76 | 9991 | 251.9 / 0.39 | 268.0 / 0.72 | 320.6 / 0.75 | 101.7 / 0.81 | 90.1 / 1.91 | 87.9 / 1.67 | 74.0 / 1.47 | 24.8 / 7.09 | 33.2 / 3.60 |
| mito_max | 3 mito x 76, `--max` | 1131 | 198.4 / 0.38 | 221.4 / 0.64 | 226.9 / 0.72 | 58.5 / 0.68 | 62.6 / 1.51 | 63.7 / 1.62 | 26.0 / 1.35 | 21.8 / 3.46 | 21.1 / 2.92 |
| mito_crick | 27 mito x 76, `--crick -E 1` | 3977 | 145.8 / 0.37 | 164.0 / 0.73 | 156.2 / 0.69 | 61.0 / 0.70 | 40.7 / 2.05 | 49.3 / 1.33 | 41.8 / 1.28 | 14.2 / 6.16 | 18.9 / 3.40 |
| pltd_def | 22 pltd x 114 | 6392 | 428.9 / 1.08 | 500.2 / 1.49 | 500.4 / 1.48 | 278.4 / 2.52 | 134.8 / 5.06 | 150.4 / 3.05 | 266.6 / 3.74 | 49.3 / 19.40 | 69.9 / 6.57 |
| pltd_ZE | 22 pltd x 114, `-Z 1000 -E 100` | 6783 | 415.4 / 1.08 | 537.8 / 1.49 | 504.8 / 1.49 | 287.1 / 2.52 | 165.7 / 5.14 | 167.1 / 2.92 | 271.1 / 3.74 | 55.7 / 18.56 | 67.5 / 6.34 |
| rrna_def | 49 organelle x 17 rRNA | 2125 | 282.9 / 0.30 | 388.8 / 0.55 | 390.2 / 0.60 | 112.5 / 0.98 | 109.6 / 1.83 | 111.7 / 1.22 | 89.6 / 1.24 | 34.0 / 6.06 | 50.6 / 3.19 |
| rrna_max | 1 pltd x 17 rRNA, `--max` | 52 | 27.8 / 0.27 | 36.5 / 0.45 | 37.2 / 0.53 | 11.8 / 0.66 | 12.4 / 1.43 | 11.7 / 1.06 | 9.5 / 1.11 | 5.5 / 3.37 | 5.3 / 2.44 |
| tr52_def | 3 Mb Arabidopsis x 52 | 4 | 13.0 / 0.03 | 6.3 / 0.09 | 6.8 / 0.09 | 3.7 / 0.05 | 1.8 / 0.11 | 1.6 / 0.12 | 2.2 / 0.08 | 1.1 / 0.16 | 1.1 / 0.19 |
| tr52_max | 1 Mb x 52, `--max -E 10` | 4 | 182.0 / 0.07 | 188.5 / 0.17 | 143.2 / 0.18 | 39.5 / 0.13 | 38.7 / 0.21 | 34.9 / 0.30 | 15.1 / 0.20 | 14.7 / 0.47 | 13.2 / 0.60 |
| tr52_crick | 3 Mb x 52, `--crick -E 100` | 25 | 7.2 / 0.03 | 3.7 / 0.06 | 3.7 / 0.06 | 1.8 / 0.04 | 0.8 / 0.08 | 1.0 / 0.09 | 0.9 / 0.07 | 0.7 / 0.12 | 0.7 / 0.14 |

poa's setting, `--cpu 2`: a mitogenome 7.1 s against HMMER's 6.4 s, a plastome 17.7 s against
20.9 s. HMMER's nhmmscan hardly scales past a few threads on the plastid families (266.6 s at
16 threads for 22 plastomes, mmhm 69.9 s). Its threads take whole models, so the few families
of 5,000-7,000 nodes set the time; mmhm splits their windows.

At 16 threads the budget costs time where it bounds memory: the 22 plastomes take 69.9 s and
6.57 GB against 736a26d's 49.3 s and 19.40 GB (HMMER 3.74 GB, so 1.8x); one plastome 7.4 s
and 4.55 GB against 6.6 s and 6.38 GB (HMMER 3.35 GB, 1.4x); barrnap x organelles 50.6 s and
3.19 GB against 34.0 s and 6.06 GB (HMMER 1.24 GB, 2.6x); the mitochondrial families 2.2-2.7x
HMMER's memory, down from 4.8x. At one thread memory is as before, 1.3-3x HMMER's (3x is
0.09 against 0.03 GB on the telomere repeats).

### Memory: domain definition's matrices under a budget

The big allocations are domain definition's full Forward and Backward matrices, for regions
and envelope rescoring: 2 x (L+1) rows x 3 x ceil(M/4) x 16 bytes for a region of L residues,
1.14 GB for a full-length hit of the 6,886-node plastid family, plus up to 100 MB for the
paired envelope batches. Up to 736a26d each thread kept the largest set it had grown, and
the costliest-first order puts a window of a big family on every thread at once, so at 16
threads the 22 plastomes took 19 GB against HMMER's 3.75 GB. HMMER's threads take whole
models, so they meet the few big families one or two at a time.

Now the sets are lent from a pool (`MatPool` in `pipeline/nhmmscan.rs`, through
`longtarget::MatLender` on the workspace). A window, or a batch of windows, takes a set only
once its regions are known, reserving what its longest region can need (`matrix_need`), and
gives it back as soon as its domains are entered: its parser Forward and Backward, most of
the work, run without one, and a window that fails Forward or has no region takes none. A
taker waits while the lent sets' reservations and the idle sets would pass the budget, but
one with no other set out always proceeds, so any budget, even 0, finishes. Idle sets are
kept for reuse up to the budget, the smallest freed first. Nothing in a set carries over from
one window to the next, so the tables don't depend on the budget or on which thread waited
(`nhmmscan_schedules_match_whole_calls` includes a run on 8 threads with budget 0, where the
threads take turns with one set).

The budget is `sets` x the matrices for a full-length hit of the longest model that has
windows (a region as long as the model, or as its longest window if that is shorter), and
at least 64 MiB a thread so that short models' long repeat regions don't queue. That unit is
415 MiB for barrnap's models (M = 3,729), 1.15 GiB for the plastid families. Default sets:
max(2, threads / 4); `MMHM_SCAN_SETS=K` (or `ScanDb::mem_sets`) sets K, 0 for one set at a
time. The first version (5851fa5) lent a set for a whole pair or batch, reserved for its
longest window and held through the parser stages, with the budget in that unit: barrnap's
merged windows in mitogenomes need 1.5 GB of matrices where their regions need 0.36 GB at
most, so any budget that held rRNA near HMMER's memory starved the plastid families (array
581105 at 16 threads: barrnap x organelles 97.0 s / 4.78 GB against 736a26d's 36.9 s / 6.03
GB and HMMER's 91.1 s / 1.25 GB).

The default comes from a sweep at 16 threads (LSF array 595016, one node per row, all 24
tables IDENTICAL; seconds / peak GB; HMMER's 16-thread runs and 736a26d's from array 595996,
except the two small cases, run beside the sweep):

| case | HMMER | 736a26d | sets 1 | sets 2 | sets 3 | sets 4 | sets 6 | sets 8 |
|---|---|---|---|---|---|---|---|---|
| 22 plastomes x plastid families | 266.6 / 3.74 | 49.3 / 19.40 | 145.8 / 3.31 | 75.0 / 4.47 | 58.7 / 5.28 | 47.6 / 6.58 | 41.5 / 8.82 | 43.5 / 10.37 |
| one plastome x plastid families | 19.1 / 3.53 | | 13.0 / 2.24 | 8.6 / 3.00 | 7.7 / 3.89 | 7.4 / 4.72 | 6.1 / 6.10 | 6.2 / 7.01 |
| barrnap x 49 organelle contigs | 89.6 / 1.24 | 34.0 / 6.06 | 73.4 / 2.28 | 71.7 / 2.55 | 60.7 / 3.11 | 51.4 / 3.14 | 40.6 / 3.88 | 37.4 / 4.84 |
| barrnap x 3 mitogenomes | 3.7 / 1.01 | | 3.5 / 1.18 | 3.8 / 1.13 | 3.3 / 1.35 | 3.1 / 1.62 | 2.8 / 1.85 | 2.9 / 1.96 |

Four sets keep most of the speed on the plastomes at 1.3-1.8x HMMER's memory. For barrnap's
models the unit is small and the 64 MiB a thread floor sets the budget at 1-2 sets, so the
memory above the budget counts most: about 0.3-0.5 GB of workspaces, and glibc's per-thread
malloc arenas, which keep what freed sets leave behind (barrnap x organelles at 4 sets: 3.07
GB, 2.28 GB with `MALLOC_ARENA_MAX=2`, no slower; Broadwell). Nothing short of 1-2 sets holds
barrnap x organelles to 2x HMMER (2.5 GB), and those halve its speed. So the default is four
sets at 16 threads, scaling with the threads, and where memory is tight a job can set
`MMHM_SCAN_SETS=2` or `MALLOC_ARENA_MAX=2`. Freeing the largest idle sets first, to keep the
small ones that live in the arenas, was tried and took more (3.33 GB). Capping the arenas
from inside mmhm was timed on the farm and dropped: see "malloc arenas" below.

## malloc arenas (decided 2026-12-10)

glibc gives each thread a malloc arena of its own (up to eight per core), and what a thread
frees stays in its arena. A cap in mmhm itself, `mallopt(M_ARENA_MAX, 2)` before any thread
starts (the setting `MALLOC_ARENA_MAX=2` makes), was timed on the farm before adopting it: LSF
614036, scripts in `WORK/arena_t` (`time.sh`,
`cases.txt`). Each case ran on one node (AMD EPYC 7713) four ways, three rounds in rotating
order: no cap, `MALLOC_ARENA_MAX=2`, `MALLOC_ARENA_MAX=4`, and the cap in code. All 264 tables
were identical; the cap in code matched `MALLOC_ARENA_MAX=2` in time and memory. Medians, seconds
/ GB peak:

| case (threads) | no cap | 2 arenas (in code) | 4 arenas |
|---|---|---|---|
| nhmmer tr52 x Arabidopsis (16) | 23.9 / 0.56 | 42.1 / 0.40 | 28.7 / 0.42 |
| hmmscan Pfam-A x 2,000 ORFs (16) | 6.4 / 1.73 | 7.6 / 1.70 | 5.8 / 1.71 |
| hmmsearch Pfam-A x 2,000 ORFs (16) | 5.9 / 0.16 | 6.7 / 0.06 | 6.0 / 0.07 |
| hmmsearch te10 `--max` x 200 proteins (16) | 14.3 / 3.17 | 16.3 / 2.89 | 14.5 / 3.14 |
| nhmmer Dfam (te40) x organelles (16) | 141.9 / 11.30 | 138.4 / 10.36 | 139.0 / 10.14 |
| nhmmer barrnap x Arabidopsis (16) | 79.8 / 7.13 | 81.1 / 6.52 | 82.6 / 6.68 |
| nhmmscan barrnap x organelles (16) | 37.2 / 3.11 | 37.8 / 2.64 | 36.7 / 2.69 |
| nhmmscan 22 plastomes (16) | 44.5 / 5.86 | 44.7 / 5.56 | 44.0 / 5.86 |

Two arenas saved 3-15% of the peak and cost up to 76% of the time where threads allocate
often; four saved about as much and cost 20% on tr52 x Arabidopsis. Decision: no cap;
take the allocations out of the hot loops instead, which is what makes the threads queue for
the arenas. A job can still set `MALLOC_ARENA_MAX` itself.

## Covariance models: `ref/cmref.c` and `examples/cmdump.rs`

`cmref` is linked against Infernal 1.1.5's own build (the source tree in
`INFERNAL_SRC`: `libinfernal.a`, `libhmmer.a`, `libeasel.a`, impl_sse, gcc -O3; `ref/build_cm.sh`). `cmref config
[-g] [--max|--nohmm] [-v] MODELS.cm` reads each model, configures it as `cmsearch` does in that
mode and prints its structure, bands and every score table (`-v`: arrays in full). `cmdump` writes
the same from mmhm (`cmdump_fmt.rs`, shared with `tests/cm_ref.rs`); only Infernal's `flags`
field is masked. `ref/cm_golden.sh` makes the CM goldens in `tests/data/ref` from Infernal
(cmref and cmsearch 1.1.5): `cm_config.tsv`, `cm_scan.tsv` and `cmsearch.txt`.

    dev/ref/build_cm.sh
    target/cmref config -g --nohmm M.cm | sed 's/\tflags=[0-9a-f]*/\tflags=-/' > want.txt
    cargo run --release --example cmdump -- config -g --nohmm M.cm > got.txt
    cmp want.txt got.txt

Results:
- 2026-12-16: every Infernal 1.1 model file on the farm that could be found (120 files: Infernal's
  tutorial and testsuite, tRNAscan-SE 2's models, a telomere survey's TR models) is identical in
  all four modes (-g or local, --max or --nohmm): 480 of 480. 32 further files are in older
  formats that mmhm refuses with a message: 22 in Infernal 1.0's `INFERNAL-1` format and 10 COVE
  models from tRNAscan-SE.

`cmref scan [-g] [--max|--nohmm] [--inside] [--qdb 0|1|2] [--null3] [-T BITS] MODELS.cm SEQS.fa`
runs Infernal's scanners (`FastCYKScan`, or `FastIInsideScan` with `--inside`) over each sequence
and its reverse complement, with no bands, the tight bands (`--qdb 1`, the CYK filter's) or the
loose ones (`--qdb 2`, the final Inside's), and prints the best score and every hit with its
score's bits; `cmdump scan` does the same with `src/cm/scan.rs`.

    target/cmref scan -g --inside --qdb 2 --null3 -T -50 M.cm seqs.fa > want.txt
    cargo run --release --example cmdump -- scan -g --inside --qdb 2 --null3 -T -50 M.cm seqs.fa > got.txt

`mmhm cmsearch` itself is compared with Infernal's cmsearch on the tblout, without the trailer
(`head -n -10`), and `MM_NO_PROVENANCE=1`.

The text report (hit list, hit alignments, pipeline statistics) is compared whole, less lines 2-4
of the banner (Infernal's version, copyright and licence, where mmhm names itself) and the
`# CPU time:` line: `tests/data/ref/cmsearch_report.txt` (30 cases on tRNA5.c.cm and snR75.c.cm,
made by `ref/cm_golden.sh`) under `cargo test`, and `ref/cm_report_diff.sh` on the farm: for each of 11
calibrated model files (tRNA5 and Infernal's testsuite: 4 and 5 models per file in `4.c.cm` and
`5.c.cm`, CLEN 71 to 307) it emits 4 glocal and 4 local sequences with cmemit, embeds them in
1,000 random residues, reverse-complements every third and sprinkles IUPAC codes, then runs both
tools with 8 sets of options (local and `-g`, `--nohmm` and `--max`, `--toponly`/`--bottomonly`,
`-T`/`--incT`/`-Z`/`--incE`/`--F6`, `--acc`, `--noali`, `--textw`/`--notextw`, `--nonull3`) and
compares the reports and tables:

    bsub -J 'cmrep[1-11]' -M 3G -R 'rusage[mem=3G]' -W 12:00 -o 'cmrep.%J.%I.log' \
        "$PWD/dev/ref/cm_report_diff.sh" FROZEN_MMHM WORKDIR

Results:
- 2026-12-16, scanners: CYK and Inside, in every band set, with and without null3, local and
  glocal, are identical to Infernal's: 20 combinations with tRNA5 and minifam over the tutorial's
  10 tRNAs, and 16 over 28 random sequences of 1 to 1,200 nt (half with IUPAC codes), a tRNA
  with N, lower case and R/Y in it, and a tRNA between random flanks (`-T -50`, so every cell
  that reaches the hit reporting is compared).
- 2026-12-16, cmsearch `-g --notrunc` with `--nohmm` and with `--max` (each also with `-E 1000`):
  tRNA5.c.cm and minifam.cm against the tutorial tRNAs and the random set: 16 of 16 tables
  identical (2 to 177 rows). `boundary.fa.gz` (100,200 nt, a tRNA on the bottom strand across
  the end of the first 100,000-nt window, so two windows find it): identical with `--nohmm` (3
  rows) and `--max` (530 rows).
- 2026-12-16, genome (LSF job, 4 threads each, same node): the tutorial's *M. ruminantium*
  genome (2.9 Mb, 30 windows), `-g --notrunc -E 100`. minifam.cm `--nohmm`: 83 rows identical;
  Infernal 579 s, mmhm 1,096 s. tRNA5.c.cm `--max`: 136 rows identical; Infernal 454 s, mmhm
  480 s.
- 2026-12-16, genome again after the scanner work (c569315 without the u16 log-sum table; same
  node for both tools, 4 threads): minifam `--nohmm` 83 rows identical, Infernal 1,007 s, mmhm
  624 s; tRNA5 `--max` 136 rows identical, Infernal 578 s, mmhm 382 s. mmhm used 3.0 of its 4
  cores in the `--nohmm` run (each model's windows end unevenly). One thread on this machine:
  tRNA5 `--nohmm` on boundary.fa.gz, Infernal 6.3 s, mmhm 5.4 s; `--max` on its first 20 kb,
  Infernal 16.3 s, mmhm 9.0 s. An AVX2 build of the scanner was slower (5.75 s against 5.1 s
  for SSE on the first; the cell loops are short), so there is none.
- 2026-12-17, text report (phase D: D&C CYK alignments, `--nohmm`/`--max`, local and glocal):
  `ref/cm_report_diff.sh`, 11 model files x 8 option sets: every case identical (88 of 88; the
  two multi-model files' `--max` cases take over an hour). *M. ruminantium*, one
  thread each: local `--nohmm -E 100` (102 hits, 1,268-line report) identical, Infernal 180 s,
  mmhm 168 s; `-g --max -E 100` (136 hits, 1,677 lines) identical, Infernal 1,967 s, mmhm
  1,005 s.
- 2026-12-17, the HMM pipelines (phase B: default, `--mid`, `--rfam`, `--FZ`, `--F6`, with
  `--notrunc`): the same harness with 8 option sets of these (local and `-g`, `-T`/`--acc`,
  `--toponly`/`--bottomonly`, `-Z`, `--nonull3`, `--Fmid`, `--notextw`): 76 of 88 identical; the
  other 12 are the local searches of snR75, a model without base pairs, which Infernal searches
  with the HMM alone and mmhm refuses (in `4.c` and `5.c` every model before it is identical;
  `-g` searches snR75 with the CM, identical). These are the script's `CASES=hmm` (`refused`
  in cases.tsv). *M. ruminantium*, `-E 100`, reports and tables identical (56-59 hits).
- 2026-12-17, speed of the HMM pipelines. The Forward filter ran window by window; it now runs
  the windows of a chunk of 32 through `forward_batch` (the paired AVX2 kernel nhmmer uses, the
  same scores), which takes the D->D chains' latency off the critical path. In the HMM banded
  CM stages (`scan_hb::fill`, `align_hb::outside_align`, `optacc_align`): the log-sum table is
  taken once per matrix instead of through a `OnceLock` on every call; the loops over a child's
  (or parent's) cells run over two slices of the matrix (children come after a state, parents
  before it, except an insert state's self-loop), without bounds checks; insert states and the
  bifurcations look up each child's band and row once per j, not once per (j, d); and the
  bifurcation's k stops at d (k > d never passes its band test). The order of every sum and
  comparison is unchanged: goldens, `CASES=hmm` (76 same, 12 refused) and the genome identical.
  One thread, *M. ruminantium*, tRNA5, `--notrunc -E 100`, median of 3 on one farm node
  (user + system seconds; peak memory: Infernal 11-17 MB, mmhm 18-27 MB):

  | mode            | Infernal 1.1.5 | mmhm before | mmhm after |
  |-----------------|---------------:|------------:|-----------:|
  | local default   | 1.49           | 1.78        | 1.34       |
  | `-g` default    | 1.01           | 1.20        | 0.86       |
  | `-g --mid`      | 3.04           | 4.32        | 2.45       |
  | `--mid`         | 3.64           | 5.09        | 3.10       |
  | `--rfam`        | 0.78           | 0.82        | 0.69       |

  `-g --mid` now spends 64% in the Forward filter (Infernal 69%).
- 2026-12-17, mutation checks of the D&C alignment, the alignment display and the report
  (`dev/cm_mutate.py`: 11 one-line changes, each built and run against `tests/cm_ref.rs`): 6
  caught by the goldens (a 7th, the description width, once long names and descriptions were
  added to them). The other 5 were frozen and run through the farm differential's `--nohmm`
  and `--max` cases (10 testsuite model files, 60+ cases each), then through targets made to
  need local ends and to give ties (emitted sequences with 8-25 residues cut from the middle
  or a 15-residue A or AU run put in it, plus 300 residues of A and of AU repeat; local and
  glocal `--nohmm`, `-T` down to -5; 11 model files x 4 option sets, 1,766 hits): every
  report identical to Infernal's, for the current build and for all 5 mutants. They are:
  the EL length in `vinside` (a local end inside a V problem scored with the residues the
  state emits counted in), the order of the EL scan in `v_splitter` and in the generic
  splitter (which of equal scores wins), a local begin into the root taken only if 1 bit better, and the
  bifurcation index the display uses for a BEGR node (Infernal reuses the last BEGL's; the
  mutant takes its own). The last cannot change these models' output: both give face counts
  in the same class (0, 1, 2 or more), which is all the display uses. The others change an
  alignment only when a local end or an exact tie decides it, which none of these targets
  produced; they stay untested.
- 2026-12-17, tRNAscan-SE 2.0.12 end to end (`trnascan/`, with its README): its `--notrunc`
  cmsearch calls sent to mmhm (962d3c1) through a shim, the rest to Infernal. 61 of 61 dataset x
  mode cases gave identical outputs (505 files; poa's `-O -I --mid`, `-O -I`, `-E`, `-B`, `-A`,
  `-M`, with `--mid`/`--max`; 1,644 calls on mmhm). Whole runs 1.0-2.1x faster (`-O -I` 1.39x,
  `-B --max` 2.06x; poa's `--mid` 1.03x, a third of it Perl). The truncated-tRNA search (37
  calls) and the isotype cmscan (98) still went to Infernal.
- 2026-12-17, release check of 0.1.3 (84dc9c8, LSF 952039): `ref/cm_report_diff.sh` with every
  option set (`CASES=all`), 11 model files x 16: 164 of 176 identical, 12 refused (snR75 local),
  none different.
- 2026-12-17, release check of 0.1.3 with cmscan merged (c7c379f, mmft 0.9.0): the same
  `cm_report_diff.sh` run, 164 of 176 identical and 12 refused (LSF 962013); `cmscan_diff.sh`,
  98 of 102 identical, each also at `--cpu 4`, 4 refused (962014); and tRNAscan-SE's 17 cases
  with an isotype step, with its cmscan calls on mmhm too: 17 of 17 identical (962015-6;
  `trnascan/README.md`).


### Truncated hits (December 2026)

Without `--notrunc`, Infernal's `cm_Pipeline()` also looks for hits cut by the ends of the
target. Per window and strand it runs the standard pass (`PLI_PASS_STD_ANY`), then, where the
window holds the strand's 5' end (`have5term`), the 5' pass (`PLI_PASS_5P_ONLY_FORCE`) over
the window's first maxW residues; where it holds the 3' end, the 3' pass over the last maxW
(hits shifted back); and where it holds both and has at most maxW residues, the 5'&3' pass.
The truncated passes are skipped when no window of the standard pass got past the local
Forward filters (`nwin_pass_std_any == 0`); their residues are counted anyway (the
"re-searched" line of the statistics). `--nohmm` and `--max` never look for truncated hits.
mmhm does the same (`Plan::strand_hb` in `src/cm/search.rs`, pass by pass):

- HMM stages (`src/cm/p7filter.rs`, `src/cm/trunc.rs`): the filters (SSV to local Forward) are
  the standard pass's; the glocal Forward filter and the envelope definition use Infernal's
  truncated profiles (`cm_p7_modelconfig_trunc.c`: Rgm uniform 1/M entry, Lgm uniform exit,
  Tgm both, each with its own length model and the local Forward statistics), the Lgm score
  correction log(1/M) (and the gFwd bias computed with it, an Infernal quirk), and drop windows
  that don't reach the residue the pass forces (first for 5', last for 3'). The envelope
  definition never reconfigures a unihit profile, as Infernal (it dies on a multidomain region
  there: "unexpected failure during glocal envelope defn").
- CM stages: the pass's truncated CP9 (Lcp9, Rcp9, Tcp9) and HMM bands, `TrCYKScanHB` (the
  narrowed envelope keeps the forced end), `FTrInsideScanHB`, and the truncated optimal
  accuracy alignment (`src/cm/scan_trhb.rs`, `src/cm/align_trhb.rs`).
- Output: the alignment display follows the parse tree's modes, with Infernal's guess of the
  span of a truncated begin (`ParsetreeToCMBounds()`: `<[n]*` and `*[n]>` blocks); `--tblout`
  has the pass and truncation columns; the statistics count the re-searched residues and the
  truncated hits (and their residues, twice, as Infernal); the E-value sort breaks the last
  ties by pass, as Infernal.

`--anytrunc` (pass 5, `PLI_PASS_5P_AND_3P_ANY`: every window re-searched for hits truncated
anywhere, with HMMER's local envelope definition, `p7_domaindef_ByPosteriorHeuristics`) is
refused with a message: it is local only, tRNAscan-SE doesn't use it, and it needs the
domain definition wired into the CM pipeline with its own accounting. Infernal's developer
options `--5trunc`, `--3trunc`, `--onlytrunc` and `--trmF3` aren't offered either.

Targets: `tests/data/cm/trunc.fa` (`ref/make_trunc_targets.py`: tutorial tRNAs cut at the 5'
end, the 3' end or both, on both strands, in sequences of 20 to 199 nt, two of them 90 and 91
nt either side of maxW, one with a tRNA's tail and another's head), `trunc_long.fa.gz` (a
tRNA cut by each end of a 100,150-nt sequence, so in the first and the last window), and
`trunc_emit_tRNA5.fa` and `trunc_emit_snR75.fa` (the targets `CASES=trunc` below makes for
its models 1 and 7, kept because they catch mutants that `trunc.fa` doesn't).
`ref/cm_report_diff.sh` with `CASES=trunc` runs the HMM option sets without `--notrunc`, and
tRNAscan-SE's `-g --toponly --notextw [-T 10]`, on emitted sequences cut at either end or
both (or the tail of one and the head of another around random sequence, longer than maxW)
added to the usual targets, for the 11 model files and six of tRNAscan-SE's models
(TRNAinf-arch, -bact, -euk, -mito-vert-SerGCT, -arch-5h, -mito-vert-Cys-no-darm, indexes
12-17); cases.tsv now also has Infernal's hit count and how many are truncated.

    bsub -J 'cmtr[1-17]%6' -M 4G -R 'rusage[mem=4G]' -W 12:00 -o 'cmtr.%J.%I.log' \
        env CASES=trunc "$PWD/dev/ref/cm_report_diff.sh" FROZEN_MMHM WORKDIR

Results:
- 2026-12-17, the scanners (`TrCYKScanHB`, `FTrInsideScanHB`) against `cmref_hb scan
  --pass P` (passes 2-5, local and glocal, CYK and Inside, with and without null3, `-T`,
  `--win`): 1,728 of 1,728 dumps identical (tRNA5 and three tRNAscan-SE models on four sets
  of cut tRNAs, srp-euk and rnaseP-eubact on cut emissions), every mode (J, L, R, T) among
  the hits. The alignment (`cm_TrAlignHB`) against `cmref_hb align --pass P` on Infernal's
  own hits (`MMHM_TR_HITS`): 768 of 768 dumps identical, 30,815 alignments (2,319 by the
  TrCYK fallback) and 6,117 hits too big to align.
- 2026-12-17, cmsearch: goldens (7 tables and 10 reports without `--notrunc`) identical. Local
  matrix: tRNA5 and five tRNAscan-SE models x `trunc.fa`, `trunc_long.fa.gz`, `targets.fa`,
  `boundary.fa.gz`, `hb_targets.fa` x 12 option sets (`-g --toponly --notextw [-T 10]`, local,
  `-g`, `--mid`, `--rfam`, `--bottomonly`, `--nonull3`, `--noali`, `-Z`, `--incE`, `--F6`,
  `--FZ`): 360 of 360 reports and tables identical. `CASES=trunc` (17 model files x 10 option
  sets): 158 of 170 identical, the other 12 the local searches of snR75 that mmhm refuses
  (above; every model before it in `4.c` and `5.c` identical); 3,889 hits in the identical
  cases, 2,464 of them truncated. The first run had one more difference, in a hit that
  isn't truncated: the PP code of a local end whose residues average exactly 0.95 (`9`,
  `*`, `*`), which C rounds in double and mmhm did in float (fixed; a unit test in
  `display.rs`). The HMM-stage statistics (filters, residues searched and re-searched) were
  checked separately first, against Infernal, on the same targets: identical.
- 2026-12-17, *M. ruminantium* and short targets, one thread, median of 3 on one farm node
  (AMD EPYC 7713; user + system seconds). Every report and table identical to Infernal's.
  The `--notrunc` modes before (962d3c1) and after this work, `-E 100`:

  | mode            | Infernal 1.1.5 | mmhm before | mmhm after |
  |-----------------|---------------:|------------:|-----------:|
  | local default   | 1.27           | 1.08        | 1.04       |
  | `-g` default    | 1.01           | 0.94        | 0.96       |
  | `-g --mid`      | 3.46           | 2.69        | 2.71       |
  | `--mid`         | 4.15           | 3.58        | 3.53       |
  | `--rfam`        | 0.87           | 0.75        | 0.74       |

  With truncated hits (the default without `--notrunc`); the genome is one sequence, so the
  truncated passes run only at its ends; `pieces200.fa` is the genome in 14,687 pieces of 200
  nt and `trna20.fa` its 56 tRNA5 `-g` hits with 40 nt either side, 20 copies (1,120
  sequences), where they run on every sequence; tRNAscan-SE's call is `-g --toponly
  --notextw -T 10` with TRNAinf-arch.cm:

  | target, mode                     | hits (truncated) | Infernal 1.1.5 | mmhm  |
  |----------------------------------|-----------------:|---------------:|------:|
  | genome, local                    | 59 (0)           | 1.61           | 1.46  |
  | genome, `-g`                     | 56 (0)           | 1.15           | 1.05  |
  | genome, `-g --mid`               | 57 (0)           | 3.45           | 2.68  |
  | genome, `--mid`                  | 61 (0)           | 4.15           | 3.43  |
  | genome, `--rfam`                 | 52 (0)           | 0.85           | 0.75  |
  | genome, tRNAscan-SE's call       | 12 (0)           | 0.36           | 0.31  |
  | pieces200, `-g`                  | 60 (26)          | 1.86           | 1.81  |
  | pieces200, local                 | 60 (25)          | 2.40           | 2.30  |
  | pieces200, tRNAscan-SE's call    | 14 (7)           | 1.55           | 1.35  |
  | trna20, `-g`                     | 1,380 (260)      | 11.55          | 9.36  |
  | trna20, local                    | 1,380 (260)      | 16.55          | 14.36 |
  | trna20, `--mid`                  | 1,420 (300)      | 17.65          | 15.27 |
  | trna20, tRNAscan-SE's call       | 220 (0)          | 32.60          | 26.57 |

  Peak memory: Infernal 12-31 MB, mmhm 18-55 MB.
- 2026-12-17, mutation checks of the truncation code (`dev/cm_mutate.py`: 19 one-line changes
  in the truncated profiles, the pass loop, the envelope definition, the scanners, the
  alignment, the display and the statistics, each built and run against `tests/cm_ref.rs`):
  12 caught by the goldens as they were. The other 7 were frozen and run through
  `CASES=trunc` (17 model files x 10 option sets, against the run before the PP fix above,
  whose one difference they all share): 5 changed other cases there. The Rgm entry 1/(M+1)
  and the truncated length model's L+2 move windows across the glocal Forward threshold (6
  and 11 cases; on `tRNA.c` 30 windows pass instead of 29); the gFwd bias filter scored with
  the bias for Rgm and Lgm (Infernal leaves it out there) drops windows (38 cases); the 5'
  span guess left out changes the `<[n]*` blocks of the display (75 cases, none with tRNA5);
  the glocal L mode allowed at any first position finds other hits (51 cases). The
  differential's targets for tRNA5 and snR75 then went into the goldens (`trunc_emit_*.fa`,
  two reports), which catch 4 of these 5: 16 of 19 are caught under `cargo test`, and the
  Rgm entry only on the farm (in `--mid` and `--FZ` cases of `4.c`, `5.c`, `tRNA.c` and a
  tRNAscan-SE model).
  Two survive everything: the pass as the last key of the E-value sort ascending instead of
  descending (it decides only between hits with equal E-value, score, sequence and start,
  which overlap removal leaves only on opposite strands), and the TrCYK fallback of the
  alignment at once instead of twice the matrix limit (cmsearch sets the limit from W, as
  Infernal does without `--mxsize`, which mmhm doesn't offer, and no hit of these models comes
  near it; the fallback itself is checked by `cmref_hb align --amx`, above: 2,319
  alignments).
- 2026-12-18, the branch merged onto 0.1.3 (2b13713), frozen and run again (LSF 7215-7219):
  `ref/cm_report_diff.sh` with every case (`CASES=all`) 164 of 176 identical and the same 12
  refused as in 0.1.3's check (its 66 cases without `--notrunc` are all `--nohmm` or `--max`,
  so this checks that nothing else changed); `CASES=trunc` 158 of 170 identical, 12 refused,
  none different (3,889 hits, 2,464 of them truncated, in the identical cases);
  `ref/cmscan_diff.sh` (then `--notrunc` only) 98 of 102 identical, each also at `--cpu 4`, the
  same 4 refused; and tRNAscan-SE with every call on mmhm, the truncated-tRNA search included,
  61 of 61 identical (`trnascan/README.md`).

## cmscan: `ref/cmscan_golden.sh` and `ref/cmscan_diff.sh`

`mmhm cmscan` (`src/cmscan_cmd.rs`, `src/cm/cmscan.rs`) searches each (query, model) pair as
cmsearch searches one model (`cmsearch_cached`), with cmscan's search space: the number of
models times the query's length, twice unless `--toponly` or `--bottomonly`, or `-Z` Mb. The
pairs of 8 queries per thread run on the pool at once; the hits are then put back in the order
serial cmscan finds them (every model's top-strand hits, then every model's bottom-strand
hits), the overlaps are marked (`cm_tophits_SortForOverlapMarkup()`, then
`cm_tophits_RemoveOrMarkOverlaps()`: the pairwise method for sets of fewer than 5,000 hits,
the per-residue one for bigger sets, as Infernal chooses; they give the same marks, which the
unit test `fast_markup_marks_as_the_pairwise_one` checks, since no golden reaches 5,000 hits),
sorted by E-value and thresholded, and the report and table written. Clans (`--clanin`,
`--oclan`, `--oskip`) are ported. The database is read from its text, so it needs no
`cmpress`. Infernal's cmscan reads the pressed files, and every comparison below (Infernal on
the pressed files, mmhm on the text) is identical, so both give the same models and filter
HMMs. Per model, `SearchCache` (`src/cm/search.rs`) keeps the filter HMM with its thresholds
(rebuilt when a query's search space changes them), the CP9 HMM and the display lines. It does
not keep the `--nohmm`/`--max` scan model ((W+1)·M·24 bytes a model, too much for a database
the size of Rfam) or the work spaces (pooled, they cost 261 MB on 440 queries for no speed).

`ref/cmscan_golden.sh` makes `tests/data/ref/cmscan.txt` (22 cases, 333 kB) from Infernal
1.1.5's cmscan alone: the report without banner lines 2-4 and the `# CPU time:` lines, and the
tblout without its comment lines (the column header lines are kept). The databases are tRNA5 +
tRNA (+ snR75, without base pairs) from `tests/data/cm`, and tRNAscan-SE's TRNAinf-euk-iso and
TRNAinf-mito-mammal, whose cases `tests/cmscan_ref.rs` skips when `TRNASCAN_MODELS` does not
have them. Six cases look for truncated hits, on cmsearch's `trunc.fa` and `trunc_long.fa.gz`
(two reports, four tables). The test also runs the cases with the most hits and the truncated
ones at `--cpu 3`, checks the header's thread count, a bad
record after good queries (the queries before it are reported, as cmscan reads one at a time),
and the refusals.

`ref/cmscan_diff.sh` runs both tools on one database per array task: tRNAscan-SE's four
TRNAinf databases (22-23 models), Infernal's minifam.cm (3) and testsuite 5.c.cm (5, snR75 among
them), and mix8 (tRNA5 and 7 testsuite models, 117 to 408 residues wide). The queries are 2
glocal and 1 local cmemit emissions per model (the mature tRNAs for the TRNAinf databases,
otherwise inside 800 random residues), every third reverse-complemented, every fourth in random
flanks, some with IUPAC codes, then 5 real tRNAs, 500 random residues, a 4-residue and an empty
sequence (17 to 77 queries). The 14 option sets are tRNAscan-SE's five (`-g --mid --toponly`,
`-g --nohmm --toponly`, `-g --mid`, `-g --mid -T 10`, `-g --nohmm`, all `--notrunc --fmt 2`)
and local, `-g`, `--rfam`, `--nohmm`, `--mid`, `--fmt 1|2|3`, `-E`, `-T`, `--incE`, `--incT`,
`-Z`, `--acc`, `--noali`, `--textw`, `--notextw`, `--bottomonly`, `--F6`, `--FZ`, `--nonull3`,
`--clanin` with `--oclan` and `--oskip` (random clans); the TRNAinf databases add
`-g --max --noali`. mmhm runs again at `--cpu 4`, compared with its `--cpu 1` run. With
`CASES=trunc` (or `all`, the default; `notrunc` runs only the above) the 13 option sets with
`--notrunc` run again without it (the 11 HMM ones then look for truncated hits; the 2 `--nohmm`
ones never do) on queries made for truncated hits: each glocal emission cut at the
5' end, the 3' end or both by the ends of its sequence (a fifth to a half of it cut off; some
in random flanks on the other side, every third reverse-complemented, a few IUPAC codes), and
one sequence of two 100 kb windows with a cut emission at each end. `cases.tsv` ends with
Infernal's hits in the table and how many of them are truncated.

    bsub -J 'cmscandiff[1-7]%6' -n 4 -R 'span[hosts=1] rusage[mem=4G]' -M 4G -W 12:00 \
        -o 'cmscandiff.%J.%I.log' "$PWD/dev/ref/cmscan_diff.sh" FROZEN_MMHM WORKDIR

Results:
- 2026-12-17, differential (7 databases, 102 cases): 98 identical reports and tables, each
  also identical at `--cpu 4`; 4 refused (5.c.cm's local HMM-filtered searches, which reach
  snR75); none different. Infernal took 3,410 s over the 98, mmhm 2,805 s (one thread each).
- Found on the way, both fixed: the PP code of a local end's residues (7eb4bf7): C adds 0.05
  to the float average in double, so an average of 0.95 is '9', where mmhm had '*' (also in
  cmsearch; the `mito_q22.fa` golden); and the header's thread count (875935b): Infernal's
  `--cpu` defaults to 4 and is marked `[--cpu]` only when it differs from that, with the count
  capped at the CPUs online, in cmsearch's header as in cmscan's.
- tRNAscan-SE's isotype search on 440 tRNAs emitted from TRNAinf-euk-iso, and on *M.
  ruminantium*'s genome (2.9 Mb, 1,037 hits) against TRNAinf-arch-iso, `-g --mid --notrunc
  --fmt 2 --cpu 4`: identical. A 42,992-nt query of the 440 tRNAs in a row (`-g --mid --toponly
  -T -50 --noali`, more than 5,000 hits, so the per-residue overlap method): identical;
  Infernal 140 s, mmhm 93 s (4 threads).
- Memory: mmhm cmscan's peak does not grow with the number of queries (79.2, 79.2 and 79.8 MB
  for 440, 1,320 and 2,200 tRNAs against TRNAinf-euk-iso, one thread; Infernal 41 MB): the
  extra is the per-model caches and work spaces. A 586-nt query against TRNAinf-arch-iso
  (local, `--notrunc`) takes 431 MB in mmhm and 231 MB in Infernal; mmhm cmsearch does the same
  (425 against 232 MB), so it is the HMM-banded matrices, not cmscan.
- Speed, 2026-12-17 (d89e737's cmscan; one farm node for both tools, 3 runs each; median wall
  seconds and peak MB; every report and table identical). The isotype queries are 440 (or 29)
  tRNAs emitted from TRNAinf-euk-iso, as tRNAscan-SE searches them (`-g --mid --toponly
  --notrunc --fmt 2`; `--nohmm` instead of `--mid` in its other mode):

  | case                                          | threads | Infernal s | mmhm s | Infernal MB | mmhm MB |
  |-----------------------------------------------|--------:|-----------:|-------:|------------:|--------:|
  | 440 tRNAs x TRNAinf-euk-iso, `--mid`          | 1       | 75.6       | 58.6   | 41.5        | 79.4    |
  |                                               | 4       | 51.2       | 25.6   | 90.2        | 134.3   |
  | 29 tRNAs x TRNAinf-euk-iso, `--nohmm`         | 1       | 23.9       | 17.7   | 30.7        | 27.7    |
  |                                               | 4       | 13.3       | 10.8   | 99.8        | 62.4    |
  | *M. ruminantium* x TRNAinf-arch-iso, `-g --mid --notrunc` | 1 | 74.7 | 48.2   | 48.5        | 64.8    |
  |                                               | 4       | 36.2       | 20.6   | 129.7       | 133.8   |
  | metag-example (3 seqs) x minifam, `--notrunc` | 1       | 0.07       | 0.07   | 8.3         | 14.7    |
  |                                               | 4       | 0.06       | 0.06   | 12.0        | 19.1    |

  mmhm is 1.3 to 1.6 times faster on one thread and 1.2 to 2.0 times on four (Infernal's
  cmscan hands its threads blocks of models, mmhm (query, model) pairs). With the HMM filters it
  uses 1.0 to 1.9 times Infernal's memory (the per-model caches above, on a base of about 15
  MB against Infernal's 8); with `--nohmm`, less than Infernal.
- 2026-12-18, truncated hits in cmscan. cmscan runs cmsearch's pipeline per (query, model), and
  Infernal's scan mode sets the passes as cmsearch does, and chunks a query as cmsearch reads a
  target (100,000 residues, maxW of overlap; a chunk holds an end when it starts at 1 or ends
  at L), so the passes came with the pipeline. What is cmscan's own: the statistics in scan
  mode (residues searched per model without the re-searched ones, "Query sequences re-searched
  for truncated hits" with `(float)` residues re-searched per model, the truncated hits counted
  and their residues twice in the fraction), the pass as the last key of the E-value sort (high
  to low), and the trunc and pass columns of the tables (they were "no" and 1). Duplicate
  removal is per model in Infernal too (`cm_idx` is its first key), so cmsearch's does. Checked
  on tRNA5 + tRNA against `trunc.fa` and `trunc_long.fa.gz` with 10 option sets (default, `-g`,
  `--mid`, `--rfam`, `--toponly`, `--bottomonly`, `--fmt 1|2|3`, `--oskip`, `--notrunc`,
  `--nohmm`): all identical, 18 to 36 truncated hits a case; six of them are goldens now.
  Mutation checks (`cm_mutate.py`, the 8 `cmscan` mutants, against `tests/cmscan_ref.rs`): 7
  caught. The pass key of the E-value sort survives: it decides only between hits with equal
  E-value, score and start, which no golden has.
- 2026-12-18, the differential with `CASES=all` on 371af55 (LSF 33438, 2 cores per database):
  the 102 earlier cases again 98 identical, each also at `--cpu 4`, and the same 4 refused. On
  the queries cut at their ends, the 11 HMM option sets: 73 of 77 identical, each also at
  `--cpu 4`, 4 refused (5.c.cm's local ones, which reach snR75), none different; 18,964 hits in
  the identical ones, 15,965 of them truncated. The 2 `--nohmm` sets on those queries: 14 of 14
  identical (1,683 hits). One thread, over the 77: Infernal 1,321 s, mmhm 1,171 s; `--nohmm`
  with the two-window query 9,336 s against 5,402 s.

## Memory against HMMER and Infernal (December 2026)

Where mmhm took more memory than the reference tool. Peak RSS from `/usr/bin/time -f '%e %M'`;
each comparison ran on one node in one LSF job, the binaries alternating and each run twice;
tables compared byte for byte bar the trailer's option, directory and date lines. Scripts and
logs were in a scratch folder (not kept); the commands are below.

### cmsearch `--mid` and cmscan: one HMM-banded matrix (f725a39)

tRNAscan-SE's poa mode runs `cmsearch -g --mid --notrunc` (142 calls at 132 MB in Infernal
against 202 MB in mmhm, `dev/trnascan/calls_by_option.tsv`). Massif on that search of a 1 Mb
SINE-rich piece (LSF 768548) put 186 MB of a 268 MB heap peak in `HbMx::grow`: the HMM-banded
scanners' own matrix (128 MB) beside the alignment's Inside and Outside ones (29 MB each); and
29 MB more in the alignment's `kshadow`, an `i32` for every cell. Infernal fills one matrix,
`cm->hb_mx`, with both the scan and the alignment's Inside, and keeps `kshadow` for B states
only. mmhm now does the same: `HbWork` has no matrix of its own (the scanners fill `aw.mx`), and
`AlignWork::ksh` holds B states' cells, at `kstart[v] + cell - vstart[v]`.

`--cpu 1`, seconds / peak MB (LSF 769388, EPYC 7713; tables identical to Infernal's in every
row, `-o` reports identical to 0.1.4's):

| case | Infernal 1.1.5 | mmhm 0.1.4 | f725a39 |
|---|---|---|---|
| `cmsearch -g --mid --notrunc` TRNAinf-euk, 1 Mb SINE-rich piece (264 hits) | 11.5 / 131.8 | 8.9-10.4 / 165.6 | 8.6-9.7 / 134.3 |
| ditto, 8 Mb of the same assembly (1,171 hits) | 40.1 / 134.6 | 35.7-36.4 / 184.8 | 35.8-36.3 / 156.1 |
| ditto, 8 Mb of another assembly | 9.6 / 52.4 | 6.8-7.5 / 79.2 | 6.7-7.2 / 78.6 |
| ditto, TRNAinf-1415, Arabidopsis mitogenome (NC_037304.1) | 1.1 / 37.8 | 1.0 / 32.7 | 1.0 / 32.4 |
| `cmscan -g --mid --toponly --notrunc --fmt 2`, 440 tRNAs x TRNAinf-euk-iso | 77.1 / 41.8 | 59.2-61.4 / 80.1 | 57.3-58.9 / 62.7 |

What was left: mmhm's cmsearch read the whole target file and held it digitized, where
Infernal reads windows, so the 8 Mb pieces took 21-26 MB more than Infernal (the 1 Mb one 2.5
MB). It reads windows now ("cmsearch: the target read in windows", below). cmscan: the branch's final binary took 52.2-54.1 MB on the 440 tRNAs (LSF 770250,
cmscan's code unchanged since f725a39, which took 62.7 MB in LSF 769865); with 44 of the tRNAs
both take 24.4 MB. The rest above Infernal's 42 MB is the work spaces grown to the largest
(model, query) pair and kept, and the 22 models held configured (Infernal reads the database
again for each query, which is why it is slower).

Tried and dropped: the model reader's probability table (`exp_cache`, 4M entries, 16 MB) in
4 KB pages made on first use. Massif counts the table, but it is allocated zeroed and its
untouched pages are never resident: cmsearch's peak did not move (156.0 and 78.5 MB either
way), and Pfam-A's text loaded no faster.

### hmmscan: a large pressed database streamed (`MMHM_SCAN_STREAM`)

hmmscan held every model of the database, configured: Pfam-A takes 1.47 GB loaded, 1.5-1.7 GB
searching (HMMER reads the pressed files again for each query, in 6-36 MB). Now a cache of
more than 512 MiB of records (`stream::AUTO_BYTES`; Pfam-A's is 2.1 GB) is streamed
(`src/pipeline/scan/stream.rs`): opening it reads every record once to check its checksum,
alphabet and E-value parameters (so a damaged cache still means the text is parsed, with the
one warning, before any output); then for each block of queries the models are read in
batches of about 32 MB, each batch cut into runs of models that are tasks of their own, as the
held database's are. No task waits for the batch before to finish: the reader starts a
batch's tasks as soon as it is read, and reads the next once the models not yet searched
(`held`) leave room for it within two batches, running search tasks itself meanwhile
(`rayon::yield_now`, so one thread cannot deadlock). A sequence's hits are joined in model order
and its stage counts summed in the workspaces; a failure (a model without the `--cut_*`
thresholds asked for) ends the sequences from it on, and tasks that start after one search up
to and including the failing sequence only, so that the first model in order to fail there is
the one reported. Blocks of queries are larger when streaming (16,384 sequences or 4 Mi
residues: each block reads the cache once more). A text database, or a cache without striped
profiles, is held as before. `MMHM_SCAN_STREAM=never` holds a large cache too, `always`
streams any cache.

The first version waited at the end of each batch for its slowest task; at 16 threads that
cost 5-12% on the heavy cases (Pfam-A with `-Z 1000 --domZ 50 --nonull2 --nobias`: 5.1-5.3 s
against 0.1.4's 4.6-4.7 s; 20,000 ORFs 31-32 s against 29-30 s, LSF 769862-3), hence the
tasks without a barrier. Reading the whole cache to check it in runs of 64 records held 210 MB
at 16 threads (each worker's read buffer, kept by the allocator's arenas): runs are now about
1 MB (`run_len`), 56 MB.

Seconds / peak MB, the `scan_ref` cases (`stream_bench.sh`: 0.1.4 against the final binary
with `MMHM_SCAN_STREAM` unset, i.e. streaming, and `=never`, i.e. held; LSF 770519-20 for the
final binary, 769862-3 for the cases it did not rerun, with the first streaming version):

| case | 0.1.4 `--cpu 0` | streamed `--cpu 0` | 0.1.4 `--cpu 16` | streamed `--cpu 16` |
|---|---|---|---|---|
| Pfam-A x 200 proteins | 27.4 / 1,505 | 25.8-26.3 / 102 | 3.9 / 1,657-1,683 | 2.6-2.7 / 278-291 |
| Pfam-A x 200 proteins, `-Z 1000 --domZ 50 --nonull2 --nobias` | 39.9 / 1,563 | 37.4 / 161 | 4.7 / 2,137-2,143 | 3.7 / 741-761 |
| Pfam-A x 2,000 ORFs | 33.4 / 1,497 | 30.3 / 94 | 3.9-4.3 / 1,692-1,697 | 3.0 / 292-298 |
| Pfam-A x 2,000 ORFs, `-E 1e-5 --domE 1e-5` | 33.3 / 1,496 | 30.2 / 84 | 3.9 / 1,685-1,693 | 2.9-3.2 / 286-294 |
| Pfam-A x 20,000 ORFs (`--cpu 4` for 0) | 79.9-82.7 / 1,657-1,666 | 71.1 / 347-348 | 28.9-29.1 / 2,007-2,026 | 25.6-25.9 / 697-714 |
| Pfam-A x 200 proteins, `--cut_ga` (769862) | 27.3-28.6 / 1,503 | 25.8-25.9 / 118 | 3.4-3.5 / 1,661-1,668 | 3.0 / 358-370 |
| Pfam-A x 110 TERT regions (769862) | 12.7-19.8 / 1,464 | 11.2-11.7 / 91 | 2.0-2.3 / 1,539-1,543 | 1.6 / 206-214 |
| 172 TE models (not streamed) | 40.9 / 401 | 39.6 / 401 | 5.8-6.5 / 3,625-3,934 | 6.3-6.6 / 3,927-3,941 |

Held (`=never`) the new binary matches 0.1.4 in time and memory in every row. All 88 tables of
LSF 769862-3 (11 cases x streamed and held x `--cpu 0` and 16 x tbl and domtbl) and the
48 of LSF 770519-20 (6 cases) are identical to 0.1.4's (whose tables were HMMER's on cases 1-10,
LSF 582022; on the 20,000 ORFs HMMER's threaded tables differ in a column's width,
`docs/details.md`). Loading Pfam-A alone (an empty query file, LSF 770250): 0.1.4 2.2-2.3 s / 1,475
MB at `--cpu 0` and 1.1 s / 1,562 MB at 16; streamed 0.35 s / 11.7 MB and 0.09-0.10 s / 56 MB.
At 16 threads the rest of the streamed peak is the threads' work spaces (the held database's
1.47 GB is gone). Streaming is faster as well: one load less per run, and the reader works
while the others search.

Tests: `hmmscan_streamed_from_the_cache_matches_hmmer` (every scan case through the library
with one model to a batch, a few, and one batch, at 1, 3, 4 and 8 threads and in blocks of 1,
2 and all queries, and through the binary with `MMHM_SCAN_STREAM=always`), and
`streamed_cache_damaged_or_unconfigurable` (a flipped record byte falls back to the text with
one warning; a model without STATS lines fails with the same error held or streamed).

### hmmpress (95c492a)

`mmhm hmmpress` read, parsed and encoded 512 models at a time: 152.6 MB at `--cpu 0` on Pfam-A,
where HMMER's hmmpress takes 7.8 MB (29.9 s). It now takes 8 a thread (32 to 512): Pfam-A at
`--cpu 0` 29.6 MB, 12.5-12.7 s (0.1.4: 12.6-16.9 s); at 16 threads 81-83 MB, 4.9-5.9 s
(0.1.4: 177 MB, 4.9-5.1 s). The caches are byte-identical to 0.1.4's (LSF 769864).

### cmsearch: the target read in windows (2026-12-28)

Infernal's cmsearch reads a target file twice. `dbsize_and_seq_lengths()` reads it through
(`esl_sqio_ReadInfo()`) for the search space (its residues, times two unless `--toponly` or
`--bottomonly`) and each sequence's length; then, for each model, the file rewound (a gzipped
one reopened, so Infernal refuses a gzipped target with a file of several models),
`esl_sqio_ReadWindow(dbfp, pli->maxW, CM_MAX_RESIDUE_COUNT, sq)` gives windows of 100,000 new
residues (`CM_MAX_RESIDUE_COUNT`, infernal.h) with the last maxW residues of the window before
as context (maxW = max(W, 1.25 clen), `cm_pli_NewModel()`; at most the previous window's
length). With threads, `esl_sqio_ReadBlock()` reads blocks of such windows, the work queue
holding two blocks a thread. The search space is needed before the first window: it sets the
filters' thresholds, the final threshold and the E-values.

mmhm held the whole file, its text and then its residues digitized: 326-339 MB for the 166 Mb
nematode below, against Infernal's 10-21 MB. Now `mmhm cmsearch` reads a file as Infernal
does: `FastaStream::count` reads it once for its sequences and residues (with the parser's
errors, so a bad record stops the run before any search), and for each model it is read again
a segment of windows at a time by nhmmer's `SegmentReader` (`src/pipeline/ltstream.rs`).
`cmsearch_stream` (`src/cm/search.rs`) cuts each segment into the windows `windows()` makes of a
whole sequence and starts every window and strand as a rayon task as soon as its segment is
read, with no barrier between segments: at most four segments in flight, each of
ceil(threads / 2) windows (`StreamOpts::for_threads`; Infernal's queue holds two blocks a
thread). The windows' hits are put back in task order at the end, so nothing depends on the
order tasks finish in. Only the names and lengths of the sequences with hits are kept, and for
`--nohmm` and `--max` each hit's residues, which they align once the reported hits are known.
The residues read the second time must match the count ("the target sequence file changed
while it was searched"). stdin, and any file that isn't a regular file, is held whole as before
(Infernal refuses them), as is any target with `MMHM_CMSEARCH_STREAM=never`;
`MMHM_CMSEARCH_SEGMENT=N` sets the windows a segment (tests). `cmsearch_cached()` (cmscan's
entry) and the streamed search share `Plan::new`, `Plan::window` and `Plan::finish`. cmscan
is unchanged: Infernal's cmscan reads each query whole (`esl_sqio_Read()`, cmscan.c) and windows
it in memory, as mmhm does.

Tests: `tests/cm_windows.rs`, ten goldens of Infernal on `windows.fa.gz`
(`dev/ref/make_window_targets.py`, `dev/ref/cm_window_golden.sh`): a sequence of four windows
with tRNAs on both strands across and beside the boundaries and cut by both ends, sequences of
exactly one window and of one window and one residue, two windows of snR75 (overlap 177), short
and empty sequences; local, glocal, `--mid`, `--anytrunc`, `--hmmonly`, `-Z`, snR75 HMM-only
and CM. Each case runs as made (`--cpu 1`), on 4 threads a window a segment, on 3 threads two
windows a segment from a plain copy, from stdin and held whole. Unit tests in `search.rs`
compare `cmsearch_stream` with `cmsearch` over 1-64 windows a segment, 1, 3 and 4 threads and
1-4 segments in flight (called on a pool thread, which runs tasks while it waits), for five
option sets and `--nohmm`. All the earlier goldens on files (`boundary.fa.gz`,
`trunc_long.fa.gz` among them) now run the streamed path too.

Mutation checks (`dev/cm_mutate.py`, LSF 796546, on a copy of 7fc029d): the nine new mutants
of the windowed reading (windows' context and start, the last window, both sequence-end flags,
the hits' order, sequence lengths and numbering, the residues counted) are all caught by
`tests/cm_windows.rs`; of the 13 earlier mutants of `search.rs`, 12 are caught and the pass key
of the E-value sort survives as before.

Farm, frozen binary of ce2848f against Infernal 1.1.5: `cm_report_diff.sh` CASES=all
272, trunc 170, hmmonly 102, anytrunc 102 cases, all identical (LSF 795239-795242);
`cmscan_diff.sh` CASES=all 193, hmmonly 42, anytrunc 35, identical at `--cpu 1` and 4
(LSF 795243-795245); `cm_window_diff.sh` (new: 17 models x 5 option sets x 3 targets: a
2.45 Mb file of 43 sequences from 659 bp to 1.25 Mb, the 8 Mb of *Adonis* gzipped, the 8 Mb of
squirrel) 245 cases identical at `--cpu 1` and at `--cpu 4` a window a segment, the other 10
the gzipped target with 4.c.cm and 5.c.cm, which Infernal refuses (LSF 795246, 795335). On
the final binary (0246c96): `cm_window_diff.sh` the same 245 identical and 10 refused (LSF
800337), `cm_report_diff.sh` trunc 170, anytrunc 102 and hmmonly 102, all identical (LSF
800339, 800343, 800348).
tRNAscan-SE through links (`dev/trnascan/run_links.sh`, rows 1, 4, 5, 14, 24, 28, 29, 32-34,
36, 37): all 12 cases identical to the Infernal runs (LSF 795332-795333).

Timings (LSF 801134, one node, AMD EPYC 7713; the final binary, 0246c96; the tools in
rotating order, medians of 3; seconds / peak MB, the range of the three peaks where it differs;
every report and table identical to Infernal's). The nematode is *Acrobeloides maximus*
nxAcrMaxi1.1 (166 Mb, 8 sequences, gzipped as released, and a plain copy), also cut in pieces
of 2 kb (`mmft windows -W 2000`); the 8 Mb pieces are tRNAscan-SE's test inputs
(`dev/trnascan/make_data.sh`), searched as tRNAscan-SE's poa mode does:

| case | threads | Infernal 1.1.5 | main (df87f96) | windowed (0246c96) |
|---|---|---|---|---|
| snR75 (HMM-only) x nematode, gzipped (54 hits) | 1 | 6.64 / 10.1 | 3.77 / 329.2 | 3.46 / 18.7 |
| | 4 | 4.30 / 21.4 | 1.79 / 341.9 | 1.78 / 40.8 |
| snR75 x nematode, plain | 1 | 5.27 / 10.3 | 3.57 / 326.4 | 3.39 / 11.4 |
| | 4 | 2.55 / 21.3 | 1.88 / 326.5 | 1.72 / 15.9 |
| snR75 x nematode in 2 kb pieces (52 hits) | 1 | 5.42 / 10.7 | 4.03 / 339.4 | 3.62 / 10.9 |
| | 4 | 2.60 / 21.2 | 2.15 / 339.6 | 1.81 / 15.3 |
| `--hmmonly` tRNA5 x nematode, gzipped (8,080 hits) | 1 | 8.79 / 18.6 | 6.23 / 329.2 | 5.99 / 45.7 |
| | 4 | 4.70 / 30.5 | 2.79 / 342.0 | 2.78 / 62.4 (59-67) |
| `-g --mid --notrunc` TRNAinf-euk, 8 Mb of squirrel (1,159 hits) | 1 | 37.46 / 131.3 | 32.32 / 152.8 | 32.33 / 126.8 |
| | 4 | 13.92 / 284.5 (283-301) | 12.79 / 263.1 | 12.75 / 224.2 |
| ditto, 8 Mb of *Adonis* (23 hits) | 1 | 9.03 / 51.2 | 6.17 / 78.1 | 6.23 / 64.9 |
| | 4 | 3.15 / 100.5 | 2.62 / 121.6 | 2.61 / 103.6 |

Before 0246c96 the work spaces were kept for the run (ce2848f, LSF 795340, another EPYC node
where every tool ran a fifth faster): the squirrel at 4 threads took 302.5 MB (main 261.9), the
*Adonis* piece at one thread 55.8 MB (main 78.0); the other memory figures as above.

The two passes take no more time than main's one read and parse, at every size. What is left
above Infernal: a gzipped file costs 7 MB at one thread and 25 MB at four (mmft decodes it on
up to four threads from a memory map, whose touched pages count in the peak); many hits cost
what main's do: of the 8,080 hits' 34 MB (one thread, ce2848f on a shared Intel Broadwell server; 16.9 MB with
`-T 1000`, which keeps none), about 23 MB is the hits, 2.9 KB each against about 1 KB in
Infernal (each alignment display is a dozen allocations in mmhm, one block in Infernal), and
10 MB the report's alignments, built in memory before they are written (40.4 MB with
`--noali`), where Infernal writes as it goes; and at one thread the *Adonis* piece's 65 MB
against 51 MB, the HMM-banded work spaces made again and again (below).

Work spaces: kept for the whole run, one a thread, as Infernal keeps them, they grow to the
largest envelope each thread has met, and `-g --mid` on the 8 Mb of squirrel at 4 threads took
300-334 MB, more than main's 228-298 MB, whose `map_init` dropped them with each split of its
task list (LSF 798611, one node for all). Each is now dropped after three windows (300,000
residues searched; `WORK_RESIDUES` in `search.rs`): 231-245 MB in that job, 224 MB in the
table, at the same speed; the 8 Mb in 2 kb pieces 246-269 MB against 324-333 kept (main
241-268, Infernal 259-285). At one thread it costs 9 MB on the *Adonis* piece (65 against 56;
main 78) and saves 7 MB on the squirrel (127 against 134; main 153). A fresh work space for
every window took the squirrel at 4 threads to 226-238 MB, but doubled the time of short
sequences (snR75 x the nematode in 2 kb pieces: 7.8 s against 3.6 s at one thread, 7.0 s
against 1.9 s at four; LSF 797710).

### Not changed

nhmmscan holds every model (it does not read the cache yet); its peak is the per-thread
matrices, already under the budget of the nhmmscan section, and was not measured again here.
cmsearch's targets are read in windows now (above).

## HMM-only searches and `--anytrunc` (December 2026)

mmhm 0.1.4 refused the two searches of Infernal's pipeline it did not have: models searched
with the filter HMM alone, and `--anytrunc`. Both are in cmsearch and cmscan now.

Infernal's `cm_pli_NewModel()` searches a model with its filter HMM alone (`do_hmmonly_cur`)
with `--hmmonly`, and when the model has no base pairs (Rfam's snR75) unless the search is
glocal or `--nohmmonly`, `--max` or `--nohmm` is given. The search is then pass 6
(`PLI_PASS_HMM_ONLY_ANY`) alone, and is nhmmer's: per window, the filter HMM's local stages
with their own thresholds (`--hmmF1/2/3`, default 0.02, 1e-3 and 1e-5; the MSV bias filter on
unless `--hmmnobias`, no Viterbi or Forward bias filter; `--hmmmax` keeps only SSV, at 0.3,
and no bias filter), HMMER's domain definition on every window that passes
(`p7_domaindef_ByPosteriorHeuristics()`, overlapping domains searched again as nhmmer does),
nhmmer's score correction for the window length capped at MAXL (`om->max_length`), null2
unless `--hmmnonull2`, the threshold from `cm_p7_E2Score()` and E-values over Z/MAXL. These
are the HMM's local Forward statistics, not the CM's, so such models need no ECM lines:
cmsearch and cmscan ask for them only when a model will be searched with the CM, as
Infernal does. Hits show "hmm" in the mdl column and "-" as truncation, and their
alignments come from the domain's trace (`p7_alidisplay_Create()`: posterior codes rounded
as there, no NC line). The statistics are the HMM-only block
(`pli_hmmonly_pass_statistics()`); cmscan prints it, summed over its HMM-only models, before
the CM block, and "Total CM and HMM hits reported" when it searched both kinds. In mmhm:
`src/cm/hmmonly.rs` (the final stage, E2Score, the display), `hmmonly_windows` in
`src/cm/p7filter.rs`, `Plan::strand_hmmonly` in `src/cm/search.rs`, `HmmOnlyStats` in
`src/cm/report.rs`.

`--anytrunc` (`do_trunc_any`) replaces the 5', 3' and 5'&3' passes by pass 5
(`PLI_PASS_5P_AND_3P_ANY`) on every window: the standard pass's filters, then a local
envelope definition (Forward and Backward of the local profile, `ByPosteriorHeuristics`,
and the F5 filter on each envelope's score at the window's length, envsc + (wlen - env_len)
* log(wlen / (wlen + 3))), then the truncated CM stages with the 5'&3' profiles. Like the
other truncated passes it is skipped after an empty standard pass unless `--max`, and its
residues (every window, both strands) count as re-searched. In mmhm: `src/cm/anytrunc.rs`
and the `P5_AND_3P_ANY` arm of `Plan::strand_hb`. One quirk of Infernal's shows only in
cmscan: `cm_pli_AdjustNresForOverlaps()` takes each window's overlap off pass 5's residue
count whenever `--anytrunc` is on, also for the models searched with the HMM alone, which
run no pass 5, so with a query of more than one window the CM block's re-searched residues
are lower by the HMM-only models' overlap (`CmResult::pass5_overlap`; the golden `trio.cm
trunc_long.fa.gz --anytrunc` has it, and the first farm run below found it).

Checks:

- Goldens from Infernal 1.1.5, all additions (no line of the earlier goldens changed):
  `ref/cm_golden.sh` 5 tables and 9 reports (HMM-only searches of snR75 with the defaults,
  `--hmmmax`, the `--hmmF*` thresholds and switches, `--nohmmonly`; `--hmmonly` with tRNA5;
  `--anytrunc` on the truncated targets, one and both strands; `inner_tRNA.fa`, below),
  `ref/cmscan_golden.sh` 10 cases (trio.cm, which holds snR75, in `--fmt 2` and `3`;
  `--hmmonly` with clans; `--anytrunc` on one and on two windows; `snr_q3.fa`, three snR75
  emissions, for a report with both summaries; `met_q1.fa` with TRNAinf-euk-iso, below).
  `cm_config.tsv` also gained tRNA.c.cm's four lines
  (the fixture came after the golden was last made). The refusals left are Infernal's option
  conflicts (`--hmmonly` with `-g`, `--mid`, `--rfam`, `--anytrunc` or `--nohmmonly`,
  `--hmmmax` with `--hmmF1`, `--hmmnobias`, `-g --anytrunc`, ...), and
  `hmm_only_search_needs_no_cm_calibration` checks that snR75 without its ECM lines gives
  the same table and that `-g` then stops.
- By hand, against Infernal 1.1.5 (report and table): cmsearch with snR75 on its truncated
  emissions, `targets.fa` and `trunc.fa` (the defaults, `--notextw`, `--hmmmax`, the
  `--hmmF*` options, `--toponly -T 10`, `--bottomonly -Z 5 --incE`, and `-g`, `--mid`,
  `--rfam`, `--nohmm`, `--max`, `--notrunc`, `--nohmmonly`, which search it with the CM),
  `--hmmonly` with tRNA5 and the trio, snR75 and the trio without their ECM lines; `--anytrunc`
  with tRNA5, tRNA and snR75 on the truncated targets, `trunc_long.fa.gz`, `targets.fa` and
  `boundary.fa.gz` (with `--mid`, `--rfam`, `--toponly`, `--nohmmonly`); cmscan with trio, duo
  and snR75 databases in `--fmt 1|2|3`, with clans, `--oskip`, `--acc`, long descriptions,
  `-Z`, `--toponly` and `--bottomonly`, at `--cpu 1` and `4`: all identical.
- Farm, 2026-12-27, the branch frozen before the pass-5 overlap fix, which changes only cmscan
  with `--anytrunc` (LSF 770716-770722; reports and tables compared whole).
  `ref/cm_report_diff.sh`: `CASES=hmmonly` 102 of 102
  identical (17 model files x 5 `--hmmonly` option sets and `--nohmmonly`; 1,856 hits),
  `CASES=anytrunc` 102 of 102 (17 x 6; 3,929 hits, 2,499 of them truncated), `CASES=trunc` 170
  of 170 (4,630 hits) and `CASES=all` 176 of 176 (9,204 hits); 0.1.4 had 158 of 170 and 164 of
  176, with 12 refused (the 4 local option sets on snR75.c, 4.c and 5.c, which hold snR75).
  `ref/cmscan_diff.sh`, each case also at `--cpu 4`: `CASES=all` 193 of 193 (74,633 hits,
  15,969 truncated; 0.1.4 had 185, with 8 refused: the local searches of 5.c.cm, which reach
  snR75; one thread, Infernal 19,304 s, mmhm 12,650 s, of which the 154 cases with the HMM
  filters 3,125 s and 2,770 s), `CASES=hmmonly` 42 of 42 (7 databases x 6 option sets; 21,279
  hits; Infernal 1,870 s, mmhm 1,607 s). `CASES=anytrunc` found the overlap quirk above:
  5.c.cm's 5 cases differed in the CM summary's re-searched residues and the fractions under
  them (tables identical). After the fix (LSF 771181) 35 of 35 identical (17,205 hits, 13,723
  truncated; Infernal 3,303 s, mmhm 2,827 s).
- Mutation checks (`cm_mutate.py`: the 25 new mutants and the 5'&3' one, whose line changed;
  LSF 771188): 21 caught by the goldens as they were. Of the other 5, three led to new
  goldens: the HMM-only hits counted in cmscan's CM summary (no golden kept the report of a
  search that found hits of both kinds: `trio.cm snr_q3.fa` now); pass 5's envelopes scored
  with log(wlen/(wlen+2)), which the farm caught in 56 of 94 cmsearch and 20 of 23 cmscan
  `--anytrunc` cases (`tRNA.c.cm inner_tRNA.fa --anytrunc`, three of those targets, now); and
  a domain starting exactly where the one before it ended not searched again (`<` for
  `<=`), which the farm caught in 2 TRNAinf-euk-iso cmscan `--hmmonly` cases, 2 hits lost
  (`met_q1.fa`, the query of both, with that database now; like the other tRNAscan-SE cases
  it runs only where tRNAscan-SE's models are). Each new case was checked to fail with its
  mutant. Two survive: the Viterbi stage on under `--hmmmax` (equivalent: its threshold is
  then 1, so every window passes; it costs time only), and the score correction for an
  envelope longer than MAXL taken at MAXL (Infernal's own comment calls such envelopes
  extremely rare; none in the 144 farm HMM-only cases, which a binary with it gave identical,
  nor on simple repeats with `--hmmmax`). So 24 of 26 are caught by `cargo test`.
- Speed, 2026-12-27 (one farm node per job, both tools on it; cmsearch the median of 3 runs,
  cmscan one run; wall seconds at 1 and 4 threads and peak MB; every report and table
  identical). The nematode is *Acrobeloides maximus* nxAcrMaxi1.1 (166 Mb, 8 sequences),
  `pieces200.fa` *M. ruminantium*'s genome in 14,687 pieces of 200 nt, and the 440 tRNAs
  emissions of TRNAinf-euk-iso:

  | case                                            | hits  | Infernal s, 1 / 4 | mmhm s, 1 / 4 | Infernal MB | mmhm MB |
  |-------------------------------------------------|------:|------------------:|--------------:|------------:|--------:|
  | cmsearch snR75 (HMM-only) x nematode            | 54    | 6.34 / 2.60       | 3.89 / 1.91   | 10-21       | 326     |
  | cmsearch `--hmmonly` tRNA5 x nematode           | 8,080 | 8.33 / 3.27       | 6.92 / 2.74   | 18-30       | 326     |
  | cmsearch `--hmmonly --hmmmax` snR75 x genome    | 63    | 10.61 / 3.26      | 13.84 / 3.71  | 10-22       | 13-23   |
  | cmsearch `--anytrunc` tRNA5 x genome            | 56    | 9.29 / 3.74       | 7.75 / 3.76   | 35-100      | 57-146  |
  | cmsearch `--anytrunc` tRNA5 x pieces200         | 58    | 8.95 / 3.00       | 10.02 / 3.56  | 36-97       | 71-145  |
  | cmsearch tRNA5 x pieces200 (for comparison)     | 57    | 2.93 / 1.22       | 3.47 / 1.49   | 26-60       | 49-84   |
  | cmscan trio.cm x pieces200 (snR75 HMM-only)     | 225   | 103.9 / 110.0     | 50.1 / 21.5   | 32-68       | 50-103  |
  | cmscan `--anytrunc` trio.cm x pieces200         | 290   | 163.9 / 164.9     | 95.0 / 48.4   | 71-154      | 105-217 |
  | cmscan `--hmmonly` TRNAinf-euk-iso x 440 tRNAs  | 5,154 | 14.3 / 8.6        | 4.6 / 1.6     | 8-14        | 22-43   |
  | cmscan `--anytrunc` TRNAinf-euk-iso x 440 tRNAs | 8,582 | 4,133 / 1,468     | 3,692 / 861   | 285-727     | 488-1,082 |

  The last case has 1,236 truncated hits; pass 5 runs the truncated CM stages on nearly every
  query and model, hence the hour. mmhm's cmsearch holds the whole target in memory (as 0.1.4
  does), hence 326 MB for the nematode. Two kinds of case are slower than Infernal on one
  thread. `--hmmmax` sends every window that passes SSV at 0.3 (53% of the genome) to domain
  definition, and 43% of mmhm's time is the stochastic traceback ensemble
  (`region_trace_ensemble` in `src/domaindef.rs`, shared with nhmmer and hmmsearch), which was
  not touched here. On the 14,687 pieces the truncated CM stages take most of the time in both
  tools (mmhm: TrCYK scan and the truncated alignment's Outside and optimal accuracy; Infernal:
  TrCYKScanHB, FLogsum, TrOutside), and the case without `--anytrunc` is as far behind, so it
  is the per-target cost of the pipeline rather than pass 5; runs on a shared node vary by 20%.

## Forward/Backward without the flush where it changes nothing (December 2026)

HMMER runs Forward and Backward with the CPU's flush-to-zero on; mmhm emulates it on every
product (`mul_ftz_nn`: a multiply, a compare with `FLT_MIN` and an and-not), which costs two
instructions a product and lengthens the D->D chains. On HMMER's own benchmark (FTZ on, as
hmmsearch) f8ffc28's 4-lane kernels took 3.5-4.0 ns a cell where HMMER takes 2.5-2.9. The
software flush stays (decided 2026-12-09, above), but a plain multiply gives the same bits as
the flushing one unless the product is a positive subnormal (no operand is ever -0: the bounds
below reject models with one). So each row now takes the plain multiplies when cheap bounds
prove that none of its products can be subnormal, and the flushing ones otherwise
(`src/dp/fwdback.rs`, "Bounds"):

- Per model, cached in `OProfile::fb` (cleared by `set_rfv`): the least nonzero transition of
  each kind, and flags for the structure the bounds rely on (no tMD, tIM or local tBM zeros, no
  -0, tDD <= 1). Per residue, the least nonzero odds and whether any real node's odds is zero.
  A call with an emission table of its own (nhmmer's reparameterised envelopes) works out the
  bounds of the residues its target holds, on the stack (`Rbs`).
- Per row, Forward keeps a bound for each of M, D and I such that every cell is 0, NaN, +inf or
  at least the bound, and in local mode a bound under every real node's M cell (each gets at
  least xB tBM odds); Backward keeps xE under every M and D cell and a bound for I. A product's
  bound is a cell bound times the least transition, flushed, so a bound in the subnormal range
  becomes 0 and the row takes the flushing path. Rescaling carries the bounds through the
  factor.
- The D->D passes 2-4 carry only the chain values. Every 4 steps the lanes below tau, just under
  half an ulp of the least D cell they can reach, are set to 0 (adding them would round back to
  the same D, exact while tDD <= 1), and a pass ends once every lane is 0. Within the 4 steps the
  products are plain when tau x tDD_min^4 >= FLT_MIN.
- The paired kernels (`fwdpair.rs`) take the plain path for a step only if every problem in the
  registers can.

On random targets every row and every D-pass block took the plain path (a temporary counter,
4 models x L = 400, single and batched). Separately, hmmbuild's calibration now scores
`p7_Tau`'s Forward samples in batches of 32 on the paired kernels (`build/calibrate.rs`; the
same draws in HMMER's order).

### Checks

- `dp/fwdback_tests.rs` compares the kernels bit for bit (every cell, special cell and score)
  with f8ffc28's, kept test-only in `dp/fwdback_ref.rs`: `kernels_match_reference`, 1,002 cases
  (fixture models up to 300 nodes, a protein model resized to M = 1-101, DNA to M = 1-900; transitions
  perturbed eight ways across the subnormal boundary, with -0, tDD > 1 and zeros; scaled,
  zeroed and padded emission tables; tiny special transitions); `batches_match_reference`, 498
  batches of 2-9 targets through the paired kernels; `dd_rest_matches_reference`, 20,000 D-pass
  trials. The first also records each row's bounds and checks them against every cell of the
  full matrices (175,540 rows with a bound under every M cell), and, for the 107,258 rows that
  ran plain, that none of the row's products is a positive subnormal.
- `guard_tests` in `fwdback.rs` checks the guards on the bounds' structure directly: each
  broken precondition (tDD > 1, a D cell without an M->D move, an I cell without its M->I or
  I->M move, a tBM or an odds of 0, a -0) takes away the bound or the skipping that needs it.
- Mutation check (`mutants.py`: 32 hand-made mutants of the bounds, the plans, the paired
  kernels' choices and the own tables' bounds, each built and run against the tests above; LSF
  805138 and 808705): 27 caught. The 5 that survive cannot change an output: the four that never
  drop a lane in passes 2-4 (dropping only ends the passes sooner: a dropped value is under half
  an ulp of every D it could reach), and a block check over 3 steps instead of 4 (a 4th-step
  product under `FLT_MIN` is then under tau as well, since tau x tDD_min^3 >= `FLT_MIN` and tDD
  <= 1, so it rounds away exactly as the flushed 0 does).
- On 78a4d7d (LSF 805137 and 807171): `cargo test` debug and release, 162 passed and 3 ignored
  in 22 test binaries each; `MMHM_PORTABLE=1 cargo test --release`, 155 passed and 2 ignored;
  clippy on every target with no warning; fmt and `--no-default-features` clean. With the guard
  test (f573277, LSF 808705 and 809197): release 163 passed, the debug `dp::` tests pass, clippy
  and fmt clean.
- On the farm, at `--cpu 0` and `--cpu 4`, tables byte for byte apart from the trailer's
  option, directory and date lines. f5696b5 (LSF 803059): `fb_ref`'s hmmsearch cases against
  HMMER rerun on the node, 36 of 36 comparisons identical (620,400 rows); `scan_ref`'s hmmscan
  cases, 40 of 44 (189,194 rows; the 20,000-ORF case was still running); `nhmmer_ref`'s nhmmer
  cases against HMMER's cached tables, 38 of 38 run (80,434 rows) and the three stage dumps
  against `p7ref` (482,983, 57,659 and 181,049 lines); `nhscan_ref`, 24 of 24 (62,406 rows).
  3761810, whose change touches only the envelopes' own tables (LSF 805135-805136): the nhmmer
  cases, the dumps and nhmmscan again, all identical. te40 x Arabidopsis (about 13 hours over
  both thread counts) was left out of both rounds; LSF 806227 runs it on 3761810.
- End to end (below), every mmhm table and model was identical to HMMER's `--cpu 0` one (models
  DATE lines aside): 1,000 Pfam seed models, 40 DNA models from alignments emitted from the te40
  Dfam models, tr_tert's two alignments. (HMMER's own nhmmer `--cpu 4` table differed from its
  `--cpu 0` one on tr52 x organelles `--max`; mmhm's matched `--cpu 0` at both.)

### Timings

ns per DP cell, 300 random targets of 400 residues, medians of 3 alternating runs on one node
(node-14-13, EPYC 7713, LSF 803061; `examples/bench_fwdback.rs` and HMMER's `fwdback.c`
benchmark with FTZ on). "4-lane" is one problem at a time, "paired" is batches through
`fwdpair.rs` (the benchmark's paired full-matrix figures are dominated by its allocations and
left out):

| matrices | kernel | Pkinase (M 260) | rrna1 (M 1477, RNA) | tr1 (M 204, DNA) |
|---|---|---|---|---|
| parsers, Forward | HMMER 3.4 | 2.56 | 2.65 | 2.45 |
| | f8ffc28 4-lane / paired | 3.78 / 1.38 | 3.57 / 1.37 | 3.51 / 1.50 |
| | new 4-lane / paired | **2.03** / 1.19 | **1.91** / 1.25 | **2.39** / 1.31 |
| parsers, Forward+Backward | HMMER 3.4 | 4.81 | 5.36 | 4.90 |
| | f8ffc28 4-lane / paired | 8.03 / 2.85 | 7.69 / 3.01 | 7.45 / 3.27 |
| | new 4-lane / paired | **4.13** / 2.57 | **4.15** / 2.69 | **4.75** / 2.75 |
| full, Forward | HMMER 3.4 / f8ffc28 / new | 2.88 / 3.78 / **2.08** | 2.65 / 3.97 / **2.50** | 2.45 / 3.68 / **2.44** |
| full, Forward+Backward | HMMER 3.4 / f8ffc28 / new | 5.77 / 7.94 / **4.21** | 6.72 / 8.58 / **5.49** | 5.31 / 7.78 / **4.85** |

The 4-lane kernels lost 32-49% of their time and are now under HMMER's in every cell above; the paired ones,
which already hid much of the flush behind their second problem, 9-16%.

End to end (`bench.sh`, LSF 803262 and 804067: each case on one node, HMMER 3.4 once, then
f8ffc28 and f5696b5 ("new") in turn, three rounds at `--cpu 0` and three at `--cpu 4`, order
swapped each round; median seconds, peak RSS in MB at `--cpu 0`):

| case | node | HMMER | f8ffc28 | new | change | HMMER `--cpu 4` | f8ffc28 `--cpu 4` | new `--cpu 4` | change | MB f8ffc28 / new |
|---|---|---|---|---|---|---|---|---|---|---|
| hmmbuild 1,000 Pfam seeds | 12-5-3 | 117.7 | 43.4 | 30.8 | -29.0% | 31.3 | 12.8 | 8.9 | -30.9% | 42 / 43 |
| hmmbuild `--dna` 40 emitted Dfam sets | 14-13 | 15.7 | 17.4 | 13.6 | -21.8% | 5.3 | 5.8 | 4.2 | -26.6% | 47 / 57 |
| hmmsearch te10 x prot200 `--max` | 12-2-3 | 226.6 | 174.2 | 136.2 | -21.8% | 235.4 | 51.9 | 42.3 | -18.5% | 383 / 383 |
| hmmsearch te10 x prot200 `-T 20` (te_T) | 12-4-4 | 74.3 | 69.9 | 57.8 | -17.3% | 79.6 | 22.0 | 17.1 | -22.1% | 355 / 365 |
| hmmsearch Pfam-A x prot200 | 11-3-1 | 173.9 | 70.4 | 69.7 | -1.0% | 178.6 | 21.1 | 21.3 | +0.9% | 55 / 55 |
| hmmscan Pfam-A x 2,000 ORFs | 12-9 | 930.4 | 45.4 | 36.8 | (spread 37-56) | | 13.0 | 12.9 | -0.8% | 98 / 97 |
| nhmmer tr52 x organelles `--max` | 10-4-4 | 335.8 | 248.5 | 238.0 | -4.2% | 136.5 | 87.9 | 91.5 | +4.1% | 143 / 143 |

tr_tert's two alignments (hmmbuild `--dna`) take 0.1-0.2 s in every program. Where Forward and
Backward weigh most (hmmbuild's calibration, now also batched; hmmsearch on long models, whose
regions' full Forward runs on the 4-lane kernel) the time falls by a fifth to a third. Pfam-A searches with the default
thresholds and hmmscan spend little time in Forward/Backward and don't change (hmmscan's three
`--cpu 0` rounds spread from 37 to 56 s for both binaries). nhmmer `--max` scores its windows,
regions and envelopes mostly in batches on the paired kernels, which gained least; its change is
within the runs' spread. The hmmbuild `--dna` peak grew by 10 MB (models of 1,065-6,560 nodes),
most likely the calibration batch's 32 matrices (not measured apart).

The nhmmer case alone, twice more: LSF 804064 (node-13-25, f8ffc28 and f5696b5, five rounds at
`--cpu 4`, then one thread) gave medians of 68.9 and 71.6 s at `--cpu 4` and 236.4 and 245.0 s on
one thread; LSF 805134 (node-13-20, f8ffc28, f5696b5 and 3761810 in rotation) 79.5, 80.4 and 80.2
s, and 274.4, 220.5 and 248.6 s, with single runs off by up to ten times on that busy node. No
change beyond the noise, and none from 3761810 (the own tables' bounds on the stack), whose aim
was to take a per-call allocation out of the envelopes' Forward and Backward.
