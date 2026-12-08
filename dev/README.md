# dev: reference checks against HMMER 3.4

These scripts compare mmhm with HMMER at a scale or with dependencies (pyhmmer) that `cargo test`
doesn't have. The pyhmmer venv is `/lustre/scratch122/tol/teams/blaxter/users/mb39/mmhm/pyhmmer-venv`
(pyhmmer 0.12.3, numpy).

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
  (`/software/team301/pfam_hmm/Pfam-A.hmm`), are identical. Two fixes came out of the Pfam
  run: numbers are read with `atof`'s prefix rule (Pfam writes `GA 21.1 21.1;`), and descriptions
  lose trailing whitespace (`esl_strchop`; 256 Pfam models have it). pyhmmer's Pfam dump is kept
  in `/lustre/scratch122/tol/teams/blaxter/users/mb39/mmhm/pfam_parse/pyhmmer.tsv`.
- The earlier note here, "mmhm 19 s against 5 s for pyhmmer", was wrong about pyhmmer: HMMER, and
  so pyhmmer, silently reads the pressed `Pfam-A.hmm.h3m` when it sits next to the text file, so
  those 5 s were a binary read. On text (a 3,000-model, 247 MB Pfam subset, on farm22-agentic1)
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

`p7ref` is linked against the reference build (`/software/team301/hmmer-3.4`: `libhmmer.a`,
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
`# Date` is written in UTC.

At scale, `/lustre/scratch122/tol/teams/blaxter/users/mb39/mmhm/search_ref/run.sh` (an LSF array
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
200 proteins on farm22-agentic1: 0.68 s on one thread, 0.21 s on four).

## Forward/Backward speed

On 25 Pfam models x 200 TE proteins with `--max` (farm22-agentic1, one thread; HMMER 5.9-6.4 s),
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
| 7a7fab1 (agentic1)                                                        | 9.1-9.3    |
| parsers of targets past the filters in batches of up to 64, two per register (agentic1) | 6.9 |
| two pairs side by side, their D-chains overlapping (agentic1)             | 6.0        |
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
4-lane kernel) is about 55% of the time (perf on te_T, agentic1).

Tried and dropped: a scaled D-chain with a periodic flush (inexact in a 2^-151 window near the
smallest normal); an integer-compare flush (no faster, and a signed compare flushes HMMER's
-NaN); retrying the raw D-chain without flushing (microcode assists, above). An exact early
exit for Backward's D passes, as Forward's, would differ from HMMER, which always runs all
three; the +0-chain exit above is exact because adding +0 changes no D.

