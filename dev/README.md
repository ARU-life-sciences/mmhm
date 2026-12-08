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
    dev/ref/regen.sh                                  # rewrites tests/data/ref/{profile_dump,scores}.tsv

`scores` columns: model, sequence, L, null1 and bias-filter scores (raw bits); SSV, MSV, Viterbi
and Forward-parser filters as `status:bits` (0 ok, 16 eslERANGE = overflow, 19 eslENORESULT =
SSV undecided); then, after a successful Forward parser, the Backward parser score, whether it
chose its own scale factors (0/1), a weighted bit sum of domain decoding's btot|etot|mocc, full
Forward and Backward scores, and bit sums of the full Forward matrix, the full Backward matrix
(from row 1: HMMER writes row 0 only in debugging builds) and the posterior matrix as
`p7_Decoding(om, fwd, bck, bck)` leaves it. `p7dump` takes the AVX2 filters when the CPU has
them; `MMHM_SCALAR=1` takes the node-order ones.

`tests/profile_ref.rs` checks the fixtures against those two files (`score_pairs.txt` lists the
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
