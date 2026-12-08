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
