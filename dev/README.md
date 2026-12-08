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
- Parsing Pfam-A took mmhm 19 s against 5 s for pyhmmer, dump included. That needs work
  before hmmscan, which reads the whole file on every run.
