# High-confidence filters: port against the Perl

`mmhm_trnascan::hcfilter` ports tRNAscan-SE 2.0.12's `EukHighConfidenceFilter` and
`MitoHighConfidenceFilter` (`euk_main`, `mito_main`). The port keeps the Perl's options,
messages, warnings (with their Perl line numbers), exit codes and output files. The scripts here
check that, byte for byte, against the Perl scripts of the tRNAscan-SE 2.0.12 installation in `MMHM_TRNASCAN_INSTALL`. Neither
the filters nor these scripts use `/tmp` beyond `$TMPDIR`. Run the full comparison as an LSF job
anyway.

| file | what |
|------|------|
| `gen_hcf_inputs.py OUTDIR` | seeded synthetic `.out`/`.ss` pairs (23 sets, ~45 MB, ~10 s; deterministic) |
| `make_hcf_cases.py > hcf_cases.tsv` | the cases: `id filter source args` |
| `run_hcf.py` | runs Perl and port on each case, compares everything |
| `make_golden.py OUTDIR` | the 34 golden files of `trnascan/tests/hcfilter_golden.rs` (Perl runs) |
| `mutants.py` | mutation check: 22 one-line bugs, each must be caught |

## Cases

`hcf_cases.tsv` has 837 cases: 477 for the euk filter and 360 for the mito filter.

- 701 run on reference outputs (`ref:CASE:OUT:SS`, from `../native` tarballs). Every native case with
  an `-o` and an `-f` file goes through both filters with default options. The `--detail` cases
  also run with `-r`, `-c1 60 -m1 20`, `-e1 -1 -e2 -1`, `-e2 75 -x 80` and
  `-c1 -1 -m1 -1 -e1 -1`. The `-M` cases also run with `-r`, `-c 50` and `-c 0`.
- 132 run on the synthetic sets (`edge:NAME`), with option variants on some. These cover:
  empty input, header variants, cutoff boundaries, more than 40 copies (tertiary filter), an
  isotype with no tRNA of its type (the line-611 crash), non-numeric scores including
  Inf/NaN spellings, CRLF, no `-H` columns, `--mt`, mismatches, no Note column, 4-dash lines,
  51,000-row files, and anticodons of exactly 40 and 41 copies.
- 4 run with no input. Among these 136 non-reference cases, 50 test options and errors:
  usage, abbreviations, ambiguous options, bad numbers, `+` starters, missing files and an
  unwritable output dir.

## Run

```bash
cargo build --release -p mmhm-trnascan --example hcfilter
cp target/release/examples/hcfilter bin/hcfilter.N        # freeze it
cp -r dev/trnascan/hcfilter H                              # and the harness
bsub -J 'hcf_cmp[1-8]' -M 4G -R 'rusage[mem=4G]' -W 3:00 -o 'hcf_cmp.%J.%I.log' \
   env TMPDIR=/tmp HCF_CHUNKS=8 MMHM_TRNASCAN_INSTALL=TS python3 H/run_hcf.py \
   --port bin/hcfilter.N --ref REF --out hcf_out      # REF: the native reference store
cat hcf_out/results.*.tsv | awk -F'\t' '$1!="id"{print $3}' | sort | uniq -c
```

Each case runs in a fresh directory, where an `in` link points to the inputs and a link named
`EukHighConfidenceFilter` or `MitoHighConfidenceFilter` points to the script or the port. It
runs with `PATH=/usr/bin:/bin`, `LC_ALL=C`, stdin `/dev/null` and a 30-minute timeout.
Compared: exit status, stdout, stderr, the directories made, the file list and every file's
bytes. One thing is normalised: the time in the summary's `Completed Time:` line, after a check
of its form. Differing cases are kept as `hcf_out/fail/ID.tar.gz`.

## Results (2026-12-29)

- `run_hcf.py`, release build: 837 cases, 837 compared, 0 differ. Perl took 133.9 s in all and
  the port 6.9 s. On the 51,000-row sets the Perl took 21.4 s (euk) and 8.4 s (mito), the port
  0.61 s and 0.38 s.
- `cargo test -p mmhm-trnascan`, debug and release: 11 unit tests and 3 integration tests (the 34
  golden files; a changed golden file is caught; localtime against perl under 21 `TZ` settings) pass.
- `mutants.py`: 22 of 22 mutants caught, 21 by `cargo test` and 1 (single-copy mito models) only by
  `run_hcf.py`. In the first run mutant 2 (anticodons of exactly 40 copies) survived. That led
  to the `euk_tert40` boundary set, now in the golden files.

## Deliberate differences from the Perl

- `-o DIR` is made with `mkdir -p` semantics directly. The Perl runs `system("mkdir -p " . $dir)`
  through a shell.
- A failed write (disk full, for example) ends the run with `Fail to write PATH` and the
  write's errno as exit status. The Perl ignores write errors.

Everything else is reproduced, including the Perl's bugs (listed in `notes/trnascan_review.md`).
For example: the tertiary filter skips the last isotype; without `-H` the ss score is read from
column 0; and an isotype with no tRNA of its type crashes at line 611 with exit 255.
