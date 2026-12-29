# High-confidence filters: port against the Perl

`mmhm_trnascan::hcfilter` ports tRNAscan-SE 2.0.12's `EukHighConfidenceFilter` and
`MitoHighConfidenceFilter` (`euk_main`, `mito_main`). The port keeps the Perl's options,
messages, warnings (with their Perl line numbers), exit codes and output files. The scripts here
check that, byte for byte, against the Perl scripts in `/software/team301/tRNAscan-SE`. Neither
the filters nor these scripts use `/tmp` beyond `$TMPDIR`. Run the full comparison as an LSF job
anyway.

| file | what |
|------|------|
| `gen_hcf_inputs.py OUTDIR` | seeded synthetic `.out`/`.ss` pairs (22 sets, ~45 MB, ~10 s; deterministic) |
| `make_hcf_cases.py > hcf_cases.tsv` | the cases: `id filter source args` |
| `run_hcf.py` | runs Perl and port on each case, compares everything |
| `make_golden.py OUTDIR` | the 32 golden files of `trnascan/tests/hcfilter_golden.rs` (Perl runs) |
| `mutants.py` | mutation check: 22 one-line bugs, each must be caught |

## Cases

`hcf_cases.tsv` has 830 cases: 471 for the euk filter and 359 for the mito filter.

- 701 run on reference outputs (`ref:CASE:OUT:SS`, from `../native` tarballs). Every native case with
  an `-o` and an `-f` file goes through both filters with default options. The `--detail` cases
  also run with `-r`, `-c1 60 -m1 20`, `-e1 -1 -e2 -1`, `-e2 75 -x 80` and
  `-c1 -1 -m1 -1 -e1 -1`. The `-M` cases also run with `-r`, `-c 50` and `-c 0`.
- 125 run on the synthetic sets (`edge:NAME`), with option variants on some. These cover:
  empty input, header variants, cutoff boundaries, more than 40 copies (tertiary filter), an
  isotype with no tRNA of its type (the line-611 crash), non-numeric scores including
  Inf/NaN spellings, CRLF, no `-H` columns, `--mt`, mismatches, no Note column, 4-dash lines,
  and 51,000-row files.
- 4 run with no input. Among these 129 non-reference cases, 50 test options and errors:
  usage, abbreviations, ambiguous options, bad numbers, `+` starters, missing files and an
  unwritable output dir.

## Run

```bash
cargo build --release -p mmhm-trnascan --example hcfilter
cp target/release/examples/hcfilter bin/hcfilter.N        # freeze it
cp -r dev/trnascan/hcfilter H                              # and the harness
bq -m 4G -t 3h -J hcf_cmp -a 1-8 -- env TMPDIR=/tmp HCF_CHUNKS=8 python3 H/run_hcf.py \
   --port bin/hcfilter.N --ref /lustre/.../trnascan_port/ref --out hcf_out
cat hcf_out/results.*.tsv | awk -F'\t' '$1!="id"{print $3}' | sort | uniq -c
```

Each case runs in a fresh directory, where an `in` link points to the inputs and a link named
`EukHighConfidenceFilter` or `MitoHighConfidenceFilter` points to the script or the port. It
runs with `PATH=/usr/bin:/bin`, `LC_ALL=C`, stdin `/dev/null` and a 30-minute timeout.
Compared: exit status, stdout, stderr, the directories made, the file list and every file's
bytes. One thing is normalised: the time in the summary's `Completed Time:` line, after a check
of its form. Differing cases are kept as `hcf_out/fail/ID.tar.gz`.

## Deliberate differences from the Perl

- `-o DIR` is made with `mkdir -p` semantics directly. The Perl runs `system("mkdir -p " . $dir)`
  through a shell.
- A failed write (disk full, for example) ends the run with `Fail to write PATH` and the
  write's errno as exit status. The Perl ignores write errors.

Everything else is reproduced, including the Perl's bugs (listed in `notes/trnascan_review.md`).
For example: the tertiary filter skips the last isotype; without `-H` the ss score is read from
column 0; and an isotype with no tRNA of its type crashes at line 611 with exit 255.
