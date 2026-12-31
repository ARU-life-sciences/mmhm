# mmhm-trnascan: checking the port against tRNAscan-SE

The port is checked against tRNAscan-SE 2.0.12 on Infernal 1.1.5 at three levels.

| level | where | what it compares |
|---|---|---|
| unit and CLI tests | `trnascan/src/*.rs`, `tests/cli.rs` | parsers, Perl emulation (substr, numbers, getopt, errno), usage, help, refusals |
| golden tests | `tests/golden.rs`, `tests/data/golden/CASE` | whole runs of 16 corpus cases (2 again at 4 threads): every output file, stdout, stderr, exit status |
| native corpus | `dev/trnascan/native/` (repository root) | 304 cases, every file, as LSF jobs |

The filters (`src/hcfilter`) have their own harness in `dev/trnascan/hcfilter/`.

## Tests

```bash
cargo test -p mmhm-trnascan                    # unit, CLI; golden tests pass without running
MMHM_TRNASCAN_INSTALL=/opt/tRNAscan-SE-2.0.12 cargo test -p mmhm-trnascan          # with golden runs
MMHM_TRNASCAN_INSTALL=/opt/tRNAscan-SE-2.0.12 cargo test -p mmhm-trnascan --release
```

`MMHM_TRNASCAN_INSTALL` is a tRNAscan-SE 2.0.12 installation directory (the one holding
`tRNAscan-SE.conf`); the port reads the models through it. CI has none, so there the golden
tests return at once. Run the debug build too: it checks integer overflow.

The golden runs normalise only what differs between any two runs of tRNAscan-SE itself: host
names, dates, CPU times and scan speeds, process ids in temporary file names, and the user name
in the `-l` log (N1 to N5 of `dev/trnascan/native/compare_native.py`). The temporary directory
and the installation path are written `{TMP}` and `{INSTALL}` in the expected files.

Named regression tests: `ts01_empty_record_without_first_pass_finishes`,
`ts02_output_naming_an_input_is_refused`, `pid_file_cleanup_leaves_other_files` (the port's
deliberate departures), `golden_name_keys` (`--match`/`--search`), `golden_infernal_errors`
(Infernal's parse errors and Perl's `$!`), `golden_empty_records`, `golden_threads`.

## Adding a golden case

```bash
python3 trnascan/dev/make_golden.py REF_DIR CASE...    # REF_DIR: the corpus's CASE.tar.gz files
```

It writes `tests/data/golden/CASE/` from run 1 of the reference tarball and its arguments from
`dev/trnascan/native/cases.tsv`. Copy the case's input into `tests/data/` (keep inputs small),
then add CASE to a test in `tests/golden.rs`.

## The native corpus

`dev/trnascan/native/README.md` says how the reference runs were made. To check a build, freeze
the binary and run every case through it the same way, as an LSF array, then compare:

```bash
cargo build --release -p mmhm-trnascan && cp target/release/mmhm-trnascan bin/cand
bsub -J 'cand[1-304]%60' -M 3G -R 'rusage[mem=3G]' -W 4:00 -o 'cand.%J.%I.log' \
    env NATIVE_BIN=$PWD/bin/cand NATIVE_OUT=$PWD/cand dev/trnascan/native/run_native.sh
python3 dev/trnascan/native/compare_native.py compare REF_DIR cand --kind all
```

## Mutation check

```bash
python3 trnascan/dev/mutants.py COPY_OF_WORKSPACE      # as a job, MMHM_TRNASCAN_INSTALL set
```

Twelve one-line bugs in the port (the stats bar, Perl's `$!`, `--match`, legacy refusal,
Infernal's parse error, substr, the mito anticodon search, cmscan order, name-key escaping);
each should make `cargo test` fail. It edits the copy, not the working tree. Touch the copy's
sources after copying them with their times (rsync -a), or cargo may test a stale build.
Last result: 10 caught. M01 survives because it is equivalent (the loop sets the flag for every
isotype anyway); M11 (the end-of-file `$!` of the first-pass file) changes no corpus case.

## Benchmark

`dev/bench.sh` times tRNAscan-SE on Infernal, tRNAscan-SE through links to mmhm, and
mmhm-trnascan on six inputs at 1 and 4 threads; its header says what it needs. Run it as one
4-core job, so all three share a node.

## Profiling

`MMHM_TRNASCAN_PROFILE=1` prints, on stderr at the end of a run, the wall time of each kind of
search (cmsearch/cmscan options and model) with its count, the total in searches and the whole
run.
