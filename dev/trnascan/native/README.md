# tRNAscan-SE 2.0.12 reference corpus

The reference that the mmhm-trnascan port is checked against. It holds 304 cases of the stock
`tRNAscan-SE` (Perl, with Infernal 1.1.5) run on an LSF cluster, each run twice. A case's outputs are
every file it wrote, its stdout and stderr, and its exit status. The harness here also runs a
candidate (the port, or tRNAscan-SE on other engines) on the same cases and compares the two
byte for byte.

tRNAscan-SE writes temp files under `$TMPDIR`, so every run happens inside an LSF job with
`TMPDIR=/tmp` on the node, never on a shared login node. The scripts read the reference
tRNAscan-SE 2.0.12 from `MMHM_TRNASCAN_INSTALL` and the data dir from `NATIVE_DATA`.

## Files

| file | what |
|------|------|
| `cases.tsv` | the cases: `id kind dataset threads args` (kind `in` = runs on input, `refuse` = bad options, `install` = no `-c`) |
| `datasets.tsv` | `@NAME` → input path (`$DATA` = the data dir; `$MMHM_TRNASCAN_INSTALL`, `$INFERNAL_SRC`, `$TOL_DATA` and `$POA_DIR` are filled in from those variables, as for `../cases.tsv`) |
| `gen_native_data.py` | seeded synthetic inputs and configuration copies (from tRNAscan-SE's Demo and Infernal's tutorial tRNAs only) |
| `make_native_data.sh` | builds everything `datasets.tsv` names that is not used in place (a job; a few minutes) |
| `run_native.sh` | runs one case with a frozen program, writes `ID.tar.gz` |
| `compare_native.py` | `compare`, `selfcheck`, `manifest`, `rows` |

`run_native.sh` runs the program through a link named `tRNAscan-SE`. It runs from an empty run
directory where each `@NAME` is a link to its input, with stdin `/dev/null` and `LC_ALL=C`.
Every run of a case uses the same temp dir, `/tmp/tsnat.ID`. A second run of a case on the same
node waits for that dir. Placeholders in the arguments: `{CONF}` (the install's
`tRNAscan-SE.conf`, or `NATIVE_CONF`), `{DATA}`, `{GC}` (the install's `lib/gcode`). In the
`-o #` cases, `#` is tRNAscan-SE's own "default name" argument.

A tarball holds `meta.tsv` (case, expanded arguments, host, job, sha256 of the program) and,
for each run N, `runN/files/*`, `runN/stdout`, `runN/stderr`, `runN/exit` and `runN/time`
(GNU time's wall seconds and peak RSS in KB).

## Cases

There are 304 cases: 295 `in`, 7 `refuse`, 2 `install`. 297 run on 1 thread and 7 on 4. They use
65 datasets: 21 synthetic edge sets, tRNAscan-SE's Demo examples (`ex1`, `ex2`), and 42 real
genomes, organelles and extracts.

| mode | cases |
|------|------:|
| `-E` | 119 |
| `-O` (with `-I` in 76) | 76 |
| `-M mammal` / `-M vert` / others (`Mammal`, `fungi`, missing, bad) | 23 / 11 / 4 |
| `-B` / `-A` / `-G` / `-U` | 13 / 13 / 7 / 4 |
| `-E --mt`, `-B --mt`, `-A --mt` | 10 |
| mixed (`-B -A`, `-A -G`, `-U -B`, `-B -M mammal`) | 4 |
| none (defaults, `-h`, refusals) | 20 |

The output and search options covered, as `option: cases`, are:

- outputs: `-o` 293, `-f` 237, `-m` 235, `-b` 234, `-j` 234, `-a` 232, `-s` 128, `-r` 24, `--missed` 20, `-l` 11, `-F` 8;
- display and filters: `--detail` 35, `-H` 17, `-D` 1, `--brief` 1, `-y` 3, `-X` 8, `-g` 7, `-z` 5;
- input and search: `-p` 2, `-q` 1, `-d` 2, `-Q` 62, `--match` 9, `--search` 3, `--isocm` 6, `--codons` 3;
- sensitivity: `--mid` 63, `--max` 11.

Legacy options appear only as refusals or no-ops: `-L` 5, `-C` 4, `--frag`, `--ncintron`.

## Rebuild the data

```bash
bsub -J tsn_data -M 4G -R 'rusage[mem=4G]' -W 1:00 -o tsn_data.%J.log \
    env NATIVE_DATA=DIR NT_DB=NT dev/trnascan/native/make_native_data.sh
```

The real-genome inputs come from Darwin Tree of Life assemblies (`tol`/`mmft`) and a copy of
NCBI nt (`blastdbcmd`), and are not committed.

## Run the reference

```bash
H=$PWD/dev/trnascan/native        # better: a frozen copy (cp -r), as jobs read it while running
bsub -J 'tsn_ref[1-304]%60' -M 4G -R 'rusage[mem=4G]' -W 6:00 -o 'tsn_ref.%J.%I.log' \
   env NATIVE_BIN=$MMHM_TRNASCAN_INSTALL/tRNAscan-SE NATIVE_OUT=REF NATIVE_RUNS=2 "$H/run_native.sh"
python3 $H/compare_native.py selfcheck REF            # run 1 against run 2
python3 $H/compare_native.py manifest REF > REF/manifest.tsv
```

Rows with `--thread 4` need `-n 4` (`compare_native.py rows --threads 4` lists them).

## Check a candidate

```bash
mkdir -p bin && cp target/release/mmhm-trnascan bin/cand     # freeze it first
bsub -J 'tsn_cand[1-304]%60' -M 4G -R 'rusage[mem=4G]' -W 6:00 -o 'tsn_cand.%J.%I.log' \
   env NATIVE_BIN=$PWD/bin/cand NATIVE_OUT=$PWD/cand "$H/run_native.sh"
python3 $H/compare_native.py compare REF cand --kind all --tsv cand.tsv
```

This prints the first differing line of each differing file, then `N cases, M files compared,
K differ`. It exits 1 if anything differs or a case is missing. `--subst OLD=NEW` rewrites a path
in the candidate's outputs, for example a different Infernal directory. `NATIVE_INFERNAL_DIR=DIR`
runs stock tRNAscan-SE with configuration copies whose Infernal binaries are in DIR. That is the
links check, with DIR holding `cmsearch`/`cmscan` links to mmhm.

Only these are normalised, the same way in both runs (details at the top of `compare_native.py`):
N1 host names, N2 dates and times of day, N3 CPU times and scan speeds in the `-m` stats file,
N4 process ids in temp file names, and N5 the `User:` line of the `-l` log.

## Results (2026-12-29)

- Reference: all 304 cases stored, each run twice.
- Exit codes in run 1: 0 in 258 cases, 1 in 3, 2 in 6, 25 in 34, 255 in 3. Run 2 gave the same exit code in every case.
- Wall time: 9,863 s for run 1 and 9,778 s for run 2. `mrum.B_max.t1` (`-B --max` on a 3 Mb
  genome) alone took 3,229 s and 3,280 s. Peak RSS was 325 MB at most (`chunk.E_mid`).
- Nondeterminism (`selfcheck`): of 2,552 files compared, 253 differ raw and 0 after N1 to N5.
- Links check (stock tRNAscan-SE with mmhm's `cmsearch`/`cmscan` against Infernal 1.1.5,
  `--kind all`): 304 cases and 2,552 files compared, 3 differ. All three are stderr, in `gaps.E`,
  `gaps.O_mid` and `emptyname.E`, where a sequence holds `-`. Infernal prints `Error: Parse
  failed (sequence file F):` / `Line 4: illegal character -`. mmhm prints `mmhm: error: F: line 4:
  illegal character '-' in sequence NAME`, preceded by an `mmhm failed after ...` summary even with
  `MM_LOG=quiet` (dropped since: a quiet failed run prints the error line alone). The output
  files are identical.

## Not covered

- `headeronly.O_mid` (`-O -I --mid` on a file with only a header) was taken out, because
  tRNAscan-SE hangs. In `-O` and `-M` modes a zero-length record makes `Sequence.pm`
  `read_fasta_subseq` (line 378) loop forever at 100% CPU. `multi.O_mid` and `multi.M_mammal`
  now run on `syn_multi_nz`, which is `syn_multi` without its 4 empty records.
- `-a #` (and any `#` output) on an input named `X.fa` names the output `X.fa`, the input itself:
  tRNAscan-SE strips `.fa` from `$ARGV[0]`. Without `-Q` it prompts, and on EOF stdin it prompts
  again forever. With `-Q` it truncates the input to 0 bytes (seen on a copy). `feat.E_defaults` no longer has `-a #`.
- The legacy `-L`/`-C` searches (tRNAscan 1.4, EufindtRNA, COVE) are out of scope. Only their
  refusals are covered.
