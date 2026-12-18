# tRNAscan-SE with mmhm as its cmsearch

Does tRNAscan-SE 2.0.12 give the same results when the cmsearch it calls is mmhm, and how much
sooner? (Since mmhm has truncated hits, with every call on mmhm: the last section.)
tRNAscan-SE finds Infernal through `infernal_dir` in its config file, so a config copy
points it at `wrap/`, whose `cmsearch` sends every call with `--notrunc` to `mmhm cmsearch` and
the rest (the `-h` version check, the truncated-tRNA search) to Infernal 1.1.5; `wrap/cmscan`
(tRNAscan-SE's isotype step) sends its `--notrunc` calls, which are all of them but `-h`, to
`mmhm cmscan`, or keeps them on Infernal with `CMSCAN_ENGINE=infernal` (as for the first
results below, from before mmhm had cmscan). With `ENGINE=infernal` every call goes to Infernal
through the same shim (the baseline), and `ENGINE=all` sends every call, `-h` included, to mmhm. `CMSHIM_LOG=FILE` logs one line per call (engine, wall s, peak
RSS, user and system s, exit code, arguments).

Each row of `cases.tsv` is a dataset and a tRNAscan-SE mode; `run_case.sh` (an LSF array, one
row per index) runs it twice in one job on one node, baseline and shim in alternating order,
with every output tRNAscan-SE writes (`-o -f -m -b -j -a`, and `-s` where the mode allows it)
and its own stdout and stderr; `compare.py` compares every file byte for byte, normalising only
what its header lists (host name, start and end dates, CPU times and scan speeds in the `-m`
stats). tRNAscan-SE writes its temp files to `/tmp`, so it runs in LSF jobs only (node-local).

```sh
W=/lustre/.../trnacmp                      # work dir on Lustre
mkdir -p $W/bin && cp target/release/mmhm $W/bin/mmhm
TRNACMP_WORK=$W dev/trnascan/make_data.sh  # the extracted inputs (data/), via tol and mmft
cd $W && bq -a 1-61%6 -m 4G -t 4h -J trnacmp -- env TRNACMP_WORK=$W $REPO/dev/trnascan/run_case.sh
TRNACMP_WORK=$W python3 $REPO/dev/trnascan/compare.py > results.tsv
python3 $REPO/dev/trnascan/summarise.py results.tsv
python3 $REPO/dev/trnascan/calls_by_option.py $W/results > calls_by_option.tsv
```

## Results (2026-12-17, mmhm 962d3c1)

`results.tsv` and `calls_by_option.tsv` here. All 61 cases identical (505 files; both runs exit
0 in all 61): 37 datasets (tRNAscan-SE's two demo files, *M. ruminantium*, 8 Mb pieces of
*Adonis annua* and of *Sciurus vulgaris* (SINE-rich), 35 small squirrel scaffolds, badger and
squirrel mitogenomes, 29 plant mitogenomes and plastomes from poa's builds) in the modes the
user's pipelines run (poa's `-O -I --mid`, `-O -I` as poa `--full` and
mito_structural_variation run it) and `-E`, `-B`, `-A`, `-M mammal`, `-M vert`, with `--mid`
and `--max` where they change anything; 57 at one thread, 4 at four. In these runs 1,644
cmsearch calls went to mmhm, 37 to Infernal (truncated-tRNA searches) and 98 cmscan calls to
Infernal. One case ran with `ENGINE=all` (tRNAscan-SE's version check on `mmhm cmsearch -h`:
it passes), and the 0.1.3 binary gave the same on `ex2 -E` (a check of this copy of the harness).

Speed of the whole run, one thread unless marked (baseline -> shim, wall seconds, sums over the
cases of each mode):

| mode | cases | Infernal only | with mmhm | faster |
|---|---:|---:|---:|---:|
| `-O -I` | 8 | 1,492 | 1,076 | 1.39x |
| `-O -I`, 4 threads | 2 | 331 | 193 | 1.72x |
| `-O -I --mid` (poa) | 29 | 59.0 | 57.5 | 1.03x |
| `-E` | 5 | 227 | 193 | 1.17x |
| `-E --mid` | 4 | 186 | 171 | 1.09x |
| `-E --max` | 2 | 64 | 45 | 1.42x |
| `-B` | 1 | 22.7 | 20.0 | 1.14x |
| `-B --max` | 1 | 2,518 | 1,225 | 2.06x |
| `-A` | 1 | 36.8 | 29.9 | 1.23x |
| `-M mammal` / `-M vert` | 4 | 10.2 | 10.5 | 0.97x |

Where the gains stop: poa's `--mid` runs spend about a third of their time in tRNAscan-SE's own
Perl, so even a cmsearch that took no time would make them at most about 3x faster. In `-E`,
`-B` and `-A` the isotype cmscan (22-37% of a run) and the truncated-tRNA search (7-12%) still
run on Infernal. By option set (`calls_by_option.tsv`), mmhm is 1.7x faster for whole-sequence
`--nohmm` (4,070 s -> 2,339 s over 54 calls) and 1.9x for the per-candidate `--nohmm --toponly
-T 0` rescoring, but only 1.1-1.3x for `--mid`, where it also uses more memory than Infernal
(up to 202 MB against 132 MB); everywhere else it uses less.

## The isotype step on mmhm too (2026-12-17, mmhm c7c379f)

`results_cmscan.tsv` here. The 17 cases whose mode runs the isotype step (`-E`, `-B`, `-A`,
with `--mid` and `--max`; 15 at one thread, 2 at four; LSF 962015 and 962016), rerun with
`wrap/cmscan` sending tRNAscan-SE's cmscan calls to mmhm: all 17 identical (153 files). The
shim runs made 1,467 cmsearch calls and 37 cmscan calls on mmhm (one cmscan call per sequence
with tRNAs: `-g --mid --toponly --notrunc --fmt 2 --tblout`); only the 37 truncated-tRNA
searches and the `-h` checks went to Infernal.

The cmscan calls took 161 s on mmhm against 201 s on Infernal (1.25x; per mode 1.2-1.3x at one
thread, 1.6-2.0x at four), at up to 49 MB peak against Infernal's 25 MB. The whole runs were
1.17x (`-E`) to 1.66x (`-B --max`) faster, within the spread of the first results: these jobs
shared their nodes with each other, and the baselines took up to 1.6x longer than in the first
runs, so the first table's speedups are the cleaner numbers.

## Every call on mmhm (2026-12-18, mmhm 2b13713)

`results_all.tsv` here. With truncated hits in mmhm's cmsearch, all 61 cases ran again with
`ENGINE=all`, so every cmsearch and cmscan call went to mmhm (LSF 7218 and 7219, 4 threads for
rows 30-33): all 61 identical to the Infernal baseline (505 files). The shim runs made 1,840
calls, none on Infernal: 1,644 cmsearch with `--notrunc`, 37 truncated-tRNA searches (`-g
--toponly --notextw`, without `--notrunc`), 37 cmscan searches and 122 `-h` checks (61 each),
every one exiting 0.

The truncated-tRNA searches took 44.2 s on mmhm against 48.2 s on Infernal (1.09x), at up to
55 MB peak against 41 MB; the cmscan searches 126.7 s against 142.2 s; the `--notrunc` cmsearch
calls 3,015 s against 4,506 s. The whole runs took 3,265 s against 4,772 s (1.46x), with the
same caveat as above: the jobs shared nodes, so the first table's speedups are the cleaner
numbers.
