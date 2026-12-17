# tRNAscan-SE with mmhm as its cmsearch

Does tRNAscan-SE 2.0.12 give the same results when the cmsearch it calls is mmhm, and how much
sooner? tRNAscan-SE finds Infernal through `infernal_dir` in its config file, so a config copy
points it at `wrap/`, whose `cmsearch` sends every call with `--notrunc` to `mmhm cmsearch` and
the rest (the `-h` version check, the truncated-tRNA search) to Infernal 1.1.5; `wrap/cmscan`
is always Infernal's (tRNAscan-SE's isotype step; mmhm has no cmscan yet). With `ENGINE=infernal`
every call goes to Infernal through the same shim (the baseline), and `ENGINE=all` sends every
call, `-h` included, to mmhm. `CMSHIM_LOG=FILE` logs one line per call (engine, wall s, peak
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
