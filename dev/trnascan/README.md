# tRNAscan-SE with mmhm as its cmsearch

Does tRNAscan-SE 2.0.12 give the same results when the cmsearch it calls is mmhm, and how much
sooner? (Since mmhm has truncated hits, with every call on mmhm: the section "Every call on
mmhm".) Users don't need the shim described next: a directory of links named `cmsearch` and
`cmscan` to the mmhm binary does the same job (argv[0] dispatch,
[`docs/trnascan.md`](../../docs/trnascan.md); checked in the last section). The shim stays for
this harness, for its per-call log and for sending some kinds of call to Infernal and the rest
to mmhm.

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

`cases.tsv` names each input by a placeholder for its folder, which the run scripts fill in from
the variable of that name: `$WORK` (the work dir), `$MMHM_TRNASCAN_INSTALL` (tRNAscan-SE
2.0.12, its `Demo/` files), `$INFERNAL_SRC` (Infernal 1.1.5, its `tutorial/`), `$TOL_DATA`
(Darwin Tree of Life assembly releases: the badger mitogenome) and `$POA_DIR` (a poa checkout,
whose `build/` holds the 29 plant organelle genomes, RefSeq records). The scripts also read
tRNAscan-SE and Infernal from `MMHM_TRNASCAN_INSTALL` and `INFERNAL_SRC`.

```sh
W=/path/to/trnacmp                         # work dir on a shared filesystem
export MMHM_TRNASCAN_INSTALL=... INFERNAL_SRC=... TOL_DATA=... POA_DIR=...   # see above
mkdir -p $W/bin && cp target/release/mmhm $W/bin/mmhm
TRNACMP_WORK=$W dev/trnascan/make_data.sh  # the extracted inputs (data/), via tol and mmft
cd $W && bsub -J 'trnacmp[1-61]%6' -M 4G -R 'rusage[mem=4G]' -W 4:00 -o 'trnacmp.%J.%I.log' \
    env TRNACMP_WORK=$W $REPO/dev/trnascan/run_case.sh
TRNACMP_WORK=$W python3 $REPO/dev/trnascan/compare.py > results.tsv
python3 $REPO/dev/trnascan/summarise.py results.tsv
python3 $REPO/dev/trnascan/calls_by_option.py $W/results > calls_by_option.tsv
```

## Results (2026-12-17, mmhm 962d3c1)

`results.tsv` and `calls_by_option.tsv` here. All 61 cases identical (505 files; both runs exit
0 in all 61): 37 datasets (tRNAscan-SE's two demo files, *M. ruminantium*, 8 Mb pieces of
*Adonis annua* and of *Sciurus vulgaris* (SINE-rich), 35 small squirrel scaffolds, badger and
squirrel mitogenomes, 29 plant mitogenomes and plastomes from poa's builds) in the modes the
pipelines that use it run (poa's `-O -I --mid`, `-O -I` as poa `--full` and an
organelle structural-variation pipeline run it) and `-E`, `-B`, `-A`, `-M mammal`, `-M vert`, with `--mid`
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

## The supported route: links instead of the shim (2026-12-27, mmhm abaa2b4)

`results_links.tsv` here. Since argv[0] dispatch, mmhm run as `cmsearch` or `cmscan` (a link to
the binary) is that program, and users point tRNAscan-SE at a directory of two links instead of
the shim ([`docs/trnascan.md`](../../docs/trnascan.md)). `run_links.sh` runs each case of
`cases.tsv` twice in one job, as `run_case.sh` does but without the shim: the same
configuration copy names the same link directory, whose `cmsearch` and `cmscan` point at
Infernal 1.1.5's programs for the baseline and at a frozen mmhm binary (0.1.4 with the dispatch,
sha256 2cd9cbf13cf7dc40...) for the other run, with `MM_LOG` and `MM_NO_PROVENANCE` unset, as a
user would run it (LSF 769195, and 769199 for the 4-thread rows 30-33). All 61 cases identical
(505 files; both runs exit 0 in all 61), tRNAscan-SE's own stderr included: through a link
mmhm's run log stays off, so tRNAscan-SE's terminal output is the same as on Infernal. The
version check passed in every case; each `case.txt` keeps both directories' `cmsearch -h`
banners (`# INFERNAL 1.1.5 (Sep 2023)` and `# mmhm 0.1.4, reimplementing INFERNAL 1.1.5 (Sep
2023)`).

Two more checks, as jobs. With `MM_LOG=normal`, mmhm's run log counted the calls through the
links: `ex1 -E` made 5 cmsearch runs and 1 cmscan run, `mrum -A` 60 and 1, none failing, as the
shim counted them (4 `--notrunc` and 1 truncated-tRNA search, 1 cmscan; 59 and 1, 1); the `-h`
checks are not counted there, as they run no search. And `docs/trnascan.md`'s set-up, run
verbatim (HOME in scratch, the squirrel mitogenome as `mito.fa`, `-O -I`), gave the same
`out.txt` (21 tRNAs) and stdout as the install's own configuration on Infernal; stderr differed
only in the output file name it reports.

Speed of the whole run (baseline -> links, wall seconds summed over the cases of each mode;
peak MB is the largest process of a run, from GNU time):

| mode | cases | Infernal | mmhm | faster | peak MB, Infernal / mmhm |
|---|---:|---:|---:|---:|---:|
| `-O -I` | 8 | 1,422 | 1,165 | 1.22x | 39 / 30 |
| `-O -I`, 4 threads | 2 | 290 | 158 | 1.83x | 93 / 31 |
| `-O -I --mid` (poa) | 29 | 59.7 | 55.3 | 1.08x | 115 / 199 |
| `-E` | 5 | 313 | 280 | 1.12x | 131 / 181 |
| `-E`, 4 threads | 1 | 9.1 | 6.3 | 1.43x | 111 / 120 |
| `-E --mid` | 4 | 217 | 185 | 1.17x | 132 / 181 |
| `-E --max` | 2 | 74.2 | 45.6 | 1.63x | 47 / 27 |
| `-B` | 1 | 35.8 | 33.2 | 1.08x | 28 / 29 |
| `-B`, 4 threads | 1 | 17.1 | 8.5 | 2.00x | 63 / 48 |
| `-B --mid` | 1 | 28.4 | 23.8 | 1.19x | 44 / 44 |
| `-B --max` | 1 | 3,563 | 2,087 | 1.71x | 44 / 54 |
| `-A` | 1 | 50.0 | 42.8 | 1.17x | 50 / 32 |
| `-M mammal` / `-M vert` | 4 | 10.0 | 10.2 | 0.98x | 20 / 20 |
| `-M mammal --max` | 1 | 38.4 | 32.7 | 1.17x | 20 / 20 |
| all | 61 | 6,127 | 4,134 | 1.48x | |

These jobs shared nodes (up to ten of these cases on one node, besides other users' jobs), and
the baselines took up to 1.7x as long as in the earlier runs (`mrum -A` 50.0 s against 28.7 s,
`mrum -B --max` 3,563 s against 2,363 s), so the speedups of the first table are still the
cleaner numbers; this run is a check of identity, with timings only as a sanity check.

Is the shim still useful? Not to users: links do the same with nothing to install. For this
harness, yes: its per-call log (engine, wall time, peak memory and exit code per call, for
Infernal's calls too) is where the earlier sections' per-call timings come from, and sending one kind of call to
Infernal and the rest to mmhm pins a difference to an option set. `ENGINE=all` is now the links
route with that log added.

```sh
cd $W && bsub -J 'trnalinks1[1-29,34-61]%12' -M 4G -R 'rusage[mem=4G]' -W 6:00 \
    -o 'trnalinks1.%J.%I.log' env TRNACMP_WORK=$W $REPO/dev/trnascan/run_links.sh
cd $W && bsub -J 'trnalinks4[30-33]' -n 4 -R 'span[hosts=1] rusage[mem=4G]' -M 4G -W 6:00 \
    -o 'trnalinks4.%J.%I.log' env TRNACMP_WORK=$W $REPO/dev/trnascan/run_links.sh
python3 $REPO/dev/trnascan/compare.py $W/results_links > results_links.tsv
python3 $REPO/dev/trnascan/summarise.py results_links.tsv
```
