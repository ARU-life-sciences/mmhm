# Test fixtures

All inputs come from HMMER 3.4's source tree (BSD-3), `tutorial/` and `testsuite/`.

| File | Source |
|---|---|
| `models/globins4.hmm`, `fn3.hmm`, `Pkinase.hmm`, `MADE1.hmm` | tutorial, unchanged (HMMER3/f) |
| `models/mixed_protein.hmm` | globins4, fn3, Pkinase, RRM_1, Caudal_act, 20aa (M=20), M1 (M=1), XYPPX (M=5), each through `hmmconvert` so the file is all HMMER3/f (HMMER refuses a file mixing 3/e and 3/f) |
| `models/mixed_dna.hmm` | MADE1, 3box, PSE, ecori (M=6), 2OG-FeII_Oxy_3-nt, through `hmmconvert` (which also adds MAXL to the 3/e ones) |
| `models/RRM_1.3e.hmm` | testsuite RRM_1, unchanged: a HMMER3/e file for the parser |
| `models/te_hat42.hmm`, `seqs/te_subnormal.fa` | Dfam 4.0 peptide model hmm_47763 (hAT-Tip100, M=800) and two Dfam peptides (rep's TE library): the hit's E-value underflows to a subnormal double, which HMMER (FTZ) prints as `0` |
| `seqs/globins45.fa`, `dna_target.fa` | tutorial, unchanged (dna_target.fa: one 330 kb sequence, so nhmmer crosses a block edge) |
| `seqs/7LESS_DROME.fa` | tutorial 7LESS_DROME (Swiss-Prot format) through `esl-reformat fasta` |
| `seqs/mixed_protein.fa` | globins45 + 7LESS_DROME + HBB_HUMAN + PAX8_HUMAN + rndseq400-10 + 20aa-alitest (62 sequences, including runs of X) |

`cases.tsv` lists the runs and `golden/` holds HMMER 3.4's `--tblout` (and `--domtblout` for
hmmsearch) for each. `./regen.sh HMMER_SRC` regenerates them (`HMMER_SRC` is the `src/` folder of
a built HMMER 3.4); it runs every case with `--cpu 0` and with `--cpu 4` and warns if the tables
differ (on 2026-12-08 none did). The trailer lines `# Option settings`, `# Current dir` and
`# Date` vary between runs, so comparisons skip those three. The goldens keep no local paths:
the regen scripts take the program's folder and the temporary folder out of `# Option settings`
and write `# Current dir` as `.`.

`ref/hmm_dump.tsv` is HMMER 3.4's parse of every fixture model, through pyhmmer and
`dev/hmm_dump.py`; `tests/hmmfile_ref.rs` checks mmhm against it bit for bit.

`ref/longtarget.tsv` is `p7ref longtarget` (`dev/ref/p7ref_lt.c`, written by
`dev/ref/regen.sh`) for MADE1 and mixed_dna against `dna_target.fa` (`dev/ref/longtarget_pairs.txt`):
nhmmer's pipeline block by block on both strands, every stage's windows and scores as raw bits,
the Forward emissions each block leaves, and the final list after E-values, duplicate removal
and thresholds (4,691 lines, 22 hits). `tests/longtarget_ref.rs` checks mmhm against it. The
nhmmer goldens d01-d06 are checked at 1, 3 and 8 threads (`tests/golden.rs`) and through the
binary at `--cpu 0, 1, 3, 8` (`tests/cli.rs`).

## hmmscan

`scan_cases.tsv` lists the hmmscan runs (name, `ok` or `fail`, options) and `golden/s*.tbl`,
`golden/s*.domtbl` hold HMMER 3.4's tables for each. `./regen_scan.sh HMMER_SRC` regenerates them. hmmscan
needs a pressed database, so the script copies each database into a temporary folder
(`mktemp -d`: set `TMPDIR` to keep it off `/tmp`), runs `hmmpress` there and runs hmmscan in that
folder with the same relative paths (so the trailers name `models/...` and `seqs/...` as mmhm's
do); no pressed file is kept. Every case runs with `--cpu 0` and `--cpu 4` and the script warns
if the tables differ (on 2026-12-09 none did). A `fail` case must stop HMMER with an error: its
tables hold the queries before the failing one and no trailer.

| File | Source |
|---|---|
| `scan/pfam12.hmm` | 12 Pfam-A models (from `Pfam-A.hmm`, HMMER3/f [3.3]), unchanged: 1-cysPrx_C, 10_blade, Ank_2, fn3, Globin, Homeodomain, I-set, PAX, Pkinase, PK_Tyr_Ser-Thr, WD40, zf-C2H2; all with GA, TC and NC |
| `seqs/scan_order.fa` | 7LESS_DROME then MYG_ESCGI (the first of globins45): with `--cut_ga` against mixed_protein.hmm, HMMER writes the first query's hits, then stops at the second, which passes globins4's bias filter (globins4 has no GA) |

`scan/` is apart from `models/` so that `tests/profile_ref.rs`, which dumps every model of
`models/` against `ref/profile_dump.tsv`, is unchanged (HMMER's profiles of Pfam-A were
already checked on all of it, at scale).

The databases are `mixed_protein.hmm` (8 models, 3 without cutoffs), `pfam12.hmm` and
`te_hat42.hmm` (M=800, where a subnormal E-value prints as `0`); the queries `mixed_protein.fa`,
`globins45.fa`, `7LESS_DROME.fa`, `stress_protein.fa` (consensus sequences, repeats of up to 60
domains, a 3,000-residue random sequence), `te_subnormal.fa` and `scan_order.fa`. The settings
are the defaults, `-E/--domE`, `-T/--domT`, `-Z/--domZ`, `--incE/--incdomE`, `--incT/--incdomT`,
`--max` (with and without `-E 1e6`), `--nonull2`, `--nobias` and `--cut_ga/--cut_tc/--cut_nc`.
`tests/scan.rs` checks all 19 through the library at 1, 3 and 8 threads, and in blocks of 3 and
of 1 query (as the binary streams them), and through the binary at `--cpu 0, 1, 3, 8`.

The same 19 cases run from the databases' caches (`mmhm hmmpress`): `tests/scan.rs` copies the
databases into a folder of its own under `target/` (laid out as here, `seqs/` a link, so the
trailers name the same paths), presses them there (no cache is kept in `tests/data`) and checks
the tables through the library at 1, 3 and 8 threads and the binary at `--cpu 0, 3, 8`. It also
spoils a cache eight ways (the source one byte longer; touched; a byte of its first model's
`DATE` line changed with size and mtime kept; the cache cut short, one byte longer, a byte of
its header, of a record or of its index flipped): each run warns once, parses the text and writes HMMER's tables.
`tests/press.rs` presses every fixture model and reads it back field by field, bit for bit
(`dev/cache_cmp.rs`), with each protein model's striped profile.

## nhmmscan

| File | Source |
|---|---|
| `seqs/scan_query.fa` | 8 queries cut from `dna_target.fa` with `mmft extract`: 170001-180000 (`piece_a`), the reverse complement of 295001-310000 (`humanchr1_frag_piece_b_revcomp`, a name longer than the 20-column minimum), 90001-120000, 110 bp and 30 bp around a MADE1 hit (shorter than MADE1's MAXL), an empty record, 1-60000; and `rrna_mix`: 4 kb of 200001-204000 with sequences `hmmemit -N 2 --seed 7` drew from `scan_rna.hmm` put in (the archaeal 5S forward, the 5.8S reverse complemented, the eukaryotic 5S forward) |
| `models/scan/scan_rna.hmm` | barrnap's (its `db/` folder, from Rfam) archaeal 5S_rRNA, eukaryotic 5S_rRNA renamed 5S_rRNA_euk (accession RF00001_euk) and eukaryotic 5_8S_rRNA: RNA models with accessions and descriptions. hmmpress refuses repeated names or accessions, hence the renaming |
| `models/scan/scan_cut.hmm` | `mixed_dna.hmm` with a GA line on every model (MADE1 20, 3box 8, PSE 6, ecori 5, 2OG-FeII_Oxy_3 10) and a TC line on MADE1 only (25), for `--cut_ga` and the missing-TC error |

The scan databases live in `models/scan/` so that the profile dumps of `models/*.hmm`
(`ref/profile_dump.tsv`, `tests/profile_ref.rs`) stay as they were.

Cases ns01-ns14 run `nhmmscan` with `mixed_dna.hmm` (5 DNA models), `scan_rna.hmm` or
`scan_cut.hmm` against `scan_query.fa`: defaults, `--max` (where nhmmscan's F1 is 0.3, not
nhmmer's 0.02), `-E 1000`, `-Z 1000` and `--w_length 50` (which nhmmscan accepts and ignores:
their tables equal the defaults'), `--watson`, `--crick`, `--nonull2`, `-T`/`--incT`, `--max -E
1e4` (1,286 rows), `--cut_ga`, and `--nobias --F1 --F3`. nhmmscan needs its database pressed:
`regen.sh` presses a copy of each in its temp dir, laid out as this directory so the tables
record the same paths, and runs the scan cases there (`./regen.sh HMMER_SRC '^ns'` regenerates
just these; on a node whose /tmp is full, point `TMPDIR` elsewhere). No pressed file is kept.
`tests/golden.rs` checks them through the library at 1, 3 and 8 threads, and every way of
scheduling the windows (batched, one at a time, and batched on 8 threads with no memory budget
for domain definition's matrices, so that the threads take turns with one set) against whole
calls scored in HMMER's order
(`nhmmscan_schedules_match_whole_calls`: five settings at `-E 1e4`, 1,634 hits, counts
included); `tests/cli.rs` through the binary at `--cpu 0, 1, 3, 8`,
from stdin, and the errors (window options out of range, a protein database, a model without
MAXL, `--cut_tc` on a model without TC).

## hmmbuild

`build/` holds the alignments for `mmhm hmmbuild`; `ref/hmmbuild.txt.gz` is HMMER 3.4's
hmmbuild on them, written by `dev/ref/hmmbuild_golden.sh` (49 cases: per case the exit status,
the model without its DATE lines, the `-o` summary without its version lines and CPU time, and
stderr). `tests/hmmbuild_ref.rs` checks mmhm against every case, again at `--cpu 3` and 8, from
stdin, and the options mmhm refuses.

| File | Source |
|---|---|
| `build/globins4.sto`, `globins4.pfam`, `3box.sto`, `PSE.sto`, `tRNA5.sto`, `tRNA5-hand.sto`, `M1.sto`, `minifam.sto` | HMMER 3.4 tutorial and testsuite, unchanged (minifam: 5 Pfam seeds; M1 fails in both tools) |
| `build/anysym.afa` | the first 12 sequences of globins45 with U, O, B, Z, J, runs of X, `*` stops and a lowercase stretch put in, aligned with `mafft --auto --anysymbol` (as rep aligns) |
| `build/frags.afa`, `allgap.afa`, `allgap_noempty.afa`, `dups.afa`, `one.afa` | from anysym.afa: fragments (for `--fragthresh`), an all-gap sequence, repeated names, one sequence |
| `build/long_dna.afa` | 7 mutated copies of the L2-1_Crp consensus (te_refdb `te_nucl.fa`), 1,319 columns, with an N run, R/Y/K/M, lowercase and a fragment |
| `build/hand_wt.sto` | globins4 with RF, SS_cons, WT weights, AC, DE (trailing spaces), GA/TC/NC, `~` at a fragment's start and `*` in a sequence, for `--hand` and `--wgiven` |
| `build/nocons.afa` | 6 sequences with a gap in every column (no consensus column at `--symfrac 1`) |
| `build/headerless.sto`, `unnamed2.sto` | errors: Stockholm without its header (HMMER: not even SELEX), globins4.sto twice (no name for the second) |

## hmmfetch

`fetch/` holds small model files for `mmhm hmmfetch`, cut from `models/` with HMMER's own
hmmfetch and hmmconvert: `legacy_3a.hmm` (test, M1 and XYPPX in HMMER3/a), `legacy_3c.hmm`
(ecori and 3box in HMMER3/c), `dupname.hmm` (XYPPX, M1, XYPPX), `dupacc.hmm` (XYPPX, M1, XYPPX
renamed XYPPX2: one accession twice), `mixed_abc.hmm` (XYPPX, ecori, M1: two alphabets),
`trunc.hmm` (XYPPX, then M1 without its `//`), and key files (`keys.txt` with comments, blank
lines and accessions out of file order; `keys_missing.txt`; `keys_dup.txt`).
`ref/hmmfetch.txt.gz` is HMMER 3.4's hmmfetch on these and `models/*.hmm`, written by
`dev/ref/hmmfetch_golden.sh` (85 steps in 13 cases: every model by name and by accession, `-f`
with and without an SSI index, `-o`, `-O`, stdin, `--index` on every file, and the errors).
Fetched models and SSI indexes are kept as POSIX `cksum`s. `tests/hmmfetch.rs` runs each step
and checks status, stdout, stderr and every file written, the SSI indexes to the byte.
