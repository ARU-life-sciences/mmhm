# Test fixtures

All inputs come from HMMER 3.4 (BSD-3; `/software/team301/hmmer-3.4`), `tutorial/` and `testsuite/`.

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
hmmsearch) for each. `./regen.sh` regenerates them; it runs every case with `--cpu 0` and with
`--cpu 4` and warns if the tables differ (on 2026-12-08 none did). The trailer lines `# Option
settings`, `# Current dir` and `# Date` vary between runs, so comparisons skip those three.

`ref/hmm_dump.tsv` is HMMER 3.4's parse of every fixture model, through pyhmmer and
`dev/hmm_dump.py`; `tests/hmmfile_ref.rs` checks mmhm against it bit for bit.

`ref/longtarget.tsv` is `p7ref longtarget` (`dev/ref/p7ref_lt.c`, written by
`dev/ref/regen.sh`) for MADE1 and mixed_dna against `dna_target.fa` (`dev/ref/longtarget_pairs.txt`):
nhmmer's pipeline block by block on both strands, every stage's windows and scores as raw bits,
the Forward emissions each block leaves, and the final list after E-values, duplicate removal
and thresholds (4,691 lines, 22 hits). `tests/longtarget_ref.rs` checks mmhm against it. The
nhmmer goldens d01-d06 are checked at 1, 3 and 8 threads (`tests/golden.rs`) and through the
binary at `--cpu 0, 1, 3, 8` (`tests/cli.rs`).

## nhmmscan

| File | Source |
|---|---|
| `seqs/scan_query.fa` | 8 queries cut from `dna_target.fa` with `mmft extract`: 170001-180000 (`piece_a`), the reverse complement of 295001-310000 (`humanchr1_frag_piece_b_revcomp`, a name longer than the 20-column minimum), 90001-120000, 110 bp and 30 bp around a MADE1 hit (shorter than MADE1's MAXL), an empty record, 1-60000; and `rrna_mix`: 4 kb of 200001-204000 with sequences `hmmemit -N 2 --seed 7` drew from `scan_rna.hmm` put in (the archaeal 5S forward, the 5.8S reverse complemented, the eukaryotic 5S forward) |
| `models/scan/scan_rna.hmm` | barrnap's (`/software/team301/barrnap/db`, from Rfam) archaeal 5S_rRNA, eukaryotic 5S_rRNA renamed 5S_rRNA_euk (accession RF00001_euk) and eukaryotic 5_8S_rRNA: RNA models with accessions and descriptions. hmmpress refuses repeated names or accessions, hence the renaming |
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
