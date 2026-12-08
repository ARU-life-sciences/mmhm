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
