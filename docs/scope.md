# mmhm scope

mmhm is a pure-Rust replacement for the parts of HMMER 3.4 that the user's projects use. It reads
HMMER's own model files and writes HMMER's tables, so pipelines can switch without other changes,
and it should be faster. It is **not** a full port of HMMER, Infernal or tRNAscan-SE. This document
says what is in, what is out, and why. Written 2026-12-07 from two surveys: how the user's
projects actually call these tools, and a reading of the HMMER 3.4, Infernal 1.1.4 and
tRNAscan-SE sources installed under /software/team301.

## What the projects actually use

| Program | Used by | Shape of the work | Cost today |
|---|---|---|---|
| **nhmmer / nhmmscan** (DNA) | poa, plant_organellar_database, mito_structural_variation, tr_tert, tol_telomeres | Many small DNA models (71–6,886 bp) against organelle contigs or whole genomes; `--tblout`, `--dna`, `-E`, `--cpu`, `--w_length` | **The largest by far.** tol_telomeres' TR rounds used about 64 million CPU-s, with medians of 7,000–12,000 CPU-s per genome. tr_tert's TR and TERT scans have medians of 154 and 371 CPU-s per genome. poa takes about 38 s per mitogenome, mostly nhmmscan. |
| **hmmsearch / hmmscan** (protein) | vscan, rep, mito_structural_variation, acrocera_telomeres, tr_tert | Pfam-A (24,736 models) or subsets, or user-built models, against predicted ORFs; `--domtblout`/`--tblout`, `--cut_ga`, `-E/--domE`, `-Z/--domZ`, `--noali` | Cheap per run (vscan: 0.25 s), but used from many places |
| **hmmbuild / hmmfetch / hmmpress** | rep (1,712 models built each run), vscan, tr_tert, poa | `--dna`/`--amino`, `-n`; fetching by name or keyfile | rep: 30 min on 16 cores, mostly MAFFT |
| **cmsearch / cmscan** | tol_telomeres (3–6 TR CMs), mito_structural_variation (2 Rfam intron CMs) | `--tblout`, `-E`, `--cpu` | **About 75 times nhmmer's cost per genome** in tol_telomeres' TR rounds |
| **tRNAscan-SE** | poa, mito_structural_variation | `-O -I` (organellar), with `--mid` in poa | 1–2 s with `--mid`; 85–325 s without it (mito_structural_variation runs without it) |

**What the outputs must match** (from the parsers that read them):
- **nhmmer tblout:** target, query, hmm/ali/env from–to, sequence length, strand, E-value and score. poa compares these byte for byte, so E-values and scores must print exactly as HMMER prints them.
- **domtblout:** full-sequence E-value and score, domain i-Evalue and score, and env from–to.
- **cmsearch tblout:** seq from–to and E-value.
- **tRNAscan-SE GFF:** coordinates, strand, score, isotype and anticodon.

The bias column and the descriptions are rarely used.

## Scope, in build order

### Milestone 1: the core, and protein search (`hmmsearch`), scalar
This comes first even though DNA search is the bigger prize. It is the standard pipeline, it has
the best reference data, and every other mode reuses it. Domain definition has to be built here: even
`--tblout` sequence scores include the per-domain null2 bias correction, so it can't be postponed.

- **HMMER3/f `.hmm` parser.** Read the `STATS LOCAL MSV/VITERBI/FORWARD` lines and use them as they are, so mmhm never calibrates a model. Also read COMPO, the GA/TC/NC cutoffs and MAXL.
- **Easel alphabets,** including how ambiguity codes (N, X, ...) are scored.
- **Profile configuration:** local multihit, length reconfiguration, and the text→float→`roundf` chain that the integer filters need bit for bit.
- **Scalar reference kernels:**
  - SSV/MSV (8-bit), the bias filter, Viterbi (16-bit), and Forward/Backward (float, with rescaling).
  - Domain definition (`p7_domaindef.c`: posterior thresholds 0.25/0.10/0.20, 200 stochastic tracebacks with Easel's Knuth RNG reseeded to 42, clustering), null2 with HMMER's lookup-table logsum, and the optimal-accuracy alignment.
  - E-values (Z, domZ), thresholds, the hit sort tie-breaks, and `--tblout`/`--domtblout` written byte-compatibly.
- **Options:** `-E -T --domE --domT -Z --domZ --cut_ga --cut_tc --cut_nc --max --noali --cpu`.

### Milestone 2: DNA search (`nhmmer`)
This is the payoff. It is the same filters and Forward plus long-target handling (`p7_pipeline.c` `p7_Pipeline_LongTarget`):
- both strands, read in 256 kb blocks with MAXL overlap;
- scanning SSV with diagonal recovery and window extension and merging;
- the Viterbi filter splitting windows over 80 kb;
- bias scaling (110/240/1000) and background re-estimation in place of null2;
- envelope trimming and the MAXL score adjustment;
- E = P × residues on both strands / MAXL, then `RemoveDuplicates`.

Defaults are F1 0.02, F2 3e-3, F3 3e-5, and `--max` sets F1 to 0.3. Options: `--dna --tblout -E -T --w_length --max --cpu -Z`.

### Milestone 3: speed
- **AVX2 striping, chosen at run time** (SSE2 as the fallback; AVX-512 where the CPU has it). HMMER 3.4 has only SSE, and its integer filters are exact under wider lanes. farm22-agentic1 is a Broadwell CPU with AVX2 and no AVX-512, so check compute nodes before relying on AVX-512.
- **Forward with identical results:** pack several 128-bit HMMER-layout problems per register, over length-sorted batches, rather than re-striping, which changes the summation order.
- **Threading:** rayon over (model × target block), with parallel FASTA reading through mmft. HMMER's single reader thread is a bottleneck.
- **Many small models** share one pass over each target block: digitise, reverse-complement and compute null1 once.
- **Avoid HMMER's per-call allocations** (`p7_bg_FilterScore`, and the profile clones in the long-target pipeline).

### Milestone 4: the scan modes (`hmmscan`, `nhmmscan`)
These are the same pipelines with the loops swapped. Keep all models in memory and stream the queries; Z = the number of models. Don't read or write `.h3m/.h3f/.h3p/.h3i`: they are an SSE-layout cache. mmhm parses the `.hmm` text and may cache its own single binary file, which also keeps the file count down.

### Later, as separate decisions
- **hmmbuild** (`--dna`/`--amino`, `-n`) and hmmfetch. hmmbuild needs HMMER's calibration simulation (mu/tau fitting) and its entropy weighting. Keep using HMMER's hmmbuild until mmhm searches are proven. (2026-12-28: ported, with byte-identical models and HMMER's SSI index; refused options are in `docs/hmmbuild.md`.)
- **A narrow covariance-model engine** (possibly its own crate) for tRNA detection (tRNAscan-SE `-O`) and the TR CMs in tol_telomeres, where cmsearch costs 75 times nhmmer:
  - glocal mode only, no truncated hits;
  - CYK with QDB bands (port `cm_qdband.c`), then unbanded Inside on candidate windows, null3, and the traceback for the structure and anticodon;
  - optionally pre-filtered with the HMM embedded in each `.cm`, run through mmhm's nhmmer.

  Validate it first against `cmsearch --max -g --notrunc`, then against tRNAscan-SE `-O` on RefSeq mitogenomes and plastomes. tRNAscan-SE's cutoffs are bit scores (15 bits for `-O`, 20 for the default mode), so keep Infernal's score scale. An HMM plus a simple stem check would break those cutoffs.
- **hmmalign** (`--dna --trim`): one script uses it. (2026-12-28: ported, all ten output formats; `docs/hmmalign.md`.)

### Out of scope
- phmmer and jackhmmer, which need calibration of query-built models.
- The FM-index route (makehmmerdb), MPI, and the hmmpgmd daemon.
- Alignment output (`-A`) and the full human-readable `-o` report, at least at first.
- A full Infernal port: truncated hits, local CM mode and HMM bands. `hmmband.c` alone is 5,600 lines.
- tRNAscan-SE's general and isotype modes (`-G`, `-E`, `-B`, `-M`, isotype CMs), which no project uses.

  (2026-12-17: the covariance-model engine above grew into `cmsearch` and `cmscan` in 0.1.3, with
  Infernal's pipelines, local CM mode and HMM bands, and tRNAscan-SE's `-E`, `-B`, `-A` and isotype
  step run on them. Since then (2026-12-18) both also find hits truncated at the ends of the
  sequences, so tRNAscan-SE runs on mmhm alone; since 2026-12-28 `--anytrunc` and HMM-only
  searches too. `dev/README.md` has how each was checked.)

## The compatibility contract and how to test it

Use the `testing` skill (`~/.claude/skills/testing/`).

- **References:** HMMER 3.4 binaries (`/software/team301/hmmer-3.4/src/`), and pyhmmer for checking each stage. pyhmmer is not installed: put it in a venv on Lustre with `pip install pyhmmer`, which needs network access to PyPI. rustyhmmer (protein, BSD-3) can serve as an independent cross-check.
- **Per stage:** SSV/MSV/Viterbi integer scores identical; Forward and Backward within 1e-5 relative.
- **End to end:**
  - The same reported and included target and domain sets, except where HMMER's own score is within 0.05 bit of a threshold (list those separately).
  - Bit scores within 0.05, and identical printed `%.1f` in at least 99.9% of rows.
  - E-value ratio ≤ 1.04.
  - Envelope and alignment coordinates identical in at least 99.9% of domains.
  - Byte-identical golden tables on HMMER's tutorial files.
- **Expected differences:** HMMER notes that threaded and serial nhmmer runs can differ (`RemoveDuplicates`), and window boundaries matter. Expect coordinate differences in rare nhmmer cases, not score differences, and report them with counts.
- **Runs with `--max`** separate filter differences from scoring differences.
- **Test data:**
  - HMMER's tutorial (`/software/team301/hmmer-3.4/tutorial`: globins4, fn3, Pkinase, MADE1 + dna_target.fa), plus `testsuite/` and `profmark/`.
  - The user's real models: poa's oatkDB (76 mito, 114 plastid) and rRNA HMMs; tr_tert's `all_tr_seqs.hmm` and TERT HMMs; the tol_telomeres library (52–172 models); vscan's markers; acrocera's `retro.hmm`; Pfam-A (`/software/team301/pfam_hmm`).
  - Hard cases: low complexity, repeat-rich multi-domain proteins, models with M < 16, runs of X or N, empty sequences, targets over 100 kb, and both strands across block edges.
  - Fuzz the parsers.
- **Benchmarks** run as LSF jobs against HMMER on the same node and threads, using the real workloads: the tol_telomeres pattern (about 50 small DNA models against a 1 Gb genome), poa's oatkDB nhmmscan on a mitogenome, and Pfam-A hmmscan on ORFs.

## Where mmhm plugs in

- **poa** (Python, `src/poa/pipeline/denovo_annotation/nhmmscan.py`, `rrna_nhmmer.py`): a drop-in CLI with the same flags and tblout.
- **tr_tert and tol_telomeres** shell workers: a drop-in nhmmer.
- **rep** (Rust, `src/classify/pipeline.rs`, `domains.rs`): use mmhm as a library, with no subprocess or files in between.
- **vscan** (Nextflow `hmmsearch_*.nf`): a drop-in hmmsearch.
- The four HMMER-output parser repos (hmm_tblout, filter_tblout, extract_nhmmer_tblout, hmm_to_gff) could later read mmhm's structured output directly.
