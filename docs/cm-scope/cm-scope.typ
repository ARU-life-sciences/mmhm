#import "@local/report:0.1.0": *
#show: report.with(
  title: "A covariance-model engine for mmhm",
  subtitle: "Scope: what cmsearch work the projects run, what it costs, and what would have to be built",
  abstract: [
    A telomere survey, a mitochondrial structural-variation pipeline and poa all run Infernal: cmsearch on whole genomes
    with telomerase RNA (TR) models, and tRNAscan-SE on organelles. The TR searches cost about 75
    times nhmmer per genome. This note proposes a covariance-model (CM) engine inside mmhm
    (`mmhm cmsearch`, later `mmhm cmscan`), sharing mmhm's HMM filters, sequence reading,
    numerics and output code. A profile of the TR search shows that the narrow engine
    planned in `docs/scope.md` (glocal, QDB bands, no truncated hits) would not reproduce the
    searches the telomere survey runs: they use Infernal's default pipeline, where most of the time
    goes to HMM-banded CYK and Inside. The note sets out four phases, each ending in tables
    identical to Infernal's for one set of options.
  ],
  toc: false,
)

= What the projects run

The telomere survey searches each genome with three Rfam TR models (Telomerase-vert, 443
consensus positions; Telomerase-cil, 165; Sacc_telomerase, 1,208) by
`cmsearch --cpu 8 -E 1e-5 --tblout`, with Infernal 1.1.4. That is Infernal's default pipeline:
local CM alignment, the HMM filter stages (SSV, Viterbi, local Forward, glocal Forward,
envelope definition), CYK and then Inside, both confined to bands taken from an HMM
built from the CM (the CP9 HMM), and truncated hits allowed at the ends of each sequence.
The structural-variation pipeline runs two Rfam intron models the same way.

tRNAscan-SE 2.0 (`-O`, organellar) runs Infernal 1.1.5's cmsearch in two passes. (Corrected
2026-12-16 from its source, `lib/tRNAscanSE/CM.pm`: an earlier version of this note said the
first pass was `cmscan --fmt 2 --tblout`.) The first pass searches whole sequences with each of
its CMs by `cmsearch -g --nohmm --notrunc`, adding `-T` when its cutoff is 10 bits or less:
glocal alignment, no HMM filters, CYK and Inside confined to query-dependent bands (QDB) worked
out from the model alone, no truncated hits. With `--mid`, as poa runs it, the options are
`-g --mid --notrunc` instead: the HMM Forward filters followed by HMM-banded CYK and Inside. Both
passes read cmsearch's text report, not a table: the first the hit lines of its "Hit alignments"
section, the second (`-g --nohmm --toponly --notrunc` on each candidate) the alignment, for the
secondary structure and anticodon. cmscan only assigns isotypes, with `--mid`. With `--nohmm`
and `--max`, cmsearch aligns each hit by CYK in small memory (divide and conquer,
`cm_dpsmall.c`) within the search's bands; optimal-accuracy alignment with HMM bands belongs to
the default pipeline.

= Where cmsearch spends its time

The three TR models were run on Arabidopsis chromosome 2 (22 Mb, 44 Mb with both strands),
one thread, under perf (`cm_scope/prof.sh` on a compute node). The whole search took 361 s and
reported no hits at E ≤ 1e-5. The ciliate model took three-quarters of the time
(@tab-models): on this AT-rich genome its HMM filters passed far more than their nominal
fraction (3,536 envelopes reached CYK, against 6 and 4 for the other two models), so the
CM stages dominate. By stage (@tab-stages), HMM-banded CYK and Inside took half the CPU, the
HMM filters over a third, and the CP9 band calculation 5%. Most of the HMM share is HMMER code
mmhm already reproduces (SSV, Viterbi and local Forward on long targets); the glocal
Forward/Backward and envelope definition use HMMER's generic (scalar) code, which mmhm
does not have yet.

#figure(
  tsv-table(read("chr2_models.tsv")),
  caption: [cmsearch 1.1.4 time per TR model on Arabidopsis chromosome 2, one thread, with the
    pipeline's counts of windows passing SSV, envelopes reaching CYK and envelopes passing CYK.],
) <tab-models>

#figure(
  tsv-table(read("chr2_stages.tsv")),
  caption: [Share of cmsearch's CPU time by pipeline stage (perf samples by function, grouped;
    "other" is everything outside the 30 hottest functions or not assigned to a stage).],
) <tab-stages>

So a faithful replacement for the TR searches needs the default pipeline, including HMM
bands. The narrow engine of `docs/scope.md` (glocal, QDB, no truncated hits) covers
tRNAscan-SE's first pass without `--mid`, and is the right first step because everything
later builds on it, but on its own it would not change the TR searches. (tRNAscan-SE also needs
the text report with its alignments: phase D.)

= Why in this repository

Most of what a CM search needs besides the CM itself is already in mmhm. Infernal 1.1.5
bundles HMMER 3.4, the version mmhm reproduces, and its filter stages call the same
long-target SSV scan, Viterbi filter and Forward parser that mmhm runs (on AVX2 and
the portable kernels). mmhm also has the parts that make output identical: digital
alphabets, Easel's random number generator (for stochastic tracebacks), the log-sum table,
FTZ and the C-library `expf`/`logf` calls, the `printf` emulation behind byte-identical tables,
the sequence streaming (mmft, compressed input, both strands), threading, the provenance line
and the golden-test harness. A CM engine would live in `src/cm/` behind `mmhm cmsearch`, use
those modules directly, and add its own model reader, DP and pipeline.

A separate crate makes sense later if one of three things happens: the CM code grows large
enough that build times or binary size bother users of the HMM tools; someone wants the HMM
search as a library without the CM code; or the two need different release cadences. A
workspace (an `mmhm-core` crate for the shared parts, with HMM and CM crates on top) can be
cut out of a module without rewriting it, so starting in-tree costs nothing.

= What has to be built

Each phase ends with a set of cmsearch options for which `--tblout` is identical to
Infernal's. Sizes are lines of Infernal 1.1.5 C, as a guide to effort; much of each file
(alignment, MPI, options mmhm won't offer) need not be ported.

*Phase A: the CM core.* The `.cm` reader (`cm_file.c`, 3,786 lines, of which the text format is
a part), model configuration for local and glocal alignment (`cm_modelconfig.c`, 805), the
window length W and query-dependent bands (`cm_qdband.c`, 1,086), scanning CYK and Inside
without bands and with QDB (in `cm_dpsearch.c`, 4,447), the null3 correction, E-values
from the calibration lines in the model file, and Infernal's tblout. This gives identical
tables for `cmsearch --max` and `--nohmm` with `-g --notrunc`: the searches of tRNAscan-SE's
passes without `--mid`, but not the report it reads (phase D). Done 2026-12-16 (`mmhm cmsearch`,
`dev/README.md`).

*Phase B: the default pipeline without truncated hits.* The HMM filter stages, mostly mmhm's
nhmmer stages with Infernal's thresholds (which depend on the search space size), plus
HMMER's generic glocal Forward and Backward and the envelope definition
(`cm_p7_domaindef.c`, 581); the CP9 HMM built from the CM (`cp9.c`, `cp9_modelmaker.c`,
`cp9_dp.c`: 5,176 together); HMM bands (`hmmband.c`, 5,611, shared with phase C); HMM-banded CYK
and Inside; and the rest of the pipeline (`cm_pipeline.c`, 4,910). This gives identical tables
for default `cmsearch --notrunc`, and for `--mid`.

*Phase C: truncated hits.* Truncated CYK and Inside and their bands
(`cm_dpsearch_trunc.c`, 3,892; `cm_trunc.c`, 784; the truncated parts of `hmmband.c`), used
near sequence ends in the default pipeline. This gives identical tables for
`cmsearch` as the telomere survey runs it. The pipeline report shows how little sequence it touches
(2,440 to 6,040 residues per model per chromosome), so it is mainly a matter of matching
Infernal, not of speed. Done 2026-12-17 (with the truncated alignment and its display; not
`--anytrunc`, which is refused; `dev/README.md`).

*Phase D, a separate decision: tRNAscan-SE.* Both its passes read cmsearch's text report, the
second for its alignments, so replacing it means either writing that report (for `--nohmm`,
CYK alignment in small memory, `cm_dpsmall.c`, 7,122 lines, with parse trees,
`cm_parsetree.c`, and the alignment display, `cm_alidisplay.c`, 1,594) or reimplementing
tRNAscan-SE's organellar mode around the engine. Phase A already covers the expensive part,
the search of whole sequences. The same CYK alignment gives local mode's model coordinates in
the `--nohmm` and `--max` tables.

= Where the speed would come from

Within one thread, the HMM stages gain what nhmmer gained: SSV and Viterbi on AVX2, and the
generic glocal Forward and Backward can be batched the way mmhm's Forward already is. The
banded CYK and Inside are scalar in Infernal; their inner loops over states and band cells
can be laid out for the cache and vectorized across states with care, but how much that
gives can only be measured once phase B exists. Across threads, mmhm's streaming already
runs models × target blocks on every core, and the CM stages for separate envelopes are
independent of each other. No speed-up
should be promised before phase A can be timed on the TR models.

= Testing

As for the HMM programs: golden tables against Infernal for every phase's options, at one and
several threads, on the TR models × genomes (the chromosome-2 run above, a genome with real TR
hits, and contig ends for phase C), tRNAscan-SE's organellar models × RefSeq mitogenomes and
plastomes, and the Rfam intron models × organelles. Stage by stage, an instrumented Infernal
build should dump CYK and Inside scores per window and the bands per envelope, as `p7ref`
dumps HMMER's internals now. tRNAscan-SE's cutoffs are bit scores (15 bits for `-O`), so scores
must match Infernal's, not only the hit lists.

= Decisions to make first

#note(title: "Open questions")[
  Which Infernal version is the reference: the telomere survey uses 1.1.4 (December 2020), tRNAscan-SE
  its bundled 1.1.5 (September 2023, with HMMER 3.4). If their tables differ on the test sets,
  mmhm should follow one, probably 1.1.5.

  Compared 2026-12-16 as the telomere survey runs it (`cmsearch --cpu 8 -E 1e-5 --tblout`, the three
  TR models): *Conger conger* and *Ficedula hypoleuca* give identical tables; *Tiphia femorata*
  gives the same five hits with scores up to 4.8 bits apart (42.3 and 47.1) and a sixth hit in
  1.1.5 only (E = 2.7e-6). With `--nohmm` the two versions agree on those regions (18 of 18
  rows), so the differences come from the HMM filter and band stages (HMMER 3.3 against 3.4),
  not from the CM scores. mmhm follows 1.1.5; phase B will reproduce 1.1.5's HMM stages.

  Whether the telomere survey could run with `--notrunc` meanwhile. It changes hits only where a TR
  is cut by the end of a contig, and it would let phase B replace the TR searches before phase C.

  Whether phase A's first user should be tRNAscan-SE's first pass (the structural-variation pipeline's,
  the slow mode without `--mid`) or whether to go straight on to phase B for the TR searches, which
  cost far more CPU.
]
