# mmhm: details

The longer notes behind the README: what each search matches, the cache, threads, input,
provenance, the run log and platforms. The reference checks and timings themselves are in
[`dev/README.md`](../dev/README.md); the scope and the compatibility contract in
[`scope.md`](scope.md); how results are kept bit-identical in [`design.md`](design.md).

## The HMMER searches

mmhm reads HMMER 3 model files and writes HMMER's `--tblout`/`--domtblout` tables for HMMER's four
search programs: DNA profile search (`nhmmer`/`nhmmscan`) and protein profile search
(`hmmsearch`/`hmmscan`). It aims for the same hits and E-values as HMMER 3.4, and to be faster:
AVX2, better threading, and no per-call overhead.

`mmhm hmmsearch` and `mmhm nhmmer` work, with HMMER's options, and their tables are byte-identical
to HMMER 3.4's on every case compared so far (the golden cases in `tests/data`, and farm
comparisons over Pfam-A, Dfam, rRNA and telomere-repeat models against proteins, organelle genomes
and whole assemblies; `dev/README.md` has the details). `mmhm hmmscan` and `mmhm nhmmscan` work
too, with the same contract (hmmscan: Pfam-A against proteins and ORFs; nhmmscan: organelle, rRNA
and telomere-repeat model databases against mitogenomes, plastomes and Arabidopsis). The scope,
the build order and the compatibility contract are in [`scope.md`](scope.md).

## cmsearch

`mmhm cmsearch` is Infernal's cmsearch: it reads Infernal 1.1 covariance models (calibrated, as
E-values need) and writes Infernal 1.1.5's text report (hit list, alignments with posterior
probabilities, pipeline statistics) and `--tblout`, local or glocal (`-g`), with Infernal's
default pipeline (HMM filters, then the HMM-banded CYK filter, Inside and optimal-accuracy
alignment), `--mid`, `--rfam`, `--nohmm` or `--max`, and hits truncated at the ends of the
targets (as Infernal, unless `--notrunc`; `--nohmm` and `--max` never look for them). Reports and
tables are identical to Infernal's on the cases compared (`tests/data/ref`, `dev/README.md`),
apart from the banner's version lines and the CPU time. Local searches of models without base
pairs use the filter HMM alone, as Infernal's do (`--hmmonly` does it for every model), and
`--anytrunc` finds hits truncated anywhere in the targets.
[`cm-scope/cm-scope.typ`](cm-scope/cm-scope.typ) has the plan. These cover the searches
tRNAscan-SE runs; its isotype step is `cmscan` (below). With mmhm running every cmsearch and
cmscan call, tRNAscan-SE 2.0.12 wrote the same output as with Infernal in 61 of 61 runs
(`dev/trnascan/`; its 37 truncated-tRNA searches took 44.2 s against 48.2 s). With `--nohmm`
and `--max` it is 1.6 and 1.5 times faster than Infernal 1.1.5 on an archaeal genome (4 threads
each), and with the HMM filters 1.1 to 1.2 times faster on one thread (local default 1.34 s
against 1.49 s, `-g --mid` 2.45 s against 3.04 s; `dev/README.md` has the table). With truncated hits it is 1.0 to 1.3 times as fast on one thread (`-g` 1.05 s
against 1.15 s, `--mid` 3.43 s against 4.15 s; tRNAscan-SE's `-g --toponly --notextw` on 1,120
tRNAs with flanks, 26.6 s against 32.6 s).

```sh
mmhm cmsearch -g --mid --cpu 8 --tblout hits.tbl tRNA.cm genome.fa > hits.txt
```

## cmscan

`mmhm cmscan` is Infernal's cmscan on the same terms: each query sequence against every model of a
CM database, with cmsearch's pipelines and options (hits truncated at the ends of the queries
included, unless `--notrunc`, and anywhere with `--anytrunc`), the report and `--tblout` (`--fmt 1`,
`2` or `3`; format 2 marks the hits that overlap a better one of another model, with
`--clanin`, `--oclan` and `--oskip`). It reads the database's text, so it needs no `cmpress` (Infernal's
cmscan does). Reports and tables are identical to Infernal 1.1.5's on the cases compared
(`tests/data/ref/cmscan.txt`, `dev/README.md`), at any `--cpu`, tRNAscan-SE's isotype search
among them. On that search (440 tRNAs against the 22 eukaryotic isotype models) it takes 58.6 s
against Infernal's 75.6 s on one thread and 25.6 s against 51.2 s on four, using 79 MB against
42 MB:

```sh
mmhm cmscan -g --mid --toponly --notrunc --cpu 4 --fmt 2 --tblout iso.tbl -o iso.out TRNAinf-euk-iso tRNAs.fa
```

## The cache: `mmhm hmmpress`

The scans need no pressing: they read the `.hmm` text. For a big database read often, press it
once:

```sh
mmhm hmmpress Pfam-A.hmm              # writes Pfam-A.hmm.mmhm (one file; -f to replace it)
mmhm hmmscan --cpu 16 --tblout hits.tbl --domtblout hits.dom Pfam-A.hmm proteins.fa
```

The scans then read `DB.hmm.mmhm` instead of the text while it matches the database (its size,
mtime and a fingerprint of its ends); a cache that is out of date or damaged is never used: the
text is parsed instead, with a warning to rerun `mmhm hmmpress -f`. `--no-cache` ignores it. The
cache is mmhm's own (not HMMER's `.h3m/.h3f/.h3p/.h3i`, which mmhm neither reads nor writes).

## Threads

mmhm's scan tables are HMMER's `--cpu 0` tables at any thread count. HMMER's own can change with
`--cpu`, in one place: hmmscan sizes the tblout name column from every hit it kept, and each
worker thread keeps hits by an E-value worked out from the models it has seen so far, so with more
threads an unreported hit can widen the column (seen for 1 of 20,000 ORFs against Pfam-A).

## Compressed input

Sequence files can be plain, gzip (BGZF included) or zstd, recognised from their first bytes
whatever they are called; HMMER reads gzip `.gz` files. Compressed input is decoded on up to four
threads by [mmft](https://crates.io/crates/mmft), whose libdeflate and zstd are built from C. A
damaged or truncated file is an error, where HMMER keeps what `gzip -dc` gave it.

## Provenance

Like every mm* tool, mmhm writes a provenance line (`#mm {json}`: tool, version, commit,
arguments, input fingerprints; [mm-io](https://github.com/ARU-life-sciences/mmio)) as the first
line of each output file, above HMMER's own header. HMMER-style readers skip `#` lines. It is
never written into a pipe or the terminal, and `--no-provenance` or `MM_NO_PROVENANCE=1` leaves it
out, as byte for byte comparisons with HMMER need.

## The run log on stderr

What mmhm is doing goes to stderr, as mm-io's run log (HMMER writes nothing there); for HMMER's
tutorial nhmmer search:

```
mmhm 0.1.1 nhmmer · started 2026-12-14 00:29:51 UTC · 4 threads · MADE1.hmm (14.8 kB), dna_target.fa (336 kB)
mmhm [0:00:00] searching the sequences in dna_target.fa with 1 model
mmhm [0:00:00] searched with 1 model: 5 hits reported
mmhm done in 0.0s · CPU 0.0s · peak memory 13.6 MB
```

`-q` (or `MM_LOG=quiet`) leaves only warnings and errors: a run that fails prints its error line
alone, and with `--log FILE` the summary of the failure too;
`-v` adds details such as where a scan's models came from, and `-vv` debug lines. `--log FILE`
writes everything, with clock times, to FILE. A search that takes more than two seconds also shows
its progress: through the sequence file that nhmmer, hmmscan and nhmmscan stream (a percentage,
rate and time left for plain text; an amount read and a rate for compressed files and stdin), and
in models searched for hmmsearch, which reads its targets first. On a terminal it is one line
redrawn in place, in a file or pipe a line every 30 s; `MM_PROGRESS=never` turns it off. The
tables are the same at every level.

## Platforms

Release binaries are built for Linux x86_64 and macOS (Intel and Apple silicon). On x86_64 the
kernels use SSE, and AVX2 and AVX-512 where the CPU has them (chosen at run time). Apple silicon
runs portable versions of every kernel: plain Rust loops that the compiler turns into NEON vector
instructions. x86_64 CPUs without AVX2 run the portable filters. The tables are the same; the
searches are slower. `MMHM_PORTABLE=1 cargo build` makes an x86_64 build use only the portable
versions, which is how they are tested here.

Like HMMER, mmhm takes `exp` and `log` from the C library, and macOS's rounds a few results
differently from glibc's. A score can therefore differ in its last bit from a Linux run, and in
rare cases in its last printed digit. The test tables come out the same on the Mac CI runners as
HMMER's on Linux.
