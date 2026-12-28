# hmmbuild and hmmfetch

`mmhm hmmbuild` and `mmhm hmmfetch` are HMMER 3.4's hmmbuild and hmmfetch: the same options,
the same model files to the byte (apart from `DATE`), the same SSI indexes to the byte, the same
messages. The reference checks are `tests/hmmbuild_ref.rs` and `tests/hmmfetch.rs`, against
goldens written by HMMER itself (`dev/ref/hmmbuild_golden.sh`, `dev/ref/hmmfetch_golden.sh`;
`tests/data/README.md` lists the cases).

## hmmbuild

```sh
mmhm hmmbuild --amino --cpu 1 -o /dev/null -n NAME out.hmm aligned.fa   # as rep runs it
mmhm hmmbuild -n all_tr_seqs tr.hmm all_tr_seqs.aln                      # alphabet guessed
mmhm hmmbuild --cpu 8 Pfam.hmm Pfam-A.seed                               # many alignments
```

Input: Stockholm (one or many alignments; Pfam's one-line format too) or aligned FASTA, plain
or gzip/BGZF/zstd compressed, or stdin with `--informat`. The format is guessed as Easel
guesses it. The alphabet is `--amino`, `--dna`, `--rna` or guessed from the residues.

What is ported, each step as `p7_Builder` does it: fragment marking (`--fragthresh`), relative
weights (`--wpb` Henikoff position-based, the default; `--wnone`; `--wgiven` from `#=GS WT`),
match columns (`--fast` with `--symfrac`, the default; `--hand` from `#=GC RF`), counts from
faux traces, `--maxinsertlen`, the effective sequence number (`--eent` entropy weighting with
`--ere` and `--esigma`, the default; `--enone`; `--eset`), parameter estimation with HMMER's
mixture Dirichlet priors (or `--pnone`, `--plaplace`), annotation (name, accession,
description, GA/TC/NC, RF, MM, CS, consensus, MAP), calibration (`--EmL` .. `--Eft`, `--seed`),
nhmmer's window length for DNA/RNA (`--w_beta`, `--w_length`), and `--popen`/`--pextend`
applied afterwards. `--cpu N` builds alignments in parallel and writes them in input order
(one alignment uses one thread, as in HMMER).

The model file is HMMER 3.4's to the byte apart from the `DATE` line (mmhm writes UTC; HMMER
local time). hmmbuild 3.4 writes no `COM` line (`p7_hmm_AppendComlog` is commented out in
`p7_builder.c`), and neither does mmhm. The `-o` summary is HMMER's apart from its version lines
(mmhm names itself), the CPU time line, and the provenance line `#mm {json}` at its top
(`--no-provenance` or `MM_NO_PROVENANCE=1` drops it). Errors give HMMER's messages.

Refused, with a message: `--wgsc`, `--wblosum`/`--wid`, `--eclust`/`--eid`, `--eentexp`,
`--singlemx`/`--mx`/`--mxfile`, `-O`, `--mpi`, `--stall`; alignments with a `#=GC MM` model
mask; A2M, Clustal, PHYLIP, SELEX and PSI-BLAST input.

Pfam 39's 53,275 seed alignments (Pfam-A.seed) give 53,275 models identical to HMMER's, and
the same summaries. Both tools in the same farm job, one thread: 1,613 s against HMMER's
5,149 s (3.2 times as fast). One sixtieth of them (888 alignments) at `--cpu 1`, 4 and 8:
18.5, 5.2 and 3.6 s against 57.1, 17.8 and 12.0 s; at most 36 MB of memory (HMMER 27 MB).

As rep builds its TE profiles (TE reference proteins clustered with MMseqs2, split by label,
aligned with `mafft --auto --anysymbol`, then one `hmmbuild --amino --cpu 1 -o /dev/null -n
NAME` per alignment): 840 of 840 models identical (every second one of 1,675 groups), 159 s
against HMMER's 531 s. DNA sets (up to 12 TE sequences per label, `mafft --auto`, `hmmbuild
--dna -n NAME`): 138 of 138 identical, 26.2 s against 24.6 s. tr_tert's two alignments
(`all_tr_seqs.aln`, 596 sequences by 1,208 columns, and `all_tr_seqs_viscum.aln`; DNA, the
alphabet guessed, the summary on stdout): identical.

The prior (`esl_mixdchlet_MPParameters`), half of HMMER's time on protein, computes each
LogGamma as Easel does, so that every model is bit-identical, but skips those of zero counts
and does the rest four at a time; nhmmer's window length (MAXL) fills its table a column at a
time. Most of mmhm's time is now calibration's Forward (about 40% for protein, 60% for long
DNA models), the search kernel in `src/dp/fwdback.rs`, which emulates flush-to-zero where
HMMER sets it in the CPU: on DNA, mmhm is about as fast as HMMER.

## hmmfetch

```sh
mmhm hmmfetch --index Pfam-A.hmm              # writes Pfam-A.hmm.ssi, as HMMER does
mmhm hmmfetch Pfam-A.hmm PF00069.17 > pk.hmm  # by name or accession
mmhm hmmfetch -f Pfam-A.hmm keys.txt >> lib.hmm
```

`-f KEYFILE` (first word of each line; a line starting with `#` is a comment), `-o FILE`, `-O`
(a file named after the key), `--index`. Models are read and written again in HMMER3/f, as
HMMER's hmmfetch does (so a 3/a-3/e model comes out as 3/f, with a consensus line, and
Pfam's `BM`/`SM` lines are dropped), byte-identical to HMMER's output.

The index is Easel's SSI format, written byte for byte as `hmmfetch --index` writes it, so each
tool reads the other's. With `DB.ssi` present, models are looked up by key (`-f`: in the key
file's order); without it, the file is scanned once (`-f`: in the file's order), looking only
at each model's NAME and ACC lines and parsing just the models asked for. A gzip, BGZF or zstd
file is read too (HMMER pipes `.gz` through gzip), never indexed. When `DB.h3m` exists (a
HMMER-pressed database), HMMER reads the binary file and its `.h3i` index; mmhm reads the text
and looks keys up the same way, and refuses to `--index` it.

On Pfam-A.hmm (Pfam 39, 53,275 models, 3.6 GB, on Lustre), mmhm against HMMER: `--index` 4.4
s against 77 s (the same 5,274,330-byte index); `-f` with 2,000 keys, no index, 7.2 s against
81 s; with the index 6.8 to 11.6 s against 30 to 51 s in three paired runs (a fourth, 40 s
against 7.7 s, shows how much Lustre varies); every model by name, no index, 142 s against
206 s; the file's last model, no index, 1.3 s against 75 s (HMMER parses every model before it;
mmhm reads only their NAME and ACC lines); one key with the index, 17 ms against 9 ms.

Allowed differences, as the tests have them: HMMER prints its usage on stdout after a
command-line error; when `--index` fails while reading the models, HMMER leaves an empty `.ssi`
behind (mmhm writes nothing); a model cut short by the end of the file counts as the end of the
file in both. mmhm does not parse the models it skips, so a damaged model before the one asked
for stops HMMER but not mmhm.
