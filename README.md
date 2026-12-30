# mmhm

mmhm is a command-line tool and Rust library for profile searches of DNA, RNA and protein
sequences. It reads HMMER 3 profile HMMs and Infernal 1.1 covariance models, runs HMMER's and
Infernal's searches (hmmsearch, nhmmer, hmmscan, nhmmscan, cmsearch, cmscan), and writes their
tables. It also runs hmmbuild, hmmfetch and hmmalign. It reimplements HMMER 3.4 and Infernal
1.1.5 with the same output, byte for byte, and is faster: AVX2, better threading, and no
per-call overhead.

## Install

```sh
cargo install mmhm                            # the mmhm command
cargo add mmhm --no-default-features          # the library, without the command's dependencies
```

Binaries for Linux x86_64 and macOS (Intel and Apple silicon) are on the
[releases page](https://github.com/ARU-life-sciences/mmhm/releases). Building needs Rust 1.89 or
later; libdeflate and zstd are built from C.

## Usage

```sh
# protein profiles against proteins: per-sequence and per-domain hit tables
mmhm hmmsearch --cpu 8 --tblout hits.tbl --domtblout hits.dom Pfam-A.hmm proteins.fa
# DNA profiles against a genome, both strands; input may be plain, gzip, BGZF or zstd
mmhm nhmmer --cpu 8 --tblout hits.tbl telomere.hmm genome.fa.gz
# each protein against every profile; press a big database once so scans load it faster
mmhm hmmpress Pfam-A.hmm
mmhm hmmscan --cpu 16 --tblout hits.tbl --domtblout hits.dom Pfam-A.hmm proteins.fa
# RNA covariance models (Infernal), glocal; Infernal's report on stdout
mmhm cmsearch -g --mid --cpu 8 --tblout hits.tbl tRNA.cm genome.fa > hits.txt
# a profile HMM from an alignment (Stockholm or aligned FASTA)
mmhm hmmbuild --amino -n kinase kinase.hmm kinase.afa
# sequences aligned to one profile: Stockholm with posterior probabilities
mmhm hmmalign --dna --trim -o aligned.sto model.hmm seqs.fa
```

Each subcommand takes HMMER's or Infernal's options (`-E`, `-T`, `--cut_ga`, `--max`, `--cpu`,
...); `mmhm COMMAND -h` lists them.

| Command | Same as | Does |
|---|---|---|
| `hmmsearch` | HMMER `hmmsearch` | protein profiles against a protein database |
| `nhmmer` | HMMER `nhmmer` | DNA/RNA profiles against DNA/RNA sequences, both strands |
| `hmmscan` | HMMER `hmmscan` | protein sequences against a protein profile database |
| `nhmmscan` | HMMER `nhmmscan` | DNA/RNA sequences against a DNA/RNA profile database, both strands |
| `hmmpress` | (its own cache) | writes `DB.hmm.mmhm`, which the scans read instead of the `.hmm` text |
| `cmsearch` | Infernal `cmsearch` | covariance models against DNA/RNA sequences, both strands |
| `cmscan` | Infernal `cmscan` | DNA/RNA sequences against a covariance-model database |
| `hmmbuild` | HMMER `hmmbuild` | profile HMMs from alignments (Stockholm, aligned FASTA) |
| `hmmfetch` | HMMER `hmmfetch` | models by name or accession; `--index` writes HMMER's SSI index |
| `hmmalign` | HMMER `hmmalign` | sequences aligned to one profile HMM, in HMMER's ten formats |

The scans read the `.hmm` (or `.cm`) text directly: neither `hmmpress` nor `cmpress` is needed.
`hmmpress` only makes loading a large database faster; an out-of-date cache is never used.

Run under the name of a subcommand, mmhm is that program: a link named `cmsearch` to the mmhm
binary runs `mmhm cmsearch`. Tools that call HMMER's or Infernal's programs by name can use
it this way. tRNAscan-SE runs on two such links ([`docs/trnascan.md`](docs/trnascan.md)).

### Library

The library has a search function per program, the readers, and writers for every table and
report. API docs, with a guide and a cookbook: [docs.rs/mmhm](https://docs.rs/mmhm).

```rust
use mmhm::pipeline::{Options, search::search};

fn main() -> mmhm::Result<()> {
    let hmm = mmhm::HmmReader::open("globins4.hmm")?.read()?.expect("a model");
    let seqs = mmhm::seqfile::read_fasta("globins45.fa", hmm.alphabet)?;
    let res = search(&hmm, &seqs, &Options::default())?;
    for hit in &res.hits.hits {
        println!("{}\t{:.1} bits", hit.name, hit.score);
    }
    Ok(())
}
```

## Output

- **Tables:** `--tblout` and `--domtblout` in HMMER's formats, and cmsearch/cmscan `--tblout` in
  Infernal's (`--fmt 1`, `2` or `3` for cmscan). Coordinates are 1-based and inclusive; a hit on
  the reverse strand has its start above its end. Column definitions: the
  [HMMER](http://eddylab.org/software/hmmer/Userguide.pdf) and
  [Infernal](http://eddylab.org/infernal/Userguide.pdf) user guides.
- **stdout:** hmmsearch, nhmmer, hmmscan and nhmmscan print one tab-separated summary line per
  query (hits passing each filter stage, reported and included), not HMMER's text report; `-o FILE`
  writes it to a file. cmsearch and cmscan print Infernal's text report (hits, alignments, pipeline
  statistics), or write it to `-o FILE`. hmmbuild prints HMMER's summary table; hmmalign writes
  the alignment (Stockholm unless `--outformat`); hmmfetch writes the models.
- **Provenance:** each output file starts with one `#mm {json}` line (tool, version, commit,
  arguments, input fingerprints), above HMMER's header. HMMER-style readers skip `#` lines. It is
  never written to a pipe or the terminal; `--no-provenance` or `MM_NO_PROVENANCE=1` leaves it out.
- **stderr:** a run log, as in every mm* tool: a start line, steps with elapsed time, progress for
  searches over 2 s, and a summary with CPU time and peak memory. `-q` keeps only warnings and
  errors, `-v`/`-vv` add detail, `--log FILE` keeps everything. Through a link the log is off
  unless `-v` or `MM_LOG` asks for it.

```
$ mmhm nhmmer tests/data/models/MADE1.hmm tests/data/seqs/dna_target.fa > /dev/null
mmhm 0.1.5 nhmmer · started 2026-12-17 17:57:17 UTC · 8 threads · tests/data/models/MADE1.hmm (14.8 kB), tests/data/seqs/dna_target.fa (336 kB)
mmhm [0:00:00] searching the sequences in tests/data/seqs/dna_target.fa with 1 model
mmhm [0:00:00] searched with 1 model: 5 hits reported
mmhm done in 0.0s · CPU 0.0s · peak memory 14.3 MB
```

## Performance

Seconds; the reference is HMMER 3.4 or Infernal 1.1.5, at the thread counts shown.

| Run (data) | Reference | mmhm |
|---|---|---|
| hmmsearch: Pfam-A × 200 proteins | 222.6 (16 threads) | 48.1 (1 thread), 6.2 (16) |
| nhmmer: 52 telomere-repeat models × *A. thaliana* (139 Mb) | 58.1 (16) | 27.5 (16) |
| hmmscan: Pfam-A × 2,000 ORFs | 848.4 (1) | 52.1 (1), 5.7 (16) |
| cmsearch `-g --mid`: a tRNA model × an archaeal genome (2.9 Mb) | 3.04 (1) | 2.45 (1) |
| cmscan: 440 tRNAs × 22 eukaryotic isotype models | 75.6 (1), 51.2 (4) | 58.6 (1), 25.6 (4) |
| hmmbuild: Pfam 39 seed alignments (53,275) | 5,149 (1) | 1,613 (1) |
| hmmfetch `--index`: Pfam-A (53,275 models) | 77 | 4.4 |

Within a row every run was on the same node (hmmsearch and nhmmer: Xeon Gold 6226R; hmmscan:
EPYC 7713). mmhm uses more memory than HMMER at high thread counts. Each thread keeps its own
matrices (1,955 MB at 16 threads for 10 Dfam TE models, against HMMER's 228 MB). hmmscan reads a
pressed database over 512 MiB from its cache, a block of queries at a time (94 MB for Pfam-A on
one thread). cmsearch reads its target file in windows, as Infernal does (11 MB for a 166 Mb
genome on one thread, against Infernal's 10 MB). A target on stdin is held whole. Scripts, more cases and memory are in [`dev/README.md`](dev/README.md).

**Correctness.** The tables are byte-identical to HMMER 3.4's in every case compared: the golden
cases in `tests/data`, and cluster runs of Pfam-A, Dfam, rRNA and telomere-repeat models against
proteins, organelle genomes and whole assemblies, at 1 to 16 threads. cmsearch and cmscan
reports and tables match Infernal 1.1.5's, apart from the banner's version lines and the CPU time.
With mmhm running every cmsearch and cmscan call (the truncated-tRNA search included),
tRNAscan-SE 2.0.12 wrote the same output as with Infernal in 61 of 61 runs (`dev/trnascan/`).
hmmbuild's models match HMMER's apart from the DATE line (all 53,275 Pfam 39 seed alignments),
and hmmalign's alignments match in all 210 cases compared, in every output format.

## Limitations

- **Models:** covariance models still need Infernal's `cmbuild` and `cmcalibrate` (E-values need
  calibrated models). No `phmmer` or `jackhmmer`.
- **hmmbuild and hmmalign refuse a few options and input formats** with a message (hmmbuild's
  `--wgsc`, `--wblosum`, `--eclust`; hmmalign's `--mapali`): [`docs/hmmbuild.md`](docs/hmmbuild.md),
  [`docs/hmmalign.md`](docs/hmmalign.md).
- **No HMMER pressed files:** mmhm neither reads nor writes `.h3m/.h3f/.h3p/.h3i`.
- **A damaged or truncated compressed file is an error,** where HMMER keeps what `gzip -dc` gave.
- **macOS:** its C library rounds a few `exp`/`log` results differently from glibc, so a score can
  differ in its last printed digit, rarely.

## More

- [`docs/details.md`](docs/details.md): each search's contract, the cache, threads, compressed
  input, provenance, the run log and platforms, in full.
- Apple silicon, and x86_64 CPUs without AVX2, run portable kernels: the same tables, slower.
  `MMHM_PORTABLE=1 cargo build` builds only those on x86_64.
- [`docs/trnascan.md`](docs/trnascan.md): running tRNAscan-SE on mmhm through links;
  [`dev/trnascan/`](dev/trnascan/) has the checks.
- [`trnascan/`](trnascan/README.md): mmhm-trnascan, tRNAscan-SE 2.0.12 ported to Rust on mmhm,
  with tRNAscan-SE's output byte for byte and no Perl or links.
- [`docs/scope.md`](docs/scope.md) and [`docs/design.md`](docs/design.md): scope, the
  compatibility contract, and how results are kept bit-identical.

## Citation and related tools

- [HMMER](http://hmmer.org): Eddy (2011), Accelerated profile HMM searches, *PLoS Comput Biol*
  7:e1002195, [doi:10.1371/journal.pcbi.1002195](https://doi.org/10.1371/journal.pcbi.1002195).
  nhmmer: Wheeler and Eddy (2013), *Bioinformatics* 29:2487,
  [doi:10.1093/bioinformatics/btt403](https://doi.org/10.1093/bioinformatics/btt403).
- [Infernal](http://eddylab.org/infernal/): Nawrocki and Eddy (2013), Infernal 1.1: 100-fold
  faster RNA homology searches, *Bioinformatics* 29:2933,
  [doi:10.1093/bioinformatics/btt509](https://doi.org/10.1093/bioinformatics/btt509).
- [tRNAscan-SE](http://lowelab.ucsc.edu/tRNAscan-SE/), which runs cmsearch and cmscan.
- [mmft](https://crates.io/crates/mmft) reads the sequences; [mm-io](https://github.com/ARU-life-sciences/mmio)
  writes the provenance line and the run log.

## Licence

mmhm is MIT-licensed ([`LICENSE`](LICENSE)). It reimplements parts of [HMMER 3.4](http://hmmer.org)
and its Easel library (Sean R. Eddy and the HMMER development team): their algorithms, numerical
methods and constants, so that its output matches HMMER's bit for bit. HMMER and Easel are BSD
three-clause licensed; their licences are in [`LICENSE-HMMER`](LICENSE-HMMER), which goes with
every copy of mmhm's source and binaries. The covariance-model code (`src/cm/`) reimplements parts
of [Infernal 1.1.5](http://eddylab.org/infernal/) (Eric P. Nawrocki, Sean R. Eddy and others), also
BSD three-clause licensed; its licence is in [`LICENSE-INFERNAL`](LICENSE-INFERNAL).
mmhm-trnascan (`trnascan/`), a port of tRNAscan-SE, is GPL-3.0-or-later and is not part of mmhm.
