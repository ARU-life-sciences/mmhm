# mmhm-trnascan

mmhm-trnascan is a command-line tool that finds transfer RNA genes in DNA sequences (FASTA).
It ports [tRNAscan-SE](https://github.com/UCSC-LoweLab/tRNAscan-SE) 2.0.12 to Rust and runs its
Infernal searches in-process on [mmhm](https://github.com/ARU-life-sciences/mmhm). Its predictions, files, messages and exit
codes are tRNAscan-SE's, byte for byte, in every Infernal-based mode.

- Identical to tRNAscan-SE in 295 runs covering every such mode, output file and error path.
- No Perl, temporary files or Infernal; the models come from an installed tRNAscan-SE.

## Install

```sh
cargo install mmhm-trnascan                   # the mmhm-trnascan command
```

Building needs Rust 1.89 or later. Linux and macOS. mmhm-trnascan reads tRNAscan-SE's
covariance models and configuration file from a tRNAscan-SE 2.0.12 installation (for example
`conda install -c bioconda trnascan-se=2.0.12`); it does not bundle them.

## Usage

```sh
conf=$(dirname "$(command -v tRNAscan-SE)")/tRNAscan-SE.conf   # an installed tRNAscan-SE's
# eukaryotic tRNAs in a genome: tabular results, secondary structures, statistics
mmhm-trnascan -c "$conf" -E --thread 8 -o trnas.out -f trnas.ss -m trnas.stats genome.fa
# bacterial genome, with BED and GFF too, and the isotype-model scores
mmhm-trnascan -c "$conf" -B --thread 8 -o out.txt -b out.bed -j out.gff -s iso.txt ecoli.fa
# mitochondrial tRNAs of a mammal, and organellar tRNAs of a plant mitogenome
mmhm-trnascan -c "$conf" -M mammal -o mito.out -f mito.ss mito.fa
mmhm-trnascan -c "$conf" -O -I -o organelle.out plant_mito.fa
# as a drop-in: a link named tRNAscan-SE is tRNAscan-SE
ln -s "$(command -v mmhm-trnascan)" ~/bin/tRNAscan-SE
```

The options are tRNAscan-SE's (`mmhm-trnascan -h` lists them). Without `-c` the configuration
file is `/usr/local/bin/tRNAscan-SE.conf`, as in tRNAscan-SE. `--thread N` is the number of
search threads (Infernal's `--cpu`); the default is 4, or `INFERNAL_NCPU`, at most the number
of CPUs.

| Mode | Option | Models (from the installation) |
|---|---|---|
| eukaryotic (default) | `-E` | eukaryotic, SeC, isotype and intron models |
| bacterial, archaeal | `-B`, `-A` | domain, SeC, isotype; archaeal noncanonical introns |
| general | `-G` | all three domains |
| organellar | `-O` | the organellar model, isotype with `-I` |
| mitochondrial | `-M mammal`, `-M vert` | the mitochondrial isotype models |
| sensitivity | `--mid`, `--max` | Infernal's `--mid` and `--max` filter settings |
| other | `--mt`, `-U`, `-I`, `--match`, `--search` | as in tRNAscan-SE |

Run through links named `EukHighConfidenceFilter` or `MitoHighConfidenceFilter`, the binary is
tRNAscan-SE's two high-confidence filters, with their options and output (`src/hcfilter`).

## Output

The files are tRNAscan-SE's, in its formats (its documentation describes them).

| Option | File |
|---|---|
| `-o` | tabular results (standard output without `-o`); `--detail` and `-H` add columns |
| `-f` | secondary structures |
| `-m` | run statistics |
| `-b`, `-j` | BED (0-based, half-open) and GFF3 (1-based) |
| `-a`, `-s` | tRNA sequences (FASTA) and isotype-model scores |
| `-l`, `-r` | the log and the first-pass results |
| `-F`, `--missed` | false positives, and sequences without hits (FASTA) |

`#` as a file name means tRNAscan-SE's default name: the input's name without its first `.fa`,
plus `.out`, `.ss` and so on. Progress and the run summary go to standard error unless `-q`.

## Performance

| Data (size) | Mode | Threads | tRNAscan-SE on Infernal 1.1.5 | tRNAscan-SE on mmhm | mmhm-trnascan | Peak memory |
|---|---|---|---|---|---|---|
| *E. coli* K-12 MG1655, U00096.3 (4.6 Mb) | `-B` | 1 | 49 s | 40 s | 40 s | 60 MB |
| | | 4 | 26 s | 12 s | 11 s | 109 MB |
| *M. ruminantium* M1, NC_013790.1 (2.9 Mb) | `-A` | 1 | 42 s | 39 s | 31 s | 44 MB |
| | | 4 | 27 s | 11 s | 8.9 s | 84 MB |
| *A. thaliana* mitogenome, NC_037304.1 (368 kb) | `-O` | 1 | 197 s | 220 s | 202 s | 21 MB |
| | | 4 | 66 s | 46 s | 53 s | 35 MB |
| LR738611.1:50000001-58000000 (8 Mb) | `-E` | 1 | 223 s | 177 s | 161 s | 153 MB |
| | | 4 | 171 s | 75 s | 51 s | 283 MB |

Measured with `dev/bench.sh` in one 4-core LSF job on one node: each run twice, in alternating
order; median wall time, and mmhm-trnascan's peak RSS from GNU time. At 1 thread repeats varied
by up to half the median, so differences under 20% there are noise. "tRNAscan-SE on mmhm" is
tRNAscan-SE 2.0.12 with its `cmsearch` and `cmscan` replaced by links to mmhm
([`docs/trnascan.md`](https://github.com/ARU-life-sciences/mmhm/blob/main/docs/trnascan.md)). The searches take about 99% of mmhm-trnascan's
time; it saves Perl's overhead and the process start and model reading of each Infernal call.
All three wrote the same `-o` file in every run.

Correctness: mmhm-trnascan was compared with tRNAscan-SE 2.0.12 on Infernal 1.1.5 in 304 runs.
They cover synthetic edge cases, bacterial and archaeal genomes, 8 Mb eukaryotic slices,
mitochondria and plastids; every mode, output file and error path; 1 and 4 threads. The 295
runs of the modes it covers include 44 that end in an error. In all of them every file, the
standard output and error, and the exit status are identical, after normalising host names,
dates, CPU times and process ids. The other 9 are 7 runs of the refused legacy modes and 2
without a readable configuration file, whose message differs (below). `dev/README.md`
describes the harness.

## Limitations

- The legacy searches (`-L`, `-C`, `-t`, `-e`: tRNAscan 1.4, EufindtRNA and COVE) are refused
  with a message and exit status 3.
- With no first pass (`-O`, `-M`, `--max`), tRNAscan-SE loops for ever on an empty FASTA
  record; mmhm-trnascan reads it and scans nothing in it, as the first pass does in `-E`.
- An output file that is one of the inputs (for example `-a #` on `X.fa`) is refused with exit
  status 3; tRNAscan-SE asks for ever whether to overwrite it, or with `-Q` truncates the input.
- At the end of standard input the overwrite question stops the run ("tRNAscan-SE aborted.")
  instead of asking again for ever.
- `PREFIX.pid` is removed at the end only if `-Y` wrote it; tRNAscan-SE removes any file of
  that name.
- No temporary files are written; "Temporary directory" is still reported. CPU times in `-m`
  are measured in-process. Perl's " at FILE line N." is missing from the end of the message
  for a configuration file that cannot be opened.
- Infernal's error messages are reproduced for sequences it cannot parse (characters such as
  `-`); a `>` inside a sequence line is read as mmhm reads it, not as Easel does.

## More

- `MMHM_TRNASCAN_PROFILE=1` prints the wall time of each kind of search on standard error.
- `INFERNAL_NCPU` sets the default number of threads, as for Infernal.
- Tests: `cargo test -p mmhm-trnascan`; with `MMHM_TRNASCAN_INSTALL` set to a tRNAscan-SE
  installation, the golden tests also compare whole runs with tRNAscan-SE's
  ([`trnascan/dev/README.md`](https://github.com/ARU-life-sciences/mmhm/blob/main/trnascan/dev/README.md)).
- Bugs found in tRNAscan-SE while porting it are reproduced, apart from the hangs and the data
  loss listed above.

## Citation and related tools

- tRNAscan-SE 2.0: Chan PP, Lin BY, Mak AJ, Lowe TM (2021) Nucleic Acids Res 49:9077-9096,
  [doi:10.1093/nar/gkab688](https://doi.org/10.1093/nar/gkab688). Cite it when you use
  mmhm-trnascan; the predictions are its.
- Infernal 1.1: Nawrocki EP, Eddy SR (2013) Bioinformatics 29:2933-2935,
  [doi:10.1093/bioinformatics/btt509](https://doi.org/10.1093/bioinformatics/btt509).
- [mmhm](https://github.com/ARU-life-sciences/mmhm): the HMMER and Infernal reimplementation the searches run on.

## Licence

GPL-3.0-or-later, as a work based on tRNAscan-SE (Patricia Chan, Brian Lin and Todd Lowe); see
`NOTICE` and `LICENSE`. mmhm itself is MIT AND BSD-3-Clause.
