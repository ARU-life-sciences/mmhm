# tRNAscan-SE on mmhm

tRNAscan-SE 2 runs Infernal's `cmsearch` and `cmscan` from the directory that the
`infernal_dir` line of its configuration file names. mmhm run under the name of one of its
subcommands (through a link named `cmsearch` or `cmscan`) is that program, so a directory of two
links to mmhm, named in a copy of the configuration file, runs every tRNAscan-SE search on mmhm.
Nothing in the tRNAscan-SE install changes. [`trnascan/`](../trnascan/README.md) has a Rust
port of tRNAscan-SE itself (mmhm-trnascan), which needs neither Perl nor links.

## Set up

```sh
# 1. a directory with two links to the mmhm binary
mkdir -p ~/mmhm-infernal
ln -s "$(command -v mmhm)" ~/mmhm-infernal/cmsearch
ln -s "$(command -v mmhm)" ~/mmhm-infernal/cmscan

# 2. a copy of tRNAscan-SE's configuration file, with infernal_dir pointing there (the file is
#    installed next to the tRNAscan-SE script, e.g. in $CONDA_PREFIX/bin)
conf=$(dirname "$(command -v tRNAscan-SE)")/tRNAscan-SE.conf
sed "s#^infernal_dir:.*#infernal_dir: $HOME/mmhm-infernal#" "$conf" > ~/tRNAscan-SE.mmhm.conf

# 3. run tRNAscan-SE with it
tRNAscan-SE -c ~/tRNAscan-SE.mmhm.conf -O -I -o out.txt mito.fa
```

The copy has to be the whole file: tRNAscan-SE reads only the one configuration file it is
given. A copy of the mmhm binary named `cmsearch` works as a link does, and links to mmhm's
other subcommands (`nhmmer`, `hmmsearch`, `hmmscan`, `nhmmscan`, `hmmpress`) work the same way
for tools that run HMMER's programs by name. mmhm doesn't add a command to make the links: the two
`ln -s` lines are all it takes, and where the links go is the user's choice.

## What changes through a link

- `cmsearch ARGS` runs as `mmhm cmsearch ARGS`: the same options, output and exit codes. Any
  other name (`mmhm`, a renamed binary) leaves mmhm as it is.
- tRNAscan-SE checks its Infernal with `cmsearch -h | grep INFERNAL` against `INFERNAL
  1.1.(\d+) `; mmhm's help starts with `# mmhm 0.1.4, reimplementing INFERNAL 1.1.5 (Sep 2023)`,
  which passes.
- Help and errors name `mmhm cmsearch`; the trailer of `--tblout` names the program as it was
  run (the link's path), as Infernal's does.
- The run log on stderr (start line, steps, summary) is off unless `-v` or `MM_LOG` asks for it,
  as Infernal writes nothing there when all goes well and tRNAscan-SE passes it on to the
  terminal once per call. Warnings and errors are still written; a failed run prints its error
  line alone (`mmhm: error: ...`), without the run's `mmhm failed after ...` summary.
- Output files start with mmhm's provenance line (`#mm {...}`), as they do for `mmhm cmsearch`;
  tRNAscan-SE skips it with the other comment lines. `MM_NO_PROVENANCE=1` leaves it out.

## What was checked

The tests in `tests/argv0.rs` run links made under the build directory: the version check for
`cmsearch` and `cmscan`; every subcommand's help through its link equal to `mmhm NAME -h`; a
cmsearch and a cmscan golden case (Infernal 1.1.5's report and table) through the links, equal to
`mmhm cmsearch` and `mmhm cmscan` bar the trailer's command line and the times; bad arguments,
missing files, and names that are not subcommands.

On the farm, `dev/trnascan/run_links.sh` ran tRNAscan-SE 2.0.12 twice per case, with the
configuration copy's `infernal_dir` holding links to Infernal 1.1.5's programs and then links to
mmhm, over the 61 dataset and mode cases of `dev/trnascan/cases.tsv`: all 61 gave the same output
(505 files, compared byte for byte, dates, host name and CPU times apart; tRNAscan-SE's own
stdout and stderr included), and both runs exited 0 in all 61. On mmhm the whole runs took
4,134 s against 6,127 s on Infernal (1.48x; 1.1-1.2x for most modes at one thread, 1.7x for
`-B --max`, 1.4-2.0x at four threads), on shared nodes. The set-up above, run as written, gave
the same `out.txt` as the install's own configuration. `dev/trnascan/README.md` has the details.

Not covered: tRNAscan-SE modes outside those runs (`-G`, the legacy `-L`/`-C` modes, `-U`
alternate models, `--mt`), and other tools that call Infernal or HMMER by name. A tool that
reads HMMER's long text report (`-o` of nhmmer, hmmsearch and the scans) or its alignments (`-A`)
gets mmhm's short summary instead; cmsearch's and cmscan's reports are Infernal's.
