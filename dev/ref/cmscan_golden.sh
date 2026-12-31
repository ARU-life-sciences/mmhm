#!/bin/bash
# Regenerate tests/data/ref/cmscan.txt from Infernal 1.1.5's cmscan, never from mmhm.
#
# Each case (`== DB QUERY OPTS`) is cmscan's text report on stdout without lines 2-4 (Infernal's
# version, copyright and licence; mmhm names itself there) and the "# CPU time:" lines, then a
# line `=- tblout`, then its --tblout without the comment lines (the trailer has dates and paths;
# the column header lines are kept). Each runs in one directory as
#   cmscan --cpu 1 OPTS --tblout tbl DB QUERY
# where the databases are, from tests/data/cm:
#   trio.cm              tRNA5.c.cm + tRNA.c.cm + snR75.c.cm (no base pairs: glocal, or --nohmm
#                        and --max)
#   duo.cm               tRNA5.c.cm + tRNA.c.cm
# and from tRNAscan-SE 2 (not committed: the test skips their cases when they are missing):
#   TRNAinf-euk-iso      22 isotype models, with trnascan.fa, five tRNAs of tRNAscan-SE's
#                        Demo/Example1.fa with ~10 nt flanks
#   TRNAinf-mito-mammal  22 models, with mito_q22.fa, a sequence emitted from them whose local
#                        alignment to Thr has an EL region of posterior average 0.95 ('9')
# and trio.clanin puts tRNA5 and tRNA in one clan (snR75 in none). The cases without --notrunc
# (or --nohmm/--max) look for truncated hits too, on trunc.fa (tRNAs cut by the ends of their
# sequences, on either strand, in sequences shorter and longer than maxW) and trunc_long.fa.gz
# (one sequence of two 100 kb windows with a cut tRNA at each end; dev/ref/make_trunc_targets.py
# makes both). Local searches of trio.cm search snR75 with its filter HMM alone (Infernal's
# HMM-only pipeline, as --hmmonly does for every model; --nohmmonly turns it off), here also on
# trunc_emit_snR75.fa (emissions of snR75, see cm_golden.sh); --anytrunc adds hits truncated
# anywhere (on trunc_long.fa.gz, two windows, Infernal also takes snR75's window overlap off
# pass 5's residues, though snR75's search has no pass 5); snr_q3.fa is three of those
# emissions, for a report with both summaries and the hits of both kinds; met_q1.fa is a
# euk-Met emission from `CASES=hmmonly dev/ref/cmscan_diff.sh` on which an HMM-only domain
# starts where the one before it ends (searched again, as Infernal does). Cases with `-o /dev/null`
# check the table alone, to keep the goldens small; the last case is tRNAscan-SE's isotype search
# (`exec_cmscan()` in lib/tRNAscanSE/CM.pm, scan_flag 2), which reads only the table.
# Infernal needs the databases pressed; mmhm reads their text.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
I=${INFERNAL_SRC:?set INFERNAL_SRC to a built Infernal 1.1.5 source tree}
M=${TRNASCAN_MODELS:?set TRNASCAN_MODELS to the lib/models folder of a tRNAscan-SE 2.0.12 installation}
data="$root/tests/data"
mkdir -p "$root/target"
w=$(mktemp -d "$root/target/cmscangolden.XXXXXX")
trap 'rm -rf "$w"' EXIT
cd "$data/cm"
cat tRNA5.c.cm tRNA.c.cm snR75.c.cm > "$w/trio.cm"
cat tRNA5.c.cm tRNA.c.cm > "$w/duo.cm"
cp trio.clanin hb_targets.fa tandem.fa longdesc.fa boundary.fa.gz trnascan.fa mito_q22.fa \
  trunc.fa trunc_long.fa.gz trunc_emit_snR75.fa snr_q3.fa met_q1.fa "$w/"
for db in TRNAinf-euk-iso TRNAinf-mito-mammal; do
  for f in "$M/$db" "$M/$db".i1{m,i,f,p}; do ln -s "$f" "$w/"; done
done
cd "$w"
"$I/src/cmpress" trio.cm > /dev/null
"$I/src/cmpress" duo.cm > /dev/null

while read -r db query opts; do
  echo "== $db $query $opts"
  # shellcheck disable=SC2086
  "$I/src/cmscan" --cpu 1 $opts --tblout tbl "$db" "$query" > out
  sed '2,4d' out | grep -v '^# CPU time:' || true
  echo "=- tblout"
  grep -v '^# ' tbl | grep -v '^#$' || true
done <<'CASES' > "$data/ref/cmscan.txt"
trio.cm hb_targets.fa -g --notrunc --fmt 2
duo.cm hb_targets.fa --notrunc -E 100
trio.cm longdesc.fa -g --notrunc -E 1000 --textw 140
trio.cm longdesc.fa -g --rfam --notrunc --notextw --fmt 2
duo.cm longdesc.fa --notrunc --bottomonly -Z 5 --incE 1e-6
duo.cm hb_targets.fa --mid --notrunc --fmt 3 --acc --noali
trio.cm boundary.fa.gz -g --notrunc --noali --fmt 2 -E 1000
TRNAinf-euk-iso trnascan.fa -g --mid --notrunc -T 10 --fmt 2 --noali
TRNAinf-mito-mammal mito_q22.fa --notrunc --fmt 2
trio.cm hb_targets.fa -g --nohmm --fmt 2 -o /dev/null
trio.cm hb_targets.fa --max -T 0 --incT 15 --toponly --fmt 2 -o /dev/null
duo.cm hb_targets.fa --notrunc --F6 0.01 --nonull3 --fmt 2 --oskip -o /dev/null
trio.cm hb_targets.fa -g --notrunc --FZ 500 --fmt 3 -o /dev/null
trio.cm tandem.fa -g --notrunc --fmt 2 --clanin trio.clanin -o /dev/null
trio.cm tandem.fa -g --notrunc --fmt 2 --clanin trio.clanin --oclan --oskip -o /dev/null
TRNAinf-euk-iso trnascan.fa -g --mid --toponly --notrunc --fmt 2 -o /dev/null
duo.cm trunc.fa -E 100
duo.cm trunc_long.fa.gz -g --fmt 3 --noali
duo.cm trunc.fa -g --noali --fmt 2 --oskip -E 1000
trio.cm trunc.fa -g --mid --fmt 2 --clanin trio.clanin --oclan -o /dev/null
duo.cm trunc.fa --rfam --bottomonly --fmt 1 -o /dev/null
duo.cm trunc.fa --mid --toponly -T 5 --fmt 3 -o /dev/null
trio.cm hb_targets.fa --noali --fmt 2
trio.cm trunc_emit_snR75.fa --fmt 2 -E 1000 -o /dev/null
duo.cm hb_targets.fa --hmmonly -E 100
trio.cm hb_targets.fa --hmmonly --hmmmax --hmmnonull2 --noali --fmt 2 --clanin trio.clanin -E 1000
trio.cm trunc_emit_snR75.fa --nohmmonly --fmt 3 -E 1000 -o /dev/null
duo.cm trunc.fa --anytrunc --noali --fmt 2 -E 1000
trio.cm trunc_emit_snR75.fa --anytrunc --fmt 3 -E 1000 -o /dev/null
trio.cm trunc_long.fa.gz --anytrunc --noali --fmt 3
trio.cm snr_q3.fa --noali -E 1000
TRNAinf-euk-iso met_q1.fa --hmmonly --notrunc --hmmF2 0.01 --hmmF3 1e-3 --fmt 2 --oskip --noali
CASES
wc -c "$data/ref/cmscan.txt"
