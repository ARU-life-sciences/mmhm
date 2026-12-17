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
# and trio.clanin puts tRNA5 and tRNA in one clan (snR75 in none). Cases with `-o /dev/null`
# check the table alone, to keep the goldens small; the last case is tRNAscan-SE's isotype search
# (`exec_cmscan()` in lib/tRNAscanSE/CM.pm, scan_flag 2), which reads only the table.
# Infernal needs the databases pressed; mmhm reads their text.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
I=${INFERNAL_SRC:-/software/team301/tRNAscan-SE/infernal-1.1.5}
M=${TRNASCAN_MODELS:-/software/team301/tRNAscan-SE/lib/models}
data="$root/tests/data"
mkdir -p "$root/target"
w=$(mktemp -d "$root/target/cmscangolden.XXXXXX")
trap 'rm -rf "$w"' EXIT
cd "$data/cm"
cat tRNA5.c.cm tRNA.c.cm snR75.c.cm > "$w/trio.cm"
cat tRNA5.c.cm tRNA.c.cm > "$w/duo.cm"
cp trio.clanin hb_targets.fa tandem.fa longdesc.fa boundary.fa.gz trnascan.fa mito_q22.fa "$w/"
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
CASES
wc -c "$data/ref/cmscan.txt"
