#!/bin/bash
# Regenerate the HMMER 3.4 reference dumps for the fixtures (tests/data/ref/profile_dump.tsv,
# scores.tsv, domains.tsv, longtarget.tsv) with p7ref. Run from anywhere; needs the reference
# build (see build.sh).
set -euo pipefail
export LC_ALL=C  # glob in byte order, as the Rust test sorts
here=$(cd "$(dirname "$0")" && pwd)
D="$here/../../tests/data"
p7ref=$("$here/build.sh")
for f in "$D"/models/*.hmm; do "$p7ref" profile "$f"; done > "$D/ref/profile_dump.tsv"
while read -r m s; do "$p7ref" scores "$D/models/$m" "$D/seqs/$s"; done < "$here/score_pairs.txt" > "$D/ref/scores.tsv"
while read -r m s; do "$p7ref" domains "$D/models/$m" "$D/seqs/$s"; done < "$here/score_pairs.txt" > "$D/ref/domains.tsv"
while read -r m s; do "$p7ref" longtarget "$D/models/$m" "$D/seqs/$s"; done < "$here/longtarget_pairs.txt" > "$D/ref/longtarget.tsv"
wc -l "$D/ref/profile_dump.tsv" "$D/ref/scores.tsv" "$D/ref/domains.tsv" "$D/ref/longtarget.tsv"
