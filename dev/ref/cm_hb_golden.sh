#!/bin/bash
# Regenerate tests/data/ref/cm_hb.tsv from Infernal 1.1.5, never from mmhm: for each case
# (command, options, target file in tests/data/cm), the bytes and wsum (sum of
# byte[i] * (2i+1) mod 2^64) of `cmref_hb CMD OPTS tRNA5.c.cm TARGETS` (cp9: the model only).
# The cases cover the CP9 HMM, HMM bands (whole strands, windows, another tau), HMM banded CYK
# and Inside scans (null3, glocal, cutoffs) and HMM banded alignments (optimal accuracy,
# glocal, weak hits, and the CYK fallback and too-big hits with a small --amx). Scans and
# alignments use hb_targets.fa, ten of targets.fa's sequences, to keep the debug test short.
# tests/cm_hb_ref.rs checks mmhm against it.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
cmref="${CMREF_HB:-$root/target/cmref_hb}"
[ -x "$cmref" ] || "$here/build_cm_hb.sh" >/dev/null
data="$root/tests/data"
wsum() {
  python3 -c '
import sys
b = sys.stdin.buffer.read(); h = 0
for i, x in enumerate(b): h = (h + x * (2 * i + 1)) % (1 << 64)
print("\t".join(sys.argv[1:]) + f"\t{len(b)}\t{h:016x}")' "$@"
}

while IFS='|' read -r cmd opts targets; do
  if [ "$cmd" = cp9 ]; then
    "$cmref" cp9 $opts "$data/cm/tRNA5.c.cm" | wsum "$cmd" "$opts" "$targets"
  else
    "$cmref" "$cmd" $opts "$data/cm/tRNA5.c.cm" "$data/cm/$targets" | wsum "$cmd" "$opts" "$targets"
  fi
done <<'CASES' > "$data/ref/cm_hb.tsv"
cp9||-
cp9|-g|-
bands||targets.fa
bands|-g|targets.fa
bands|--win 40 --tau 1e-4|targets.fa
scan||hb_targets.fa
scan|--inside --null3|hb_targets.fa
scan|-g --inside -T -10|hb_targets.fa
scan|--win 40 -T -5|hb_targets.fa
align||hb_targets.fa
align|-T -20|hb_targets.fa
align|-g -T -20|hb_targets.fa
align|--win 60 --amx 0.2 -T -20|hb_targets.fa
CASES
