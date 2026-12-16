#!/bin/bash
# Regenerate tests/data/ref/cm_config.tsv from Infernal (cmref), never from mmhm: one line per
# CM file and mode with the number of bytes and the wsum (sum of byte[i] * (2i+1) mod 2^64) of
# `cmref config MODE FILE`, the `flags` field masked as cmdump prints it.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root="$here/../.."
cmref="$root/target/cmref"
[ -x "$cmref" ] || "$here/build_cm.sh" >/dev/null
for f in "$root"/tests/data/cm/*.cm; do
  for mode in "-g --nohmm" "--nohmm" "-g --max" "--max"; do
    "$cmref" config $mode "$f" | sed 's/\tflags=[0-9a-f]*/\tflags=-/' |
      python3 -c '
import sys
b = sys.stdin.buffer.read(); h = 0
for i, x in enumerate(b): h = (h + x * (2 * i + 1)) % (1 << 64)
print(f"{sys.argv[1]}\t{sys.argv[2]}\t{len(b)}\t{h:016x}")' "$(basename "$f")" "$mode"
  done
done
