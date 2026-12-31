#!/bin/bash
# Build p7ref against the reference HMMER 3.4 build into target/p7ref (git-ignored).
set -euo pipefail
H=${HMMER_SRC:?set HMMER_SRC to a built HMMER 3.4 source tree}
here=$(cd "$(dirname "$0")" && pwd)
out="$here/../../target/p7ref"
mkdir -p "$(dirname "$out")"
export TMPDIR="$(dirname "$out")"  # gcc temp files, not /tmp
gcc -O2 -std=gnu99 -I"$H/src" -I"$H/src/impl_sse" -I"$H/easel" \
  "$here/p7ref.c" "$H/src/libhmmer.a" "$H/easel/libeasel.a" -lm -lpthread -o "$out"
echo "$out"
