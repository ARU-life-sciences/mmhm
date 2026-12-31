#!/bin/bash
# Build cmref against the reference Infernal 1.1.5 build into target/cmref (git-ignored).
set -euo pipefail
I=${INFERNAL_SRC:?set INFERNAL_SRC to a built Infernal 1.1.5 source tree}
here=$(cd "$(dirname "$0")" && pwd)
out="$here/../../target/cmref"
mkdir -p "$(dirname "$out")"
export TMPDIR="$(dirname "$out")"  # gcc temp files, not /tmp
gcc -O2 -std=gnu99 -I"$I/src" -I"$I/hmmer/src" -I"$I/hmmer/src/impl_sse" -I"$I/easel" \
  "$here/cmref.c" "$I/src/libinfernal.a" "$I/hmmer/src/libhmmer.a" "$I/easel/libeasel.a" \
  -lm -lpthread -o "$out"
echo "$out"
