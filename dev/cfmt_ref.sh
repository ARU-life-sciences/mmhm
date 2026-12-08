#!/bin/bash
# glibc's printf of 200,000 values in HMMER's table formats, for src/cfmt.rs's `many_like_glibc`:
#   dev/cfmt_ref.sh && MMHM_CFMT_REF=target/cfmt_ref.tsv cargo test --lib cfmt
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
t="$here/../target"
mkdir -p "$t"
TMPDIR="$t" gcc -O2 "$here/ref/cfmt_ref.c" -o "$t/cfmt_ref" -lm
"$t/cfmt_ref" > "$t/cfmt_ref.tsv"
echo "$t/cfmt_ref.tsv"
