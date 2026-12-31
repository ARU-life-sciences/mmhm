#!/bin/bash
# Build cmsearch_dump: the reference Infernal 1.1.5's cmsearch with infernal_dump.patch applied
# to a copy of cm_pipeline.c, which writes the HMM filter stages to $MM_P7DUMP in the format of
# dev/cmp7dump_fmt.rs. The Infernal tree is only read.
#
#     dev/ref/build_p7ref.sh [OUTDIR]        # default target/p7ref (git-ignored)
#     MM_P7DUMP=c.tsv OUTDIR/cmsearch_dump --cpu 0 --notrunc [-Z MB|--FZ MB|--mid|--rfam] M.cm S.fa
#     cargo run --release --example cmp7dump -- [same options] M.cm S.fa > rs.tsv; cmp c.tsv rs.tsv
set -euo pipefail
I=${INFERNAL_SRC:?set INFERNAL_SRC to a built Infernal 1.1.5 source tree}
here=$(cd "$(dirname "$0")" && pwd)
out=${1:-"$here/../../target/p7ref"}
mkdir -p "$out/src"
export TMPDIR="$out"  # gcc temp files, not /tmp
cp "$I/src/cm_pipeline.c" "$I/src/cmsearch.c" "$out/src/"
chmod u+w "$out/src/cm_pipeline.c"
patch -s -d "$out" -p1 < "$here/infernal_dump.patch"
inc=(-I"$I/src" -I"$I/hmmer/src" -I"$I/hmmer/src/impl_sse" -I"$I/easel")
gcc -O3 -pthread "${inc[@]}" -c "$out/src/cm_pipeline.c" -o "$out/cm_pipeline.o"
gcc -O3 -pthread "${inc[@]}" -c "$out/src/cmsearch.c" -o "$out/cmsearch.o"
gcc -O3 -pthread "$out/cmsearch.o" "$out/cm_pipeline.o" "$I/src/libinfernal.a" \
  "$I/hmmer/src/libhmmer.a" "$I/easel/libeasel.a" -lpthread -lm -o "$out/cmsearch_dump"
rm -f "$out/cm_pipeline.o" "$out/cmsearch.o"
echo "$out/cmsearch_dump"
