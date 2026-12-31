#!/bin/bash
# Differential test of `mmhm cmsearch` against Infernal 1.1.5's cmsearch on large targets, which
# mmhm reads as Infernal does: once to count the residues, then a segment of 100,000-residue
# windows at a time (src/cm/search.rs, cmsearch_stream). The models are cm_report_diff.sh's;
# the targets are files given in TARGETS (absolute paths, plain or compressed), e.g. pieces of
# assemblies of several Mb and a file of many scaffolds. One model per run, for an LSF array:
#
#   TARGETS="/abs/a.fa /abs/b.fa.gz" dev/ref/cm_window_diff.sh MMHM_BIN WORKDIR INDEX  # 1..17
#   bsub -J 'cmwin[1-17]%7' -n 4 -R 'span[hosts=1] rusage[mem=4G]' -M 4G -W 12:00 -o 'cmwin.%J.%I.log' \
#     env TARGETS="..." "$PWD/dev/ref/cm_window_diff.sh" BIN WORK
#
# Each case runs Infernal with --cpu 1, mmhm with --cpu 1 (compared whole, as cm_report_diff.sh
# compares), and mmhm with --cpu 4 and a window a segment (MMHM_CMSEARCH_SEGMENT=1, so the
# most segment boundaries; compared without the header's thread count). Normalised, and nothing
# else: report lines 2-4 (Infernal's version, copyright, licence), the "# CPU time:" line, the
# tblout's comment lines; at --cpu 4 also "# number of worker threads:". Writes
# WORKDIR/<model>/cases.tsv: model, target, options, cpu1 same/DIFF, cpu4 same/DIFF, Infernal's
# and mmhm's --cpu 1 wall seconds and peak kB, mmhm's --cpu 4 ones, Infernal's hits (truncated);
# or "Infernal refused" and its message (a gzipped target with a file of several models, which
# Infernal can't rewind; mmhm opens the file again for each model).
set -euo pipefail
bin=$1
work=$2
idx=${3:-${LSB_JOBINDEX:?give INDEX or run as an LSF array}}
I=${INFERNAL_SRC:?set INFERNAL_SRC to a built Infernal 1.1.5 source tree}
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
: "${TARGETS:?set TARGETS to the target files (absolute paths)}"
models=(
  "$root/tests/data/cm/tRNA5.c.cm"
  "$I/testsuite/tRNA.c.cm"
  "$I/testsuite/4.c.cm"
  "$I/testsuite/5.c.cm"
  "$I/testsuite/tRNA1415G.c.cm"
  "$I/testsuite/tRNA-Sec.c.cm"
  "$I/testsuite/snR75.c.cm"
  "$I/testsuite/Vault.c.cm"
  "$I/testsuite/srp-euk.c.cm"
  "$I/testsuite/Plant_SRP.c.cm"
  "$I/testsuite/rnaseP-eubact.c.cm"
  "$I/../lib/models/TRNAinf-arch.cm"
  "$I/../lib/models/TRNAinf-bact.cm"
  "$I/../lib/models/TRNAinf-euk.cm"
  "$I/../lib/models/TRNAinf-mito-vert-SerGCT.cm"
  "$I/../lib/models/TRNAinf-arch-5h.cm"
  "$I/../lib/models/TRNAinf-mito-vert-Cys-no-darm.cm"
)
cm=${models[$((idx - 1))]}
name=$(basename "$cm" .cm)
d="$work/$name"
mkdir -p "$d"
cd "$d"
cp "$cm" model.cm
cases=(
  "-E 1"
  "-g -E 1"
  "-g --mid --notrunc"
  "-g --notrunc --toponly -T 10"
  "--hmmonly -E 1"
)
norm_out() { sed '2,4d' "$1" | grep -v '^# CPU time:' || true; }
loose() { grep -v '^# number of worker threads:' || true; }
norm_tbl() { grep -v '^# ' "$1" | grep -v '^#$' || true; }
nhits() { awk '!/^#/ { n++; if ($11 != "no" && $11 != "-") t++ } END { printf "%d hits, %d truncated", n, t }' "$1"; }
timed() { /usr/bin/time -f '%e %M' -o "$1" "${@:2}"; }
: > cases.tsv
n=0
for target in $TARGETS; do
  for opts in "${cases[@]}"; do
    n=$((n + 1))
    mkdir -p r n n4
    # Infernal refuses a gzipped target with a file of several models (it can't rewind it)
    # shellcheck disable=SC2086
    if ! (cd r && timed ../t.r "$I/src/cmsearch" --cpu 1 $opts -o out --tblout tbl ../model.cm \
      "$target" 2>err); then
      printf '%s\t%s\t%s\tInfernal refused: %s\n' "$name" "$(basename "$target")" "$opts" \
        "$(tail -1 r/err)" >> cases.tsv
      continue
    fi
    # shellcheck disable=SC2086
    (cd n && MM_NO_PROVENANCE=1 timed ../t.n "$bin" cmsearch --cpu 1 $opts -o out --tblout tbl \
      ../model.cm "$target" 2>err) || echo "mmhm --cpu 1 failed: $(cat n/err)" >> "case$n.err"
    # shellcheck disable=SC2086
    (cd n4 && MM_NO_PROVENANCE=1 MMHM_CMSEARCH_SEGMENT=1 timed ../t.n4 "$bin" cmsearch --cpu 4 $opts \
      -o out --tblout tbl ../model.cm "$target" 2>err) ||
      echo "mmhm --cpu 4 failed: $(cat n4/err)" >> "case$n.err"
    s1=same s4=same
    { diff <(norm_out r/out) <(norm_out n/out) && diff <(norm_tbl r/tbl) <(norm_tbl n/tbl); } \
      > "case$n.diff" 2>&1 || s1=DIFF
    { diff <(norm_out r/out | loose) <(norm_out n4/out | loose) &&
      diff <(norm_tbl r/tbl) <(norm_tbl n4/tbl); } > "case$n.cpu4.diff" 2>&1 || s4=DIFF
    [ $s1 = same ] && rm -f "case$n.diff"
    [ $s4 = same ] && rm -f "case$n.cpu4.diff"
    if [ $s1 != same ] || [ $s4 != same ]; then
      cp r/out "case$n.ref.out"; cp n/out "case$n.new.out"; cp n4/out "case$n.new4.out"
    fi
    printf '%s\t%s\t%s\tcpu1-%s\tcpu4-%s\t%s\t%s\t%s\t%s\n' "$name" "$(basename "$target")" "$opts" \
      "$s1" "$s4" "$(cat t.r)" "$(cat t.n)" "$(cat t.n4)" "$(nhits r/tbl)" >> cases.tsv
  done
done
rm -rf r n n4 t.r t.n t.n4
cat cases.tsv
