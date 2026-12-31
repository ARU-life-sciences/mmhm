#!/bin/bash
# Regenerate the CM goldens in tests/data/ref from Infernal 1.1.5, never from mmhm:
#   cm_config.tsv  per CM file and mode: bytes and wsum (sum of byte[i] * (2i+1) mod 2^64) of
#                  `cmref config MODE FILE`, the `flags` field masked as cmdump prints it
#   cm_scan.tsv    per scan mode: bytes and wsum of `cmref scan MODE -T -50 tRNA5.c.cm targets.fa`
#   cmsearch.txt   cmsearch's --tblout without its trailer, for each target and set of options
#                  (`== TARGET OPTS`)
# INFERNAL_SRC is the built Infernal 1.1.5 tree (cmref links it; cmsearch is its binary).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
I=${INFERNAL_SRC:?set INFERNAL_SRC to a built Infernal 1.1.5 source tree}
cmref="$root/target/cmref"
[ -x "$cmref" ] || "$here/build_cm.sh" >/dev/null
data="$root/tests/data"
wsum() {
  python3 -c '
import sys
b = sys.stdin.buffer.read(); h = 0
for i, x in enumerate(b): h = (h + x * (2 * i + 1)) % (1 << 64)
print("\t".join(sys.argv[1:]) + f"\t{len(b)}\t{h:016x}")' "$@"
}

for f in "$data"/cm/*.cm; do
  for mode in "-g --nohmm" "--nohmm" "-g --max" "--max"; do
    "$cmref" config $mode "$f" | sed 's/\tflags=[0-9a-f]*/\tflags=-/' | wsum "$(basename "$f")" "$mode"
  done
done > "$data/ref/cm_config.tsv"

for mode in "-g --qdb 1 --null3" "-g --inside --qdb 2 --null3" "-g --inside" "--qdb 1" \
            "--inside --null3"; do
  "$cmref" scan $mode -T -50 "$data/cm/tRNA5.c.cm" "$data/cm/targets.fa" | wsum "$mode"
done > "$data/ref/cm_scan.tsv"

w=$(mktemp -d "$root/target/cmgolden.XXXXXX")
trap 'rm -rf "$w"' EXIT
# boundary.fa.gz: one 100,200-residue sequence with a tRNA (bottom strand) across the end of
# the first 100,000-residue window, so overlapping hits from two windows must be resolved
# a case may start with its model (default tRNA5.c.cm), as in cmsearch_report.txt below
while read -r target opts; do
  echo "== $target $opts"
  model=tRNA5.c.cm
  if [[ $target == *.cm ]]; then
    model=$target target=${opts%% *} opts=${opts#* }
  fi
  (cd "$data/cm" && "$I/src/cmsearch" --cpu 0 $opts --tblout "$w/t" "$model" "$target" >/dev/null)
  rg -v '^# ' "$w/t" | rg -v '^#$'
done <<'CASES' > "$data/ref/cmsearch.txt"
targets.fa -g --nohmm --notrunc -E 1000
targets.fa -g --max --notrunc -E 1000
targets.fa -g --max --notrunc -T -5 --incT 10 --bottomonly
targets.fa -g --nohmm --notrunc -Z 5 --incE 1e-10 --toponly --nonull3
boundary.fa.gz -g --nohmm --notrunc -E 1000
targets.fa -g --notrunc -E 1000
targets.fa --mid --notrunc -E 1000
boundary.fa.gz -g --notrunc -E 1000
trunc.fa -g --toponly -E 1000
trunc.fa -E 1000
trunc.fa -g --mid -E 1000
trunc.fa --rfam -E 1000
targets.fa -g -E 1000
trunc_long.fa.gz -g -E 1000
boundary.fa.gz -E 1000
trunc.fa --hmmonly -E 1000
trunc_emit_tRNA5.fa --anytrunc -E 1000
trunc.fa --anytrunc --toponly -E 1000
snR75.c.cm trunc_emit_snR75.fa -E 1000
snR75.c.cm trunc_emit_snR75.fa --hmmmax --bottomonly -E 1000
CASES

# --hmmonly searches every model with its filter HMM alone, as the local cases on snR75.c.cm
# (no base pairs) do unless --nohmmonly; --anytrunc adds pass 5 (hits truncated anywhere)

# trunc.fa and trunc_long.fa.gz (dev/ref/make_trunc_targets.py) have tRNAs cut by the ends of
# their sequences, for the passes that look for truncated hits (no --notrunc);
# trunc_emit_tRNA5.fa and trunc_emit_snR75.fa are the targets `CASES=trunc
# dev/ref/cm_report_diff.sh` makes for its models 1 and 7 (emissions cut at either end or both,
# then targets.fa), kept because they catch mutants of the truncated passes that trunc.fa
# doesn't (dev/README.md); inner_tRNA.fa is three of the targets `CASES=anytrunc` makes for
# tRNA.c (two pieces of emissions cut at both ends between random flanks, one emission cut by
# both ends of its sequence), where pass 5's envelope scores sit near the F5 threshold

# cmsearch_report.txt: cmsearch's text report on stdout (`== TARGET OPTS`), run in tests/data/cm
# as `cmsearch --cpu 1 OPTS tRNA5.c.cm TARGET`, without lines 2-4 (Infernal's version, copyright
# and licence, where mmhm names itself) and the "# CPU time:" line; longdesc.fa has long
# names and descriptions, so every place the report cuts text to its width is exercised;
# snR75.c.cm (Infernal's testsuite) has no base pairs, which -g searches with the CM
while read -r target opts; do
  echo "== $target $opts"
  # a case may start with its model (default tRNA5.c.cm)
  model=tRNA5.c.cm
  if [[ $target == *.cm ]]; then
    model=$target target=${opts%% *} opts=${opts#* }
  fi
  # shellcheck disable=SC2086
  (cd "$data/cm" && "$I/src/cmsearch" --cpu 1 $opts "$model" "$target") | sed '2,4d' |
    grep -v '^# CPU time:'
done <<'CASES' > "$data/ref/cmsearch_report.txt"
targets.fa -g --nohmm -E 1000
targets.fa --nohmm --notrunc -E 1000
targets.fa --max -E 100 --bottomonly
targets.fa -g --max -T -2 --acc --textw 130
targets.fa --nohmm --noali --toponly
targets.fa --nohmm --notextw -T 20 --incT 40
boundary.fa.gz --nohmm -E 1000
longdesc.fa --nohmm -E 1000
longdesc.fa -g --max -E 1000 --textw 140
longdesc.fa -g --nohmm --notextw -E 1000
targets.fa -g --notrunc
targets.fa --notrunc -E 1000
targets.fa -g --mid --notrunc -T 5 --acc
targets.fa --mid --Fmid 0.1 --notrunc --notextw
targets.fa -g --rfam --notrunc -E 1000
targets.fa -g --notrunc --F6 0.01 --bottomonly -E 1000
boundary.fa.gz -g --notrunc -E 1000
longdesc.fa --notrunc -E 1000 --FZ 500
snR75.c.cm targets.fa -g --notrunc -E 1000
snR75.c.cm targets.fa -g --mid --notrunc -E 1000
trunc.fa -g --toponly --notextw -T 10
trunc.fa -E 1000
trunc.fa -g --mid -E 1000 --acc
trunc.fa --rfam --notextw -E 1000
trunc_long.fa.gz -g -E 1000
targets.fa -E 1000
longdesc.fa -g -E 1000
snR75.c.cm trunc.fa -g -E 1000
trunc_emit_tRNA5.fa -g -E 1000
snR75.c.cm trunc_emit_snR75.fa -g -E 1000
snR75.c.cm trunc_emit_snR75.fa -E 1000
snR75.c.cm targets.fa --notextw --acc
snR75.c.cm trunc_emit_snR75.fa --hmmF1 0.1 --hmmF2 0.01 --hmmF3 0.001 --hmmnobias --hmmnonull2 -T 10
snR75.c.cm trunc_emit_snR75.fa --hmmmax --toponly --noali -E 1000
snR75.c.cm trunc.fa --nohmmonly -E 1000
trunc.fa --hmmonly --acc -E 1000
trunc.fa --anytrunc -E 1000
trunc_emit_tRNA5.fa --anytrunc --noali --bottomonly -E 1000
tRNA.c.cm inner_tRNA.fa --anytrunc -E 1000
CASES

# cmsearch_windows.txt: targets longer than a window (its own script, which documents it)
"$here/cm_window_golden.sh"
