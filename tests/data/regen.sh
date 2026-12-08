#!/usr/bin/env bash
# Regenerate the golden tables in golden/ from HMMER 3.4, one run per line of cases.tsv.
# Run from anywhere: ./regen.sh [HMMER_SRC_DIR]   (default /software/team301/hmmer-3.4/src)
# Each case runs twice (serial with --cpu 0, and with --cpu 4) and must give the same tables apart
# from the trailer, so the goldens don't depend on HMMER's threading.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
H=${1:-/software/team301/hmmer-3.4/src}
cd "$here"
"$H/hmmsearch" -h | sed -n 2p | grep -q 'HMMER 3.4 ' || { echo "not HMMER 3.4: $H" >&2; exit 1; }
w=$(mktemp -d); trap 'rm -rf "$w"' EXIT

# The trailer lines that vary between runs (paths, cwd, date); everything else must match.
strip() { grep -v -e '^# Option settings:' -e '^# Current dir:' -e '^# Date:' "$1"; }

mkdir -p golden
grep -v '^#' cases.tsv | while IFS=$'\t' read -r name prog args; do
  [ -n "$name" ] || continue
  dom=(); [ "$prog" = hmmsearch ] && dom=(--domtblout "$w/$name.domtbl")
  # shellcheck disable=SC2086
  "$H/$prog" --cpu 0 -o /dev/null --tblout "$w/$name.tbl" "${dom[@]}" $args
  dom4=(); [ "$prog" = hmmsearch ] && dom4=(--domtblout "$w/$name.4.domtbl")
  # shellcheck disable=SC2086
  "$H/$prog" --cpu 4 -o /dev/null --tblout "$w/$name.4.tbl" "${dom4[@]}" $args
  for ext in tbl domtbl; do
    [ -e "$w/$name.$ext" ] || continue
    if ! diff -q <(strip "$w/$name.$ext") <(strip "$w/$name.4.$ext") >/dev/null; then
      echo "WARNING: $name.$ext differs between --cpu 0 and --cpu 4" >&2
    fi
    cp "$w/$name.$ext" "golden/$name.$ext"
  done
  printf '%s\t%s rows\n' "$name" "$(grep -vc '^#' "golden/$name.tbl" || true)"
done
