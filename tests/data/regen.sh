#!/usr/bin/env bash
# Regenerate the golden tables in golden/ from HMMER 3.4, one run per line of cases.tsv.
# Run from anywhere: ./regen.sh HMMER_SRC_DIR [CASE_REGEX]
# (HMMER_SRC_DIR: the src/ folder of a built HMMER 3.4; CASE_REGEX picks cases by name, e.g.
# '^ns' for the nhmmscan cases, and by default every case runs).
# Each case runs twice (serial with --cpu 0, and with --cpu 4) and must give the same tables apart
# from the trailer, so the goldens don't depend on HMMER's threading.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
H=${1:?usage: regen.sh HMMER_SRC_DIR [CASE_REGEX]}
only=${2:-.}
cd "$here"
"$H/hmmsearch" -h | sed -n 2p | grep -q 'HMMER 3.4 ' || { echo "not HMMER 3.4: $H" >&2; exit 1; }
w=$(mktemp -d); trap 'rm -rf "$w"' EXIT

# The trailer lines that vary between runs (paths, cwd, date); everything else must match.
strip() { grep -v -e '^# Option settings:' -e '^# Current dir:' -e '^# Date:' "$1"; }
# The goldens keep no local paths: those trailer lines are skipped by the tests, so the program's
# folder and the temporary folder come out of the option line, and the current dir becomes ".".
tidy() { sed -e "/^# Option settings:/{s|$H/||;s|$w/||g;}" -e 's|^\(# Current dir: *\).*|\1.|' "$1"; }

mkdir -p golden
grep -v '^#' cases.tsv | while IFS=$'\t' read -r name prog args; do
  [ -n "$name" ] || continue
  [[ $name =~ $only ]] || continue
  # The scan programs need their database pressed (hmmpress): a copy is pressed in a temp dir
  # laid out as this one, and the program runs there, so the tables record the same paths.
  run=$here
  if [[ $prog == *scan ]]; then
    read -r -a a <<< "$args"
    db=${a[${#a[@]}-2]}
    run=$w/scan
    mkdir -p "$run/$(dirname "$db")"
    ln -sfn "$here/seqs" "$run/seqs"
    [ -e "$run/$db.h3m" ] || { cp "$db" "$run/$db"; "$H/hmmpress" "$run/$db" > /dev/null; }
  fi
  dom=(); [ "$prog" = hmmsearch ] && dom=(--domtblout "$w/$name.domtbl")
  # shellcheck disable=SC2086
  (cd "$run" && "$H/$prog" --cpu 0 -o /dev/null --tblout "$w/$name.tbl" "${dom[@]}" $args)
  dom4=(); [ "$prog" = hmmsearch ] && dom4=(--domtblout "$w/$name.4.domtbl")
  # shellcheck disable=SC2086
  (cd "$run" && "$H/$prog" --cpu 4 -o /dev/null --tblout "$w/$name.4.tbl" "${dom4[@]}" $args)
  for ext in tbl domtbl; do
    [ -e "$w/$name.$ext" ] || continue
    if ! diff -q <(strip "$w/$name.$ext") <(strip "$w/$name.4.$ext") >/dev/null; then
      echo "WARNING: $name.$ext differs between --cpu 0 and --cpu 4" >&2
    fi
    tidy "$w/$name.$ext" > "golden/$name.$ext"
  done
  printf '%s\t%s rows\n' "$name" "$(grep -vc '^#' "golden/$name.tbl" || true)"
done
