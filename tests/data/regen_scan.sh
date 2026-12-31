#!/usr/bin/env bash
# Regenerate the hmmscan golden tables in golden/ from HMMER 3.4, one run per line of
# scan_cases.tsv. Run from anywhere: ./regen_scan.sh HMMER_SRC_DIR
#   (the src/ folder of a built HMMER 3.4; set TMPDIR to put the temporary folder elsewhere)
# hmmscan needs its database pressed. Each database is copied to a temporary folder and pressed
# there, so no pressed file is kept, and HMMER runs in that folder with the cases' relative
# paths (seqs/ is a link), so the trailers name the same files mmhm's do. As regen.sh does, each
# case runs with --cpu 0 and --cpu 4, and the script warns if the tables differ. A case whose
# exit is "fail" must make HMMER stop with an error: its tables hold the queries before it.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
H=${1:?usage: regen_scan.sh HMMER_SRC_DIR}
cd "$here"
"$H/hmmscan" -h | sed -n 2p | grep -q 'HMMER 3.4 ' || { echo "not HMMER 3.4: $H" >&2; exit 1; }
w=$(mktemp -d); trap 'rm -rf "$w"' EXIT
mkdir "$w/out"
ln -s "$here/seqs" "$w/seqs"

# The trailer lines that vary between runs (paths, cwd, date); everything else must match.
strip() { grep -v -e '^# Option settings:' -e '^# Current dir:' -e '^# Date:' "$1" || true; }
# The goldens keep no local paths: those trailer lines are skipped by the tests, so the program's
# folder comes out of the option line, and the current dir becomes ".".
tidy() { sed -e "/^# Option settings:/s|$H/||" -e 's|^\(# Current dir: *\).*|\1.|' "$1"; }

mkdir -p golden
grep -v '^#' scan_cases.tsv | while IFS=$'\t' read -r name want args; do
  [ -n "$name" ] || continue
  # shellcheck disable=SC2086
  for a in $args; do
    case $a in
      *.hmm) [ -e "$w/$a" ] || {
          mkdir -p "$w/$(dirname "$a")"; cp "$a" "$w/$a"; "$H/hmmpress" "$w/$a" > /dev/null; } ;;
    esac
  done
  for cpu in 0 4; do
    st=0
    # shellcheck disable=SC2086
    (cd "$w" && "$H/hmmscan" --cpu $cpu -o /dev/null --tblout "out/$name.$cpu.tbl" \
      --domtblout "out/$name.$cpu.domtbl" $args) 2> "$w/out/$name.$cpu.err" || st=$?
    if { [ "$want" = ok ] && [ $st != 0 ]; } || { [ "$want" = fail ] && [ $st = 0 ]; }; then
      echo "$name --cpu $cpu: exit $st, expected $want" >&2
      cat "$w/out/$name.$cpu.err" >&2
      exit 1
    fi
  done
  for ext in tbl domtbl; do
    if ! diff -q <(strip "$w/out/$name.0.$ext") <(strip "$w/out/$name.4.$ext") > /dev/null; then
      echo "WARNING: $name.$ext differs between --cpu 0 and --cpu 4" >&2
    fi
    tidy "$w/out/$name.0.$ext" > "golden/$name.$ext"
  done
  printf '%s\t%s rows\t%s\n' "$name" "$(grep -vc '^#' "golden/$name.tbl" || true)" \
    "$(head -c 100 "$w/out/$name.0.err" | tr '\n' ' ')"
done
