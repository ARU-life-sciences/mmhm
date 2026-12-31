#!/bin/bash
# Regenerate tests/data/ref/cmsearch_windows.txt from Infernal 1.1.5, never from mmhm (cm_golden.sh
# runs it too): cmsearch on windows.fa.gz (dev/ref/make_window_targets.py), sequences of up to
# four of cmsearch's 100,000-residue windows with hits across and beside their boundaries, on
# both strands, cut by both ends of the sequences, between short and empty sequences. Each case
# (`== NAME MODEL OPTS`) is cmsearch's report, run in tests/data/cm as `cmsearch --cpu 1
# --tblout T OPTS MODEL windows.fa.gz`, without lines 2-4 (version, copyright, licence), the
# "# CPU time:" line and the "# tabular output of hits:" line (a temporary path), then `@@ tblout`
# and the table without its trailer. tests/cm_windows.rs runs each case as it was made and with
# other threads, segments, a plain file and stdin.
# INFERNAL_SRC is the built Infernal 1.1.5 tree.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
I=${INFERNAL_SRC:?set INFERNAL_SRC to a built Infernal 1.1.5 source tree}
data="$root/tests/data"
w=$(mktemp -d "${TMPDIR:-/tmp}/cmwin.XXXXXX")
trap 'rm -rf "$w"' EXIT
while read -r name model opts; do
  echo "== $name $model $opts"
  # shellcheck disable=SC2086
  (cd "$data/cm" && "$I/src/cmsearch" --cpu 1 --tblout "$w/t" $opts "$model" windows.fa.gz) |
    sed '2,4d' | grep -v '^# CPU time:' | grep -v '^# tabular output of hits:'
  echo "@@ tblout"
  grep -v '^# ' "$w/t" | grep -v '^#$'
done <<'CASES' > "$data/ref/cmsearch_windows.txt"
local tRNA5.c.cm -E 1000
glocal tRNA5.c.cm -g -E 1000
glocal_notrunc_top tRNA5.c.cm -g --notrunc --toponly
trnascan_mid tRNA5.c.cm -g --mid --notrunc -E 1000
anytrunc_bottom tRNA5.c.cm --anytrunc --bottomonly -E 1000
hmmonly tRNA5.c.cm --hmmonly -E 1000
snr75_hmm_anytrunc snR75.c.cm --anytrunc --toponly -E 1000
search_space tRNA5.c.cm -g -Z 10 --incE 1e-5 --acc -E 100
snr75_hmm snR75.c.cm -E 1000
snr75_cm snR75.c.cm -g -E 1000
CASES
