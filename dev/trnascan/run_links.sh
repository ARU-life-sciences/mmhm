#!/bin/bash
# Run one dataset x mode case of cases.tsv twice on this node, as run_case.sh does, but without
# the shim: tRNAscan-SE's infernal_dir is a directory of links named cmsearch and cmscan, to
# Infernal 1.1.5's programs for the baseline ("infernal") and to the mmhm binary for the other
# run ("links": mmhm's argv[0] dispatch, the supported route of docs/trnascan.md). Both runs
# read the same conf copy and the same link directory path; only the links' targets differ.
# MM_LOG and MM_NO_PROVENANCE are unset, so mmhm runs as a user's would (the run log is quiet
# under a subcommand's name; provenance lines are written).
# Order alternates: odd data rows run the baseline first, even rows the links first.
#
# Usage: TRNACMP_WORK=DIR run_links.sh [ROW]   (ROW = 1-based data row of cases.tsv; default
#   $LSB_JOBINDEX). DIR (on a shared filesystem) holds bin/mmhm (the frozen binary under test)
#   and data/ (make_data.sh). Writes results_links/<id>/{infernal,links}/{out.txt,ss.txt,stats.txt,
#   out.bed,out.gff,out.fa,iso.txt,stdout.txt,stderr.txt,time.txt} and results_links/<id>/case.txt
#   (with the banner each link directory's cmsearch -h gives). RESROOT overrides the results dir.
# Needs MMHM_TRNASCAN_INSTALL, INFERNAL_SRC (or CMSHIM_INFERNAL) and the input placeholders'
#   variables, as run_case.sh does.
# Must run inside an LSF job: tRNAscan-SE's temp files, the conf copy and the links go to
# node-local /tmp.
set -uo pipefail
unset MM_LOG MM_NO_PROVENANCE
T=${TRNACMP_WORK:?set TRNACMP_WORK to the work dir}
here=$(cd "$(dirname "$0")" && pwd)
TSI=${MMHM_TRNASCAN_INSTALL:?set MMHM_TRNASCAN_INSTALL to a tRNAscan-SE 2.0.12 installation}
TS=$TSI/tRNAscan-SE
INF=${CMSHIM_INFERNAL:-${INFERNAL_SRC:?set INFERNAL_SRC to a built Infernal 1.1.5 source tree}/src}
MMHM=$T/bin/mmhm
row=${1:-${LSB_JOBINDEX:?need ROW or LSB_JOBINDEX}}
[[ -n ${LSB_JOBID:-} ]] || { echo "run inside an LSF job (node-local /tmp)" >&2; exit 2; }
[[ -x $MMHM ]] || { echo "no $MMHM" >&2; exit 2; }

line=$(awk -F'\t' -v r="$row" 'NR == r + 1' "$here/cases.tsv")
[[ -n $line ]] || { echo "no row $row" >&2; exit 2; }
IFS=$'\t' read -r id dataset threads variant iso fasta args <<< "$line"
read -r -a margs <<< "$args"
fasta=${fasta//'$WORK'/$T}
# inputs outside the work dir are named by placeholders for their folders (README.md)
for v in MMHM_TRNASCAN_INSTALL INFERNAL_SRC TOL_DATA POA_DIR; do
    [[ $fasta == *"\$$v"* ]] || continue
    [[ -n ${!v:-} ]] || { echo "set $v: row $row's input is under it" >&2; exit 2; }
    fasta=${fasta//"\$$v"/${!v}}
done

out=${RESROOT:-$T/results_links}/$id
mkdir -p "$out"
# The same paths for both runs: temp dir (tRNAscan-SE's 'Temporary directory' line), conf, links.
tag=/tmp/trnalinks.$LSB_JOBID.${LSB_JOBINDEX:-0}
tbase=$tag.t bindir=$tag.bin conf=$tag.conf
trap 'rm -rf "$tbase" "$bindir" "$conf"' EXIT
sed "s#^infernal_dir:.*#infernal_dir: $bindir#" "$TSI/tRNAscan-SE.conf" > "$conf"
export TMPDIR=$tbase/t

# Point the link directory at one engine's programs.
point() {
    rm -rf "$bindir"; mkdir -p "$bindir"
    local p
    for p in cmsearch cmscan; do
        if [[ $1 == infernal ]]; then ln -s "$INF/$p" "$bindir/$p"; else ln -s "$MMHM" "$bindir/$p"; fi
    done
}

run_one() {
    local eng=$1 d=$out/$1
    rm -rf "$d" "$tbase"; mkdir -p "$d" "$TMPDIR"
    point "$eng"
    local isoarg=()
    [[ $iso == y ]] && isoarg=(-s iso.txt)
    (
        cd "$d" || exit 1
        /usr/bin/time -f '%e %M' -o time.txt \
            "$TS" -c "$conf" -Q --thread "$threads" "${margs[@]}" \
            -o out.txt -f ss.txt -m stats.txt -b out.bed -j out.gff -a out.fa "${isoarg[@]}" \
            "$fasta" > stdout.txt 2> stderr.txt
        echo "exit $?" >> time.txt
    )
    rm -rf "$tbase"
}

# Warm the page cache (binaries, models, Perl modules, input) so neither run pays for cold reads.
cat "$MMHM" "$INF"/{cmsearch,cmscan} "$TSI"/lib/models/* \
    "$TSI"/lib/tRNAscanSE/*.pm "$TS" "$fasta" > /dev/null 2>&1

if (( row % 2 == 1 )); then order=(infernal links); else order=(links infernal); fi
banner() { point "$1"; "$bindir/cmsearch" -h | grep INFERNAL | head -n1; }
printf 'id\t%s\nrow\t%s\nhost\t%s\njob\t%s\norder\t%s\nargs\t%s\nthreads\t%s\nfasta\t%s\n' \
    "$id" "$row" "$(hostname)" "$LSB_JOBID" "${order[*]}" "$args" "$threads" "$fasta" > "$out/case.txt"
printf 'banner_infernal\t%s\nbanner_links\t%s\nmmhm_sha256\t%s\n' "$(banner infernal)" "$(banner links)" \
    "$(sha256sum "$MMHM" | cut -c1-16)" >> "$out/case.txt"
for e in "${order[@]}"; do
    echo "[$(date +%T)] $id: $e" >&2
    run_one "$e"
    echo "[$(date +%T)] $id: $e done: $(tr '\n' ' ' < "$out/$e/time.txt")" >&2
done
