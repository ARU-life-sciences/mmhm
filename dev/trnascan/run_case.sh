#!/bin/bash
# Run one dataset x mode case of cases.tsv twice on this node: tRNAscan-SE with every
# cmsearch call on Infernal 1.1.5 (ENGINE=infernal, the baseline) and with the shim
# routing --notrunc calls to mmhm (ENGINE=mmhm, or ENGINE=all for the "all" variant).
# Both go through the same shim (wrap/cmsearch) and the same conf copy.
# Order alternates: odd data rows run the baseline first, even rows the variant first.
#
# Usage: TRNACMP_WORK=DIR run_case.sh [ROW]   (ROW = 1-based data row of cases.tsv; default
#   $LSB_JOBINDEX). DIR (on Lustre) holds bin/mmhm (the frozen binary under test), data/
#   (make_data.sh) and results/; the conf copy is made there on first use.
# Overrides: RESROOT (results dir), TBASE (temp dir), ENGINES (e.g. "mmhm" to run one side).
# Writes results/<id>/<engine>/{out.txt,ss.txt,stats.txt,out.bed,out.gff,out.fa,iso.txt,
#   stdout.txt,stderr.txt,time.txt,cmshim.log} and results/<id>/case.txt.
# Must run inside an LSF job: tRNAscan-SE's temp files go to node-local /tmp.
set -uo pipefail
T=${TRNACMP_WORK:?set TRNACMP_WORK to the work dir}
here=$(cd "$(dirname "$0")" && pwd)
TS=/software/team301/tRNAscan-SE/tRNAscan-SE
CONF=$T/tRNAscan-SE.conf
[[ -s $CONF ]] || sed "s#^infernal_dir:.*#infernal_dir: $here/wrap#" /software/team301/tRNAscan-SE/tRNAscan-SE.conf > "$CONF"
export CMSHIM_MMHM=$T/bin/mmhm
row=${1:-${LSB_JOBINDEX:?need ROW or LSB_JOBINDEX}}
[[ -n ${LSB_JOBID:-} ]] || { echo "run inside an LSF job (node-local /tmp)" >&2; exit 2; }

line=$(awk -F'\t' -v r="$row" 'NR == r + 1' "$here/cases.tsv")
[[ -n $line ]] || { echo "no row $row" >&2; exit 2; }
IFS=$'\t' read -r id dataset threads variant iso fasta args <<< "$line"
read -r -a margs <<< "$args"
fasta=${fasta//'$WORK'/$T}

out=${RESROOT:-$T/results}/$id
mkdir -p "$out"
# The same temp path for both runs, so tRNAscan-SE's 'Temporary directory' line matches.
tbase=${TBASE:-/tmp/trnacmp.$LSB_JOBID.${LSB_JOBINDEX:-0}}
export TMPDIR=$tbase/t

run_one() {
    local eng=$1 d=$out/$1
    rm -rf "$d" "$tbase"; mkdir -p "$d" "$TMPDIR"
    local isoarg=()
    [[ $iso == y ]] && isoarg=(-s iso.txt)
    (
        cd "$d" || exit 1
        CMSHIM_LOG=$d/cmshim.log ENGINE=$eng /usr/bin/time -f '%e %M' -o time.txt \
            "$TS" -c "$CONF" -Q --thread "$threads" "${margs[@]}" \
            -o out.txt -f ss.txt -m stats.txt -b out.bed -j out.gff -a out.fa "${isoarg[@]}" \
            "$fasta" > stdout.txt 2> stderr.txt
        echo "exit $?" >> time.txt
    )
    rm -rf "$tbase"
}

# Warm the page cache (binaries, models, Perl modules, input) so neither run pays for cold reads.
cat "$T/bin/mmhm" /software/team301/tRNAscan-SE/infernal-1.1.5/src/{cmsearch,cmscan} \
    /software/team301/tRNAscan-SE/lib/models/* /software/team301/tRNAscan-SE/lib/tRNAscanSE/*.pm \
    "$TS" "$fasta" > /dev/null 2>&1

if [[ -n ${ENGINES:-} ]]; then read -r -a order <<< "$ENGINES"; elif (( row % 2 == 1 )); then order=(infernal "$variant"); else order=("$variant" infernal); fi
printf 'id\t%s\nrow\t%s\nhost\t%s\njob\t%s\norder\t%s\nargs\t%s\nthreads\t%s\nfasta\t%s\n' \
    "$id" "$row" "$(hostname)" "$LSB_JOBID" "${order[*]}" "$args" "$threads" "$fasta" > "$out/case.txt"
for e in "${order[@]}"; do
    echo "[$(date +%T)] $id: $e" >&2
    run_one "$e"
    echo "[$(date +%T)] $id: $e done: $(tr '\n' ' ' < "$out/$e/time.txt")" >&2
done
