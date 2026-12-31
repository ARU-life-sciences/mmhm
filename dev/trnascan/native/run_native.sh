#!/bin/bash
# Run one case of cases.tsv with a tRNAscan-SE program (the reference Perl script, or a port of
# it) and keep everything it wrote, as one tar.gz per case.
#
# Usage, inside an LSF job (tRNAscan-SE writes its temp files under $TMPDIR, node-local /tmp):
#   MMHM_TRNASCAN_INSTALL=TS NATIVE_BIN=PROG NATIVE_OUT=DIR NATIVE_DATA=DIR [NATIVE_RUNS=N] run_native.sh [ROW]
# ROW is the 1-based data row of cases.tsv (default $LSB_JOBINDEX). PROG is a frozen path: it
# runs through a link named tRNAscan-SE (the name a port answers to), from an empty run
# directory in which each @NAME of the case's arguments is a link, named NAME plus the file's
# extension, to the file datasets.tsv gives for NAME. So input and output paths in what the
# program writes are relative, and the same wherever the data are. datasets.tsv names inputs
# outside the data dir by placeholders for their folders ($MMHM_TRNASCAN_INSTALL, $INFERNAL_SRC,
# $TOL_DATA, $POA_DIR), filled in from those variables. TS is the reference tRNAscan-SE 2.0.12.
#
# Placeholders in the arguments: {CONF} = $NATIVE_CONF (default: the reference install's own
# tRNAscan-SE.conf), {DATA} = the data dir, {GC} = the install's lib/gcode directory.
# NATIVE_INFERNAL_DIR=DIR runs with copies of every -c configuration file whose infernal_dir
# line names DIR (the links check: DIR holds cmsearch and cmscan links to mmhm).
# NATIVE_RUNS (default 1; the reference uses 2) runs the case that many times in a row, to
# show nondeterminism.
#
# Every run of a case uses the same temp dir (TMPDIR=/tmp/tsnat.ID/tmp, which tRNAscan-SE
# prints as its "Temporary directory") and the same run dir, so outputs need no path
# normalisation; another run of the same case on the same node waits for the dir (mkdir lock).
# stdin is /dev/null and LC_ALL=C.
#
# Writes DIR/ID.tar.gz holding meta.tsv (case, expanded arguments, host, job, times, sha256 of
# PROG) and, per run N, runN/files/* (every file the program left in the run dir), runN/stdout,
# runN/stderr, runN/exit (exit status; 128+signal if killed), runN/time (GNU time: wall seconds
# and peak RSS in KB).
set -uo pipefail
set -f
export LC_ALL=C
here=$(cd "$(dirname "$0")" && pwd)
TSDIR=${MMHM_TRNASCAN_INSTALL:?set MMHM_TRNASCAN_INSTALL to the reference tRNAscan-SE 2.0.12 installation}
BIN=${NATIVE_BIN:?set NATIVE_BIN to the program to run (frozen path)}
OUT=${NATIVE_OUT:?set NATIVE_OUT to the directory for the tar.gz files}
RUNS=${NATIVE_RUNS:-1}
DATA=${NATIVE_DATA:?set NATIVE_DATA to the data dir (make_native_data.sh)}
CONF=${NATIVE_CONF:-$TSDIR/tRNAscan-SE.conf}
CASES=${NATIVE_CASES:-$here/cases.tsv}
row=${1:-${LSB_JOBINDEX:?need ROW or LSB_JOBINDEX}}
[[ -n ${LSB_JOBID:-} || -n ${NATIVE_ALLOW_LOCAL:-} ]] || { echo "run inside an LSF job (node-local /tmp)" >&2; exit 2; }
[[ -x $BIN ]] || { echo "no program $BIN" >&2; exit 2; }
mkdir -p "$OUT"

line=$(awk -F'\t' -v r="$row" 'NR == r + 1' "$CASES")
[[ -n $line ]] || { echo "no row $row in $CASES" >&2; exit 2; }
IFS=$'\t' read -r id kind dataset threads argstr <<< "$line"
read -r -a toks <<< "$argstr"

declare -A dpath
while IFS=$'\t' read -r name path _; do
    [[ $name == name ]] && continue
    dpath[$name]=${path//'$DATA'/$DATA}
done < "$here/datasets.tsv"

w=/tmp/tsnat.$id
# lock: one run of this case per node at a time; a dir older than a day is stale
until mkdir "$w" 2> /dev/null; do
    if [[ -n $(find "$w" -maxdepth 0 -mmin +1440 2> /dev/null) ]]; then rm -rf "$w"; continue; fi
    sleep 20
done
trap 'rm -rf "$w"' EXIT
mkdir -p "$w/bin" "$w/conf" "$w/pack"
ln -s "$BIN" "$w/bin/tRNAscan-SE"

linkname() {   # NAME -> NAME plus the extension of its file
    local p=${dpath[$1]} ext=.fa
    case $p in *.fasta) ext=.fasta ;; *.fna) ext=.fna ;; *.fas) ext=.fas ;; esac
    printf '%s%s' "$1" "$ext"
}

# conf copy with infernal_dir rewritten (links check); prints the path to use
conf_copy() {
    local src=$1
    if [[ -z ${NATIVE_INFERNAL_DIR:-} || ! -f $src ]]; then printf '%s' "$src"; return; fi
    local dst=$w/conf/$(basename "$src")
    sed "s#^infernal_dir:.*#infernal_dir: $NATIVE_INFERNAL_DIR#" "$src" > "$dst"
    printf '%s' "$dst"
}

args=() links=()
prev=
for t in "${toks[@]}"; do
    t=${t//'{CONF}'/$CONF}
    t=${t//'{DATA}'/$DATA}
    t=${t//'{GC}'/$TSDIR/lib/gcode}
    if [[ $t == @* && -n ${dpath[${t#@}]:-} ]]; then
        links+=("${t#@}")
        t=$(linkname "${t#@}")
    elif [[ $prev == -c || $prev == --conf ]]; then
        t=$(conf_copy "$t")
    fi
    args+=("$t")
    prev=$t
done
# fill in the folder placeholders of the inputs this case links
for name in "${links[@]}"; do
    for v in MMHM_TRNASCAN_INSTALL INFERNAL_SRC TOL_DATA POA_DIR; do
        [[ ${dpath[$name]} == *"\$$v"* ]] || continue
        [[ -n ${!v:-} ]] || { echo "set $v: input $name is under it" >&2; exit 2; }
        dpath[$name]=${dpath[$name]//"\$$v"/${!v}}
    done
done

started=$(date '+%F %T')
for ((n = 1; n <= RUNS; n++)); do
    rm -rf "$w/run" "$w/tmp"
    mkdir -p "$w/run" "$w/tmp"
    for name in "${links[@]}"; do
        ln -sfn "${dpath[$name]}" "$w/run/$(linkname "$name")"
    done
    (
        cd "$w/run" || exit 1
        TMPDIR=$w/tmp /usr/bin/time -f '%e %M' -o "$w/time" "$w/bin/tRNAscan-SE" "${args[@]}" \
            < /dev/null > "$w/stdout" 2> "$w/stderr"
        echo $? > "$w/exit"
    )
    for name in "${links[@]}"; do rm -f "$w/run/$(linkname "$name")"; done
    d=$w/pack/run$n
    mkdir -p "$d"
    mv "$w/run" "$d/files"
    mv "$w/stdout" "$w/stderr" "$w/exit" "$w/time" "$d/"
    left=$(find "$w/tmp" -mindepth 1 | wc -l)
    echo "[$(date +%T)] $id run $n: exit $(cat "$d/exit"), $(head -c 200 "$d/time" | tr '\n' ' '), $left left in TMPDIR" >&2
done
{
    printf 'id\t%s\nkind\t%s\ndataset\t%s\nthreads\t%s\nargs\t%s\n' "$id" "$kind" "$dataset" "$threads" "$argstr"
    printf 'argv\t%s\n' "${args[*]}"
    printf 'program\t%s\nprogram_sha256\t%s\n' "$BIN" "$(sha256sum "$BIN" | cut -d' ' -f1)"
    printf 'host\t%s\njob\t%s[%s]\nstarted\t%s\nended\t%s\nruns\t%s\n' "$(hostname)" "${LSB_JOBID:-}" \
        "${LSB_JOBINDEX:-}" "$started" "$(date '+%F %T')" "$RUNS"
    printf 'infernal_dir_override\t%s\n' "${NATIVE_INFERNAL_DIR:-}"
} > "$w/pack/meta.tsv"
tar -czf "$OUT/.$id.tar.gz.part" -C "$w/pack" . && mv "$OUT/.$id.tar.gz.part" "$OUT/$id.tar.gz"
