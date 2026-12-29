#!/bin/bash
# bench.sh: tRNAscan-SE 2.0.12 on Infernal 1.1.5 ("perl"), the same Perl through links to mmhm
# ("perl_mmhm"), and mmhm-trnascan ("port"), at --thread 1 and 4, on one node. Run it as one
# 4-core job. Each rep runs the three in turn, in reverse order on even reps. Prints one TSV line
# a run: case threads tool rep wall_s maxrss_kb exit md5(out.txt).
#
#   TS=/opt/tRNAscan-SE-2.0.12 PORT=bin/mmhm-trnascan MMHM=bin/mmhm DATA=data bench.sh [REPS]
#
# TS: the tRNAscan-SE installation (tRNAscan-SE, tRNAscan-SE.conf, lib/models, Demo).
# PORT, MMHM: frozen mmhm-trnascan and mmhm binaries. DATA: the inputs below, as FASTA files
# named eco.fa (U00096.3), mrum.fa (NC_013790.1), ath_mito.fa (NC_037304.1), mme_mt.fa (a
# Meles meles mitogenome), sqv8.fa (LR738611.1:50000001-58000000) and Example1.fa (the
# tRNAscan-SE demo). Temporary files go to $TMPDIR (node-local in a job).
set -uo pipefail
REPS=${1:-2}
: "${TS:?}" "${PORT:?}" "${MMHM:?}" "${DATA:?}"
export LC_ALL=C MM_NO_PROVENANCE=1 MM_LOG=quiet
w=$(mktemp -d "${TMPDIR:-/tmp}/tsbench.XXXXXX")
trap 'rm -rf "$w"' EXIT
mkdir -p "$w/links" "$w/port"
ln -s "$(readlink -f "$MMHM")" "$w/links/cmsearch"
ln -s "$(readlink -f "$MMHM")" "$w/links/cmscan"
ln -s "$(readlink -f "$PORT")" "$w/port/tRNAscan-SE"
sed "s#^infernal_dir:.*#infernal_dir: $w/links#" "$TS/tRNAscan-SE.conf" > "$w/links.conf"
DATA=$(readlink -f "$DATA")
declare -A FA=([ex1.E]=$DATA/Example1.fa [sqv8.E]=$DATA/sqv8.fa [eco.B]=$DATA/eco.fa
  [mrum.A]=$DATA/mrum.fa [ath_mito.O]=$DATA/ath_mito.fa [mme_mt.M]=$DATA/mme_mt.fa)
declare -A ARGS=([ex1.E]=-E [sqv8.E]=-E [eco.B]=-B [mrum.A]=-A [ath_mito.O]=-O [mme_mt.M]="-M mammal")
one() { # case threads tool rep
  local c=$1 t=$2 tool=$3 rep=$4 prog conf
  case $tool in
    perl) prog=$TS/tRNAscan-SE; conf=$TS/tRNAscan-SE.conf ;;
    perl_mmhm) prog=$TS/tRNAscan-SE; conf=$w/links.conf ;;
    port) prog=$w/port/tRNAscan-SE; conf=$TS/tRNAscan-SE.conf ;;
  esac
  local r=$w/run.$c.$t.$tool.$rep
  mkdir -p "$r/tmp" && cd "$r" || return
  # shellcheck disable=SC2086
  TMPDIR=$r/tmp /usr/bin/time -f '%e %M' -o time "$prog" -c "$conf" -Q -q --thread "$t" ${ARGS[$c]} \
    -o out.txt -m stats.txt "${FA[$c]}" < /dev/null > stdout 2> stderr
  local ex=$?
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$c" "$t" "$tool" "$rep" "$(tail -1 time | tr ' ' '\t')" "$ex" \
    "$(md5sum < out.txt | cut -c1-12)"
  cd "$w" && rm -rf "$r"
}
echo "# $(hostname) $(nproc) cpus; $(date)"
printf 'case\tthreads\ttool\trep\twall_s\tmaxrss_kb\texit\tmd5\n'
for c in ex1.E mme_mt.M mrum.A eco.B ath_mito.O sqv8.E; do
  for t in 1 4; do
    for rep in $(seq 1 "$REPS"); do
      if ((rep % 2)); then order="perl perl_mmhm port"; else order="port perl_mmhm perl"; fi
      for tool in $order; do one "$c" "$t" "$tool" "$rep"; done
    done
  done
done
