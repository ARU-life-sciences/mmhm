#!/bin/bash
# Regenerate tests/data/ref/hmmalign.txt from HMMER 3.4's hmmalign, never from mmhm.
#
# Each case (`== HMM SEQS OPTS`) is followed by hmmalign's alignment on stdout, run in one
# directory as
#   hmmalign OPTS HMM SEQS
# with the models of tests/data/models, tests/data/align/made1_mm.hmm (MADE1 with an MM line)
# and made1_rna.hmm (an RNA-alphabet model),
# and three models taken out of the multi-model files: m1.hmm (the 1-node model, 7th of
# mixed_protein.hmm), m6.hmm (6 nodes, 4th of mixed_dna.hmm) and m315.hmm (315 nodes, 5th of
# mixed_dna.hmm). The sequences are tests/data/align/*.fa (dev/ref/make_hmmalign_inputs.sh makes
# them) and tests/data/seqs/7LESS_DROME.fa. fn3_tandem.fa has three sequences for which the
# striped posterior decoding overflows, so hmmalign redoes them with its generic routines.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
H=${HMMER_SRC:?set HMMER_SRC to a built HMMER 3.4 source tree}
data="$root/tests/data"
mkdir -p "$root/target"
w=$(mktemp -d "$root/target/hmmaligngolden.XXXXXX")
trap 'rm -rf "$w"' EXIT
nth() { awk -v n="$2" 'BEGIN{c=1} {if (c==n) print} /^\/\//{c++}' "$1"; }
cp "$data"/models/{globins4,fn3,Pkinase,RRM_1.3e,MADE1}.hmm "$data"/align/* \
  "$data/seqs/7LESS_DROME.fa" "$w/"
nth "$data/models/mixed_protein.hmm" 7 > "$w/m1.hmm"
nth "$data/models/mixed_dna.hmm" 4 > "$w/m6.hmm"
nth "$data/models/mixed_dna.hmm" 5 > "$w/m315.hmm"
cd "$w"

while read -r hmm seqs opts; do
  echo "== $hmm $seqs $opts"
  # shellcheck disable=SC2086
  "$H/src/hmmalign" $opts "$hmm" "$seqs"
done <<'CASES' > "$data/ref/hmmalign.txt"
globins4.hmm globins8.fa
globins4.hmm globins8.fa --trim
globins4.hmm prot_edge.fa
globins4.hmm prot_edge.fa --trim --amino
globins4.hmm dup.fa
fn3.hmm 7LESS_DROME.fa --trim
fn3.hmm fn3_emit.fa
Pkinase.hmm pkinase_emit.fa
RRM_1.3e.hmm rrm_emit.fa --trim
m1.hmm m1.fa
m1.hmm m1.fa --trim
MADE1.hmm made1_emit.fa
MADE1.hmm made1_emit.fa --dna --trim
MADE1.hmm dna_edge.fa
made1_mm.hmm made1_emit.fa
m6.hmm m6.fa --dna
m315.hmm m315_emit.fa --trim
globins4.hmm prot_edge.fa --outformat pfam
globins4.hmm prot_edge.fa --outformat A2M
globins4.hmm prot_edge.fa --outformat psiblast
globins4.hmm prot_edge.fa --outformat selex
globins4.hmm prot_edge.fa --outformat afa
globins4.hmm prot_edge.fa --outformat clustal
globins4.hmm prot_edge.fa --outformat clustallike
globins4.hmm prot_edge.fa --outformat phylip
globins4.hmm prot_edge.fa --outformat phylips
globins4.hmm dup.fa --outformat a2m
made1_mm.hmm made1_emit.fa --trim --outformat pfam
made1_mm.hmm made1_emit.fa --trim --outformat selex
fn3.hmm fn3_emit.fa --trim --outformat psiblast
globins4.hmm dup12.fa
globins4.hmm dup12.fa --outformat phylip
made1_rna.hmm rna_emit.fa
made1_rna.hmm rna_emit.fa --rna --trim
made1_rna.hmm made1_emit.fa --outformat a2m
fn3.hmm fn3_tandem.fa
fn3.hmm fn3_tandem.fa --trim
fn3.hmm fn3_tandem.fa --outformat a2m
CASES
wc -c "$data/ref/hmmalign.txt"
