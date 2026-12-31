#!/bin/bash
# Make the hmmalign test inputs in tests/data/align from the repo's models, with HMMER 3.4's
# hmmemit (fixed seeds, so the files come out the same each time) and a few written by hand.
# dev/ref/hmmalign_golden.sh then records HMMER's alignments of them.
#
#   globins8.fa      the first 8 globins of seqs/globins45.fa
#   prot_edge.fa     stop codons, every ambiguity code (B J Z O U X), lower case, an empty
#                    sequence with a description, a 2-residue sequence, long and 1-letter names
#   dup.fa           two sequences with the same name (Stockholm's uniqueness prefix)
#   fn3_emit.fa      multihit local emissions of fn3 with flanks (several domains per sequence)
#   fn3_tandem.fa    two or three tandem copies of fn3's consensus (the striped posterior
#                    decoding overflows, so hmmalign redoes these with its generic routines),
#                    and two plain emissions
#   pkinase_emit.fa  full-length Pkinase emissions, and two local ones with flanks
#   rrm_emit.fa      RRM_1 (an HMMER3/e model) emissions
#   m1.fa            sequences for the 1-node model of models/mixed_protein.hmm (its 7th)
#   made1_emit.fa    MADE1 (DNA): full-length emissions and multihit local ones with flanks
#   dna_edge.fa      DNA with IUPAC codes, U, X, I, '*', lower case, a 1-base sequence
#   made1_mm.hmm     MADE1 with an MM line (nodes 10-20 masked): hmmalign writes #=GC MM
#   m6.fa            sequences for the 6-node DNA model of models/mixed_dna.hmm (its 4th)
#   m315_emit.fa     local emissions of the 315-node DNA model of models/mixed_dna.hmm (5th)
#   dup12.fa         twelve sequences with one name (a two-digit uniqueness prefix)
#   made1_rna.hmm    an RNA-alphabet model: hmmbuild --rna of 12 MADE1 emissions with T as U
#   rna_emit.fa      its emissions
# (the golden script and tests/hmmalign_ref.rs take those three models out of the files)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
H=${HMMER_SRC:?set HMMER_SRC to a built HMMER 3.4 source tree}
emit="$H/src/hmmemit"
m="$root/tests/data/models"
out="$root/tests/data/align"
mkdir -p "$out" "$root/target"
tmp=$(mktemp -d "$root/target/hmmalign_inputs.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
cd "$out"

# model N of a multi-model file
nth() { awk -v n="$2" 'BEGIN{c=1} {if (c==n) print} /^\/\//{c++}' "$1"; }

awk '/^>/{n++} n<=8' "$root/tests/data/seqs/globins45.fa" > globins8.fa

cat > prot_edge.fa <<'FA'
>s desc with  two  spaces and a trailing one 
VLSD**AEWQ*LVLNVWGKVEADIPGHGQEVLIRLFKGHPETLEKFDKFKHLKSEDEMKASEDLKKHGATVLTALGGILKK
>a
XXXBZJUOVLSDAEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRVKHLKTEAEMKASEDLKKHGVTVLTALGAILKX
>empty_one an empty sequence

>very_long_sequence_name_to_widen_the_name_column_of_the_stockholm_layout_xx
vlsaadktnvkaawgkvgahageygaealermflsfpttktyfphfdlshgsaqvkghgkkvadaltnavahvddmpnalsalsdlhahkl
>x
GW
FA

cat > dup.fa <<'FA'
>dup first copy
VLSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKTEAEMKASEDLKKHGVTVLTALGAILKKKGHH
>other
GLSDGEWQQVLNVWGKVEADIAGHGQEVLIRLFTGHPETLEKFDKFKHLKTEAEMKASEDLKKHGTVVLTALGGILKKKGHH
>dup second copy
VLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHV
FA

"$emit" -p --local -L 200 -N 6 --seed 7 "$m/fn3.hmm" > fn3_emit.fa
{ "$emit" -N 4 --seed 3 "$m/Pkinase.hmm"
  "$emit" -p --unilocal -L 30 -N 2 --seed 4 "$m/Pkinase.hmm" | sed 's/^>Pkinase-sample/>Pkinase-local/'
} > pkinase_emit.fa
"$emit" -N 5 --seed 5 "$m/RRM_1.3e.hmm" > rrm_emit.fa

nth "$m/mixed_protein.hmm" 7 > "$tmp/m1.hmm"
{ "$emit" -N 3 --seed 1 "$tmp/m1.hmm"
  "$emit" -p --unilocal -L 10 -N 3 --seed 2 "$tmp/m1.hmm" | sed 's/-sample/-local/'
} > m1.fa

{ "$emit" -N 3 --seed 11 "$m/MADE1.hmm"
  "$emit" -p --local -L 100 -N 5 --seed 12 "$m/MADE1.hmm" | sed 's/-sample/-local/'
} > made1_emit.fa

cat > dna_edge.fa <<'FA'
>iupac MADE1-like with every IUPAC code
TTAGGTTGGTGCAAAAGTAATTGCGGTTTTTGCCATTACTTTTAATGGCAAAAACCGCAATTACTTTTGCACCAACCTAA
>codes RYMKSWHBVDN and U X I *
ttaggttggtgcRYMKSWHBVDNuuuuXXXIiiTTGCGGTTTTTGCC*ATTACTTTTAATGGCAAAAACCGCAATTACTTTTGCACC
>b

>one
A
FA

# MADE1 with nodes 10-20 masked in an MM line (HMMER 3/f: MAP CONS RF MM CS after the emissions)
awk 'BEGIN{body=0}
     /^MM /{print "MM    yes"; next}
     /^HMM /{body=1}
     body && NF==10 && $1+0>=10 && $1+0<=20 {$9="m"}
     {print}' "$m/MADE1.hmm" > made1_mm.hmm

nth "$m/mixed_dna.hmm" 4 > "$tmp/m6.hmm"
{ "$emit" -N 3 --seed 21 "$tmp/m6.hmm"
  "$emit" -p --unilocal -L 20 -N 3 --seed 22 "$tmp/m6.hmm" | sed 's/-sample/-local/'
} > m6.fa
nth "$m/mixed_dna.hmm" 5 > "$tmp/m315.hmm"
"$emit" -p --local -L 50 -N 4 --seed 31 "$tmp/m315.hmm" > m315_emit.fa

c=$("$emit" -c "$m/fn3.hmm" | grep -v '>' | tr -d '\n')
{ printf '>fn3_x2 two consensus copies\n%s%s\n' "$c" "$c"
  printf '>fn3_x3\n%s%s%s\n' "$c" "$c" "$c"
  printf '>fn3_linker two copies with a linker\n%sGSGSGSGSGSGSGSGSGSGS%s\n' "$c" "$c"
  "$emit" -N 2 --seed 41 "$m/fn3.hmm"
} > fn3_tandem.fa

for i in $(seq 1 12); do
  printf '>same copy %d\nVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHF\n' "$i"
done > dup12.fa

"$emit" -a -N 12 --seed 5 "$m/MADE1.hmm" |
  awk '/^#|^\/\/|^$/{print; next} {gsub(/T/, "U", $2); gsub(/t/, "u", $2); print}' > "$tmp/rna.sto"
"$H/src/hmmbuild" --rna -n made1rna made1_rna.hmm "$tmp/rna.sto" > /dev/null
"$emit" -N 6 --seed 3 made1_rna.hmm > rna_emit.fa

ls -la "$out"
