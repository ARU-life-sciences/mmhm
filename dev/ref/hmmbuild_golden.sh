#!/bin/bash
# Regenerate tests/data/ref/hmmbuild.txt.gz from HMMER 3.4's hmmbuild, never from mmhm.
#
# Each case is a line `NAME FILE OPTS` below, run in a copy of tests/data/build as
#   hmmbuild --cpu 1 OPTS -o out model.hmm FILE
# (without --cpu 1 when OPTS has a --cpu)
# and written as `== NAME FILE OPTS`, `=- status N` (hmmbuild's exit status), the model file
# without its DATE lines (the build time), `=- out` and the -o summary without lines 2-3
# (HMMER's version and copyright; mmhm names itself there) and its CPU time line, then `=- err`
# and what hmmbuild wrote to stderr, without blank lines and the `Error: ` prefix (mmhm prefixes
# each line of an error with `mmhm: error: `). The file is gzipped (about 2 MB of text);
# tests/hmmbuild_ref.rs reads it.
#
# The inputs (tests/data/README.md has their sources): HMMER's tutorial and testsuite
# (globins4, PSE, minifam: five Pfam seeds with GA/TC/NC, 3box, M1), Infernal's tRNA5 and tRNA5-hand
# (RNA, an RF line), and alignments made for these tests: anysym.afa (MAFFT --auto --anysymbol
# of 12 globins with U, O, B, Z, J, X runs, * stops and a lowercase stretch), frags.afa
# (fragments), allgap*.afa (all-gap columns, a one-residue column, an all-gap sequence),
# dups.afa (duplicate names), one.afa (one sequence), long_dna.afa (7 mutated copies of a
# 1.2 kb L2 consensus, 1,319 columns, with N, IUPAC codes, lowercase and a fragment),
# hand_wt.sto (RF, SS_cons, WT weights, AC, DE with trailing spaces, GA/TC/NC, missing data at
# a fragment edge, a * nonresidue), globins4.pfam (one block), headerless.sto (no Stockholm
# header), unnamed2.sto (two unnamed alignments) and nocons.afa (a gap in every column).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
H=${HMMER_SRC:?set HMMER_SRC to a built HMMER 3.4 source tree}
data="$root/tests/data"
mkdir -p "$root/target"
w=$(mktemp -d "$root/target/hmmbuildgolden.XXXXXX")
trap 'rm -rf "$w"' EXIT
cp "$data"/build/* "$w/"
cd "$w"
gzip -c globins4.sto > globins4.sto.gz

while read -r name file opts; do
  [ -z "$name" ] && continue
  echo "== $name $file $opts"
  rm -f model.hmm out err
  status=0
  cpu="--cpu 1"
  case " $opts " in *" --cpu "*) cpu="" ;; esac
  # shellcheck disable=SC2086
  "$H/src/hmmbuild" $cpu $opts -o out model.hmm "$file" > /dev/null 2> err || status=$?
  echo "=- status $status"
  if [ -e model.hmm ]; then grep -v '^DATE  ' model.hmm || true; fi
  echo "=- out"
  if [ -e out ]; then sed '2,3d' out | grep -v '^# CPU time:' || true; fi
  echo "=- err"
  grep -v '^$' err | sed 's/^Error: //' || true
done <<'CASES' | gzip -9 -n > "$data/ref/hmmbuild.txt.gz"
globins4 globins4.sto
anysym anysym.afa
anysym_amino anysym.afa --amino
anysym_n anysym.afa -n MyModel --amino
frags frags.afa
frags_ft0 frags.afa --fragthresh 0
frags_ft9 frags.afa --fragthresh 0.9
allgap allgap.afa
allgap2 allgap_noempty.afa
dups dups.afa
one one.afa
one_amino one.afa --amino
long_dna long_dna.afa
dna_wb 3box.sto --dna --w_beta 1e-4
dna_wl 3box.sto --dna --w_length 300
dna_wb0 3box.sto --dna --w_beta 0
hand hand_wt.sto --hand
hand_wgiven hand_wt.sto --hand --wgiven
hand_fast hand_wt.sto --fast --symfrac 0.3
hand_dflt hand_wt.sto --hand --seed 42 --EmL 200 --cpu 2
dflt_text globins4.sto --fast --wpb --eent --esigma 45.0 --fragthresh 0.50 --Eft 0.04
wnone PSE.sto --wnone
enone PSE.sto --enone
eset PSE.sto --eset 3.5
ere PSE.sto --ere 1.0
esigma PSE.sto --esigma 20
pnone PSE.sto --pnone
plaplace PSE.sto --plaplace
cal PSE.sto --EmL 100 --EmN 150 --EvL 120 --EvN 80 --EfL 50 --EfN 100 --Eft 0.02
seed PSE.sto --seed 7
maxins PSE.sto --maxinsertlen 5
gaps PSE.sto --popen 0.1 --pextend 0.6
symfrac0 PSE.sto --symfrac 0
symfrac1 PSE.sto --symfrac 1
pfam globins4.pfam --informat pfam
gz globins4.sto.gz
minifam minifam.sto
dna3box 3box.sto --dna
rna tRNA5.sto
rna_hand tRNA5-hand.sto --hand --rna
rna_dna tRNA5.sto --dna
symfrac1_allgap allgap.afa --symfrac 1
err_noconsensus nocons.afa --symfrac 1
err_norf globins4.sto --hand
err_multi_n minifam.sto -n X
err_unnamed2 unnamed2.sto
err_alphabet M1.sto
err_format headerless.sto
err_informat globins4.sto --informat clustalw
CASES
