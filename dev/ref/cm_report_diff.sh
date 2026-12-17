#!/bin/bash
# Differential test of `mmhm cmsearch` against Infernal 1.1.5's cmsearch: the whole text report
# and the --tblout, for the calibrated models of Infernal's testsuite and our tRNA5, on targets
# emitted from each model (glocal and local, some reverse-complemented, a few degenerate residues),
# embedded in random sequence. One model file per run, so an LSF array can run them all:
#
#   dev/ref/cm_report_diff.sh MMHM_BIN WORKDIR INDEX     # INDEX 1..N (models listed below)
#   bq -a 1-11 -m 3G -t 6h -J cmrep -- "$PWD/dev/ref/cm_report_diff.sh" BIN WORK   # INDEX from LSF
#
# CASES=cm runs only the option sets without the HMM filters (--nohmm, --max; the multi-model
# files' --max cases take hours), CASES=hmm only those with them (default, --mid, --rfam);
# both by default.
#
# Writes WORKDIR/<model>/{cases.tsv,*.diff}; cases.tsv has one line per case: model, options,
# "same", "DIFF", or "refused" when mmhm stops with a message that it does not offer the search
# yet (local searches of models without base pairs, which Infernal runs with the HMM alone) and
# its report up to there is Infernal's.
# Normalised, and nothing else: report lines 2-4 (Infernal's version,
# copyright, licence; mmhm names itself there), the "# CPU time:" line, and the tblout's
# comment lines (its trailer has dates and paths; the column header lines are compared).
set -euo pipefail
bin=$1
work=$2
idx=${3:-${LSB_JOBINDEX:?give INDEX or run as an LSF array}}
I=${INFERNAL_SRC:-/software/team301/tRNAscan-SE/infernal-1.1.5}
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
models=(
  "$root/tests/data/cm/tRNA5.c.cm"
  "$I/testsuite/tRNA.c.cm"
  "$I/testsuite/4.c.cm"
  "$I/testsuite/5.c.cm"
  "$I/testsuite/tRNA1415G.c.cm"
  "$I/testsuite/tRNA-Sec.c.cm"
  "$I/testsuite/snR75.c.cm"
  "$I/testsuite/Vault.c.cm"
  "$I/testsuite/srp-euk.c.cm"
  "$I/testsuite/Plant_SRP.c.cm"
  "$I/testsuite/rnaseP-eubact.c.cm"
)
cm=${models[$((idx - 1))]}
name=$(basename "$cm" .cm)
d="$work/$name"
mkdir -p "$d"
cd "$d"
cp "$cm" model.cm
export MM_NO_PROVENANCE=1

# targets: 4 glocal and 4 local emissions per model, each in 1000 residues (random flanks), then
# reverse-complement every third sequence and sprinkle degenerate residues (seeded)
"$I/src/cmemit" -N 4 -e 1000 --seed "$idx" model.cm > emit_g.fa
"$I/src/cmemit" -N 4 -e 1000 -l --seed $((idx + 100)) model.cm > emit_l.fa
python3 - "$idx" emit_g.fa emit_l.fa > targets.fa <<'PY'
import random, sys
rng = random.Random(int(sys.argv[1]))
comp = str.maketrans("ACGUacgu", "UGCAugca")
recs = []
for f in sys.argv[2:]:
    name = None
    for line in open(f):
        line = line.rstrip("\n")
        if line.startswith(">"):
            name = line[1:].split()[0]
            recs.append([name, []])
        elif line:
            recs[-1][1].append(line)
for k, (name, lines) in enumerate(recs):
    s = list("".join(lines))
    if k % 3 == 2:
        s = list("".join(s).translate(comp)[::-1])
    for _ in range(rng.randint(0, 3)):
        s[rng.randrange(len(s))] = rng.choice("NRYKMSWBDHV")
    desc = f" emitted seq {k} of {name}" if k % 2 == 0 else ""
    print(f">t{k}_{name}{desc}")
    s = "".join(s)
    for i in range(0, len(s), 60):
        print(s[i:i + 60])
PY

cm_cases=(
  "-g --nohmm -E 1000"
  "--nohmm -E 1000"
  "-g --max -E 100"
  "--max -E 100 --notrunc"
  "--nohmm --toponly -T 0 --incT 15 --acc --textw 150"
  "--nohmm --bottomonly --noali --nonull3 --notrunc"
  "-g --nohmm --notextw -Z 3 --incE 1e-5 --F6 1e-3"
  "--max -T -2 --bottomonly"
)
hmm_cases=(
  "-g --notrunc -E 1000"
  "--notrunc -E 1000"
  "-g --mid --notrunc -E 1000"
  "--mid --notrunc -T 0 --acc --textw 150"
  "--rfam --notrunc -E 1000 --toponly"
  "-g --notrunc --F6 1e-2 -Z 3 --bottomonly"
  "--notrunc --FZ 1000 -E 100 --nonull3"
  "-g --mid --Fmid 0.2 --notrunc --notextw"
)
case ${CASES:-all} in
  cm) cases=("${cm_cases[@]}") ;;
  hmm) cases=("${hmm_cases[@]}") ;;
  all) cases=("${cm_cases[@]}" "${hmm_cases[@]}") ;;
  *) echo "CASES is cm, hmm or all" >&2; exit 2 ;;
esac
: > cases.tsv
n=0
for opts in "${cases[@]}"; do
  n=$((n + 1))
  # each tool in its own directory, with the same arguments, so the reports name the same files
  mkdir -p r n
  # shellcheck disable=SC2086
  (cd r && "$I/src/cmsearch" --cpu 1 $opts -o out --tblout tbl ../model.cm ../targets.fa)
  # shellcheck disable=SC2086
  (cd n && "$bin" cmsearch --cpu 1 $opts -o out --tblout tbl ../model.cm ../targets.fa 2>err) ||
    echo "mmhm failed: $(cat n/err)" >> "case$n.err"
  norm_out() { sed '2,4d' "$1" | grep -v '^# CPU time:' || true; }
  norm_tbl() { grep -v '^# ' "$1" | grep -v '^#$' || true; }
  # a refusal stops mmhm at that model: the reports of the models before it must be the same
  if grep -q 'which mmhm does not offer yet' "case$n.err" 2>/dev/null &&
     diff <(norm_out r/out | head -n "$(norm_out n/out | wc -l)") <(norm_out n/out) > /dev/null; then
    printf '%s\t%s\trefused\n' "$name" "$opts" >> cases.tsv
    rm -f "case$n.err"
  elif diff <(norm_out r/out) <(norm_out n/out) > "case$n.out.diff" &&
     diff <(norm_tbl r/tbl) <(norm_tbl n/tbl) > "case$n.tbl.diff"; then
    printf '%s\t%s\tsame\n' "$name" "$opts" >> cases.tsv
    rm -f "case$n.out.diff" "case$n.tbl.diff"
  else
    printf '%s\t%s\tDIFF\n' "$name" "$opts" >> cases.tsv
    cp r/out "case$n.ref.out"
    cp n/out "case$n.new.out"
  fi
done
rm -rf r n
cat cases.tsv
