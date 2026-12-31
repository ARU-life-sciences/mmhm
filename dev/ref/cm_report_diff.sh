#!/bin/bash
# Differential test of `mmhm cmsearch` against Infernal 1.1.5's cmsearch: the whole text report
# and the --tblout, for the calibrated models of Infernal's testsuite and our tRNA5, on targets
# emitted from each model (glocal and local, some reverse-complemented, a few degenerate residues),
# embedded in random sequence. One model file per run, so an LSF array can run them all:
#
#   dev/ref/cm_report_diff.sh MMHM_BIN WORKDIR INDEX     # INDEX 1..N (models listed below)
#   bsub -J 'cmrep[1-11]' -M 3G -R 'rusage[mem=3G]' -W 6:00 -o 'cmrep.%J.%I.log' \
#     "$PWD/dev/ref/cm_report_diff.sh" BIN WORK                  # INDEX from LSF
#
# CASES=cm runs only the option sets without the HMM filters (--nohmm, --max; the multi-model
# files' --max cases take hours), CASES=hmm only those with them (default, --mid, --rfam);
# both by default. CASES=trunc runs the HMM option sets without --notrunc, and tRNAscan-SE's
# `-g --toponly --notextw [-T 10]`, on targets whose ends cut hits: emissions (glocal and
# local) cut at the 5' end, the 3' end or both, some flanked on the other side, some joined
# as the tail of one and the head of another in a sequence longer than maxW (seeded; every
# third reverse-complemented); the targets of the other cases come after them. CASES=anytrunc
# runs --anytrunc option sets on those targets and, before them, pieces of emissions cut at
# both ends and put between random flanks (hits truncated inside the targets, which only
# --anytrunc's pass 5 finds). CASES=hmmonly runs --hmmonly option sets (every model searched
# with its filter HMM alone, as local searches of models without base pairs always are) and
# --nohmmonly (never) on the targets of the other cases. Indexes 12-17 are tRNAscan-SE's models.
#
# Writes WORKDIR/<model>/{cases.tsv,*.diff}; cases.tsv has one line per case: model, options,
# "same", "DIFF", or "refused" when mmhm stops with a message that it does not offer the search
# yet and its report up to there is Infernal's (mmhm 0.1.4 refused local searches of models
# without base pairs, which Infernal runs with the HMM alone, and --anytrunc); then Infernal's
# hits in the table and how many of them are truncated.
# Normalised, and nothing else: report lines 2-4 (Infernal's version,
# copyright, licence; mmhm names itself there), the "# CPU time:" line, and the tblout's
# comment lines (its trailer has dates and paths; the column header lines are compared).
set -euo pipefail
bin=$1
work=$2
idx=${3:-${LSB_JOBINDEX:?give INDEX or run as an LSF array}}
I=${INFERNAL_SRC:?set INFERNAL_SRC to a built Infernal 1.1.5 source tree}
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
  "$I/../lib/models/TRNAinf-arch.cm"
  "$I/../lib/models/TRNAinf-bact.cm"
  "$I/../lib/models/TRNAinf-euk.cm"
  "$I/../lib/models/TRNAinf-mito-vert-SerGCT.cm"
  "$I/../lib/models/TRNAinf-arch-5h.cm"
  "$I/../lib/models/TRNAinf-mito-vert-Cys-no-darm.cm"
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
trunc_cases=(
  "-g --toponly --notextw -T 10"
  "-g --toponly --notextw"
)
for o in "${hmm_cases[@]}"; do
  trunc_cases+=("${o/--notrunc /}")
done
anytrunc_cases=(
  "--anytrunc -E 1000"
  "--anytrunc --mid -E 1000"
  "--anytrunc --rfam -T 0 --toponly"
  "--anytrunc --bottomonly --acc --textw 150 -E 100"
  "--anytrunc --nonull3 --FZ 1000 --notextw"
  "--anytrunc --F6 1e-2 -Z 3 --noali"
)
hmmonly_cases=(
  "--hmmonly -E 1000"
  "--hmmonly --hmmmax -E 100"
  "--hmmonly --hmmF1 0.05 --hmmF2 0.005 --hmmF3 1e-4 --toponly --acc --textw 150"
  "--hmmonly --hmmnobias --hmmnonull2 --notrunc -Z 3 --incE 1e-5"
  "--hmmonly --bottomonly --notextw -T 0 --incT 15"
  "--nohmmonly -E 1000"
)

if [ "${CASES:-all}" = trunc ] || [ "${CASES:-all}" = anytrunc ]; then
  "$I/src/cmemit" -N 8 --seed $((idx + 200)) model.cm > emit_tg.fa
  "$I/src/cmemit" -N 8 -l --seed $((idx + 300)) model.cm > emit_tl.fa
  python3 - "$idx" emit_tg.fa emit_tl.fa > trunc.fa <<'PY'
import random, sys
rng = random.Random(int(sys.argv[1]) + 1000)
comp = str.maketrans("ACGUacgu", "UGCAugca")
recs = []
for f in sys.argv[2:]:
    for line in open(f):
        line = line.rstrip("\n")
        if line.startswith(">"):
            recs.append([line[1:].split()[0], ""])
        elif line:
            recs[-1][1] += line
flank = lambda n: "".join(rng.choice("ACGU") for _ in range(n))
for k, (name, s) in enumerate(recs):
    n = len(s)
    cut = lambda: rng.randint(1, max(1, n // 2))
    kind = k % 4
    if kind == 0:  # 5' cut, maybe a flank after
        t, what = s[cut():] + flank(rng.choice([0, 0, 5, 30])), "5p"
    elif kind == 1:  # 3' cut, maybe a flank before
        t, what = flank(rng.choice([0, 0, 5, 30])) + s[:n - cut()], "3p"
    elif kind == 2:  # both ends cut
        a, b = cut() // 2, cut() // 2
        t, what = s[a:max(a + 1, n - b)], "53p"
    else:  # the tail of the hit, random, its head: longer than maxW
        t, what = s[cut():] + flank(rng.randint(50, 300)) + s[:n - cut()], "ends"
    if k % 3 == 2:
        t = t.translate(comp)[::-1]
    t = list(t)
    for _ in range(rng.randint(0, 1)):
        t[rng.randrange(len(t))] = rng.choice("NRY")
    t = "".join(t)
    print(f">c{k}_{what}_{name}")
    for i in range(0, len(t), 60):
        print(t[i:i + 60])
PY
  cat targets.fa >> trunc.fa
  mv trunc.fa targets.fa
fi
if [ "${CASES:-all}" = anytrunc ]; then
  # emissions cut at both ends, between random flanks (seeded; every third reverse-complemented)
  python3 - "$idx" emit_tg.fa emit_tl.fa > inner.fa <<'PY'
import random, sys
rng = random.Random(int(sys.argv[1]) + 2000)
comp = str.maketrans("ACGUacgu", "UGCAugca")
recs = []
for f in sys.argv[2:]:
    for line in open(f):
        line = line.rstrip("\n")
        if line.startswith(">"):
            recs.append([line[1:].split()[0], ""])
        elif line:
            recs[-1][1] += line
flank = lambda n: "".join(rng.choice("ACGU") for _ in range(n))
for k, (name, s) in enumerate(recs):
    n = len(s)
    a, b = rng.randint(1, max(1, n // 3)), rng.randint(1, max(1, n // 3))
    t = flank(rng.randint(20, 200)) + s[a:max(a + 1, n - b)] + flank(rng.randint(20, 200))
    if k % 3 == 2:
        t = t.translate(comp)[::-1]
    print(f">i{k}_inner_{name}")
    for i in range(0, len(t), 60):
        print(t[i:i + 60])
PY
  cat inner.fa targets.fa > t.fa
  mv t.fa targets.fa
  rm inner.fa
fi

case ${CASES:-all} in
  cm) cases=("${cm_cases[@]}") ;;
  hmm) cases=("${hmm_cases[@]}") ;;
  trunc) cases=("${trunc_cases[@]}") ;;
  anytrunc) cases=("${anytrunc_cases[@]}") ;;
  hmmonly) cases=("${hmmonly_cases[@]}") ;;
  all) cases=("${cm_cases[@]}" "${hmm_cases[@]}") ;;
  *) echo "CASES is cm, hmm, trunc, anytrunc, hmmonly or all" >&2; exit 2 ;;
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
  nhits() { awk '!/^#/ { n++; if ($11 != "no" && $11 != "-") t++ } END { printf "%d hits, %d truncated", n, t }' "$1"; }
  # a refusal stops mmhm at that model: the reports of the models before it must be the same
  if grep -q 'which mmhm does not offer yet' "case$n.err" 2>/dev/null &&
     diff <(norm_out r/out | head -n "$(norm_out n/out | wc -l)") <(norm_out n/out) > /dev/null; then
    printf '%s\t%s\trefused\t%s\n' "$name" "$opts" "$(nhits r/tbl)" >> cases.tsv
    rm -f "case$n.err"
  elif diff <(norm_out r/out) <(norm_out n/out) > "case$n.out.diff" &&
     diff <(norm_tbl r/tbl) <(norm_tbl n/tbl) > "case$n.tbl.diff"; then
    printf '%s\t%s\tsame\t%s\n' "$name" "$opts" "$(nhits r/tbl)" >> cases.tsv
    rm -f "case$n.out.diff" "case$n.tbl.diff"
  else
    printf '%s\t%s\tDIFF\t%s\n' "$name" "$opts" "$(nhits r/tbl)" >> cases.tsv
    cp r/out "case$n.ref.out"
    cp n/out "case$n.new.out"
  fi
done
rm -rf r n
cat cases.tsv
