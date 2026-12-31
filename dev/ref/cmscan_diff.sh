#!/bin/bash
# Differential test of `mmhm cmscan` against Infernal 1.1.5's cmscan: the whole text report and
# the --tblout, for tRNAscan-SE's isotype databases and multi-model files of Infernal, on queries
# emitted from the databases' own models (glocal and local; some reverse-complemented, some in
# random flanks, a few degenerate residues), plus real tRNAs, a random sequence, a short and an
# empty one. One database per run, so an LSF array can run them all:
#
#   dev/ref/cmscan_diff.sh MMHM_BIN WORKDIR INDEX     # INDEX 1..7 (databases listed below)
#   bsub -J 'cmscandiff[1-7]%6' -n 4 -R 'span[hosts=1] rusage[mem=4G]' -M 4G -W 12:00 \
#     -o 'cmscandiff.%J.%I.log' "$PWD/dev/ref/cmscan_diff.sh" BIN WORK
#
# Each case runs Infernal and mmhm with --cpu 1 in two directories with the same arguments (so
# the reports name the same files), and mmhm again with --cpu 4 (compared with its own --cpu 1
# run, the header's thread count apart). Writes WORKDIR/<db>/cases.tsv, one line per case:
# database, options, "same", "DIFF", or "refused" when mmhm stops with its message that it does
# not offer the search yet (0.1.4 refused local HMM searches of a database with a model without
# base pairs, which Infernal searches with the HMM alone), then "cpu4-same"/"cpu4-DIFF", then Infernal's and mmhm's
# (--cpu 1) wall seconds and peak kB, then Infernal's hits in the table and how many of them are
# truncated. Differences are kept as case<N>.{ref,new}.{out,tbl}.
#
# CASES=notrunc runs the option sets below (with --notrunc, or --nohmm/--max, which imply it);
# CASES=trunc runs the 13 that have --notrunc again without it, on queries made for truncated
# hits: the 11 HMM ones then look for hits truncated at the ends of the queries (the 2 --nohmm
# ones never do, but run on these queries too, a two-window one among them). The queries are glocal emissions of the database's models
# cut at the 5' end, the 3' end or both by the ends of their sequence (some among random flanks
# on the other side, every third reverse-complemented, a few degenerate residues), and one
# sequence of two 100 kb windows with a cut emission at each end (with --nohmm the slowest
# cases: 3.7 h for TRNAinf-euk-iso); CASES=all (default) runs both. CASES=anytrunc runs
# --anytrunc option sets on those queries and, before them, pieces of glocal emissions cut at
# both ends between random flanks (hits truncated inside the queries, which only pass 5 finds);
# CASES=hmmonly runs --hmmonly option sets (every model searched with its filter HMM alone, as
# local searches of models without base pairs always are) and --nohmmonly on queries.fa.
# (mmhm 0.1.4 refused both, and local searches of databases with a model without base pairs.)
# Normalised, and nothing else: report lines 2-4 (Infernal's version, copyright, licence; mmhm
# names itself there), the "# CPU time:" lines, and the tblout's comment lines (its trailer has
# dates and paths; the column header lines are compared).
set -euo pipefail
bin=$1
work=$2
idx=${3:-${LSB_JOBINDEX:?give INDEX or run as an LSF array}}
I=${INFERNAL_SRC:?set INFERNAL_SRC to a built Infernal 1.1.5 source tree}
T=${TRNASCAN:?set TRNASCAN to a tRNAscan-SE 2.0.12 installation}
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
dbs=(
  "$T/lib/models/TRNAinf-euk-iso"
  "$T/lib/models/TRNAinf-bact-iso"
  "$T/lib/models/TRNAinf-arch-iso"
  "$T/lib/models/TRNAinf-mito-mammal"
  "$I/tutorial/minifam.cm"
  "$I/testsuite/5.c.cm"
  mix8
)
src=${dbs[$((idx - 1))]}
name=$(basename "$src")
d="$work/$name"
mkdir -p "$d"
cd "$d"
if [ "$src" = mix8 ]; then
  # eight models with base pairs, from 117 to 408 residues wide
  cat "$root/tests/data/cm/tRNA5.c.cm" "$I"/testsuite/{tRNA,tRNA-Sec,Vault,Plant_SRP,srp-euk,rnaseP-eubact,tRNA1415G}.c.cm > db.cm
else
  cp "$src" db.cm
fi
"$I/src/cmpress" -F db.cm > /dev/null
export MM_NO_PROVENANCE=1
trna=0
[[ $name == TRNAinf* ]] && trna=1

# queries: per model 2 glocal and 1 local emissions (tRNA databases: the mature tRNAs, as
# tRNAscan-SE's isotype step searches them; others: in 800 residues of random sequence), then
# reverse-complement every third, put every fourth in random flanks of 5-60 residues, sprinkle
# degenerate residues (seeded); then the real tRNAs, a random sequence, a short and an empty one
if [ $trna = 1 ]; then
  "$I/src/cmemit" -N 2 --seed "$idx" db.cm > emit_g.fa
  "$I/src/cmemit" -N 1 -l --seed $((idx + 100)) db.cm > emit_l.fa
else
  "$I/src/cmemit" -N 2 -e 800 --seed "$idx" db.cm > emit_g.fa
  "$I/src/cmemit" -N 1 -e 800 -l --seed $((idx + 100)) db.cm > emit_l.fa
fi
python3 - "$idx" emit_g.fa emit_l.fa "$root/tests/data/cm/trnascan.fa" > queries.fa <<'PY'
import random, sys
rng = random.Random(int(sys.argv[1]))
comp = str.maketrans("ACGUTacgut", "UGCAAugcaa")
def read(f):
    recs = []
    for line in open(f):
        line = line.rstrip("\n")
        if line.startswith(">"):
            recs.append([line[1:].split()[0], []])
        elif line:
            recs[-1][1].append(line)
    return [(n, "".join(s)) for n, s in recs]
def out(name, s):
    print(f">{name}")
    for i in range(0, len(s), 60):
        print(s[i:i + 60])
rnd = lambda n: "".join(rng.choice("ACGU") for _ in range(n))
k = 0
for f in sys.argv[2:4]:
    for name, s in read(f):
        s = list(s)
        for _ in range(rng.randint(0, 2) if k % 5 == 0 else 0):
            s[rng.randrange(len(s))] = rng.choice("NRYKMSWBDHV")
        s = "".join(s)
        if k % 4 == 1:
            s = rnd(rng.randint(5, 60)) + s + rnd(rng.randint(5, 60))
        if k % 3 == 2:
            s = s.translate(comp)[::-1]
        desc = f" emitted seq {k} of {name}" if k % 2 == 0 else ""
        print(f">q{k}_{name}{desc}")
        for i in range(0, len(s), 60):
            print(s[i:i + 60])
        k += 1
for name, s in read(sys.argv[4]):
    out(name, s.replace("T", "U"))
out("random500", rnd(500))
out("short", "ACGU")
print(">empty an empty sequence")
PY

# clans: the models in random groups of 1-4, a few left out (seeded)
python3 - "$idx" db.cm > db.clanin <<'PY'
import random, sys
rng = random.Random(int(sys.argv[1]))
names, cm = [], False
for line in open(sys.argv[2]):
    if line.startswith("INFERNAL1/a"):
        cm = True
    elif line.startswith("HMMER3"):
        cm = False
    elif cm and line.startswith("NAME "):
        names.append(line.split()[1])
rng.shuffle(names)
c = 0
while names:
    n = rng.randint(1, 4)
    g, names = names[:n], names[n:]
    if rng.random() < 0.15:
        continue
    c += 1
    print(f"CL{c:05d}\t" + "\t".join(g))
PY

cases=(
  # tRNAscan-SE's (exec_cmscan(), lib/tRNAscanSE/CM.pm)
  "-g --mid --toponly --notrunc --fmt 2"
  "-g --nohmm --toponly --notrunc --fmt 2"
  "-g --mid --notrunc --fmt 2"
  "-g --mid --notrunc -T 10 --fmt 2"
  "-g --nohmm --notrunc --fmt 2"
  # the others
  "--notrunc"
  "-g --notrunc --fmt 3 -E 100 --acc"
  "--rfam --notrunc --fmt 2 --incE 1e-5"
  "--nohmm --fmt 2 -T 5 --incT 25"
  "--mid --notrunc --fmt 2 --oskip --notextw -Z 100"
  "-g --notrunc --bottomonly --textw 150 --F6 1e-3"
  "-g --notrunc --fmt 2 --clanin db.clanin --oclan"
  "-g --notrunc --fmt 2 --clanin db.clanin --oskip -E 1000 --noali"
  "--notrunc --FZ 1000 --nonull3 --fmt 1"
)
# unbanded Inside over every query and model: on the short tRNA queries only
[ $trna = 1 ] && cases+=("-g --max --noali --fmt 2")
# the option sets with --notrunc again without it: the HMM ones then look for truncated hits
trunc_cases=()
for o in "${cases[@]}"; do
  [[ $o == *--notrunc* ]] && trunc_cases+=("$(echo $o | sed 's/ *--notrunc//')")
done
anytrunc_cases=(
  "--anytrunc --fmt 2"
  "--anytrunc --mid --fmt 3 -E 100 --acc"
  "--anytrunc --rfam --fmt 2 --clanin db.clanin --oclan"
  "--anytrunc --toponly --noali --fmt 2 --oskip -T 5"
  "--anytrunc --nonull3 --FZ 1000 --fmt 1 --notextw"
)
hmmonly_cases=(
  "--hmmonly --fmt 2"
  "--hmmonly --hmmmax --fmt 3 -E 100"
  "--hmmonly --hmmF1 0.05 --hmmnonull2 --fmt 2 --clanin db.clanin --oclan --noali"
  "--hmmonly --bottomonly --hmmnobias --notextw -Z 100 --incE 1e-5"
  "--hmmonly --notrunc --hmmF2 0.01 --hmmF3 1e-3 --fmt 2 --oskip --textw 150"
  "--nohmmonly --fmt 2"
)

if [ "${CASES:-all}" != notrunc ]; then
  # queries cut by their ends (see the top); seeded by INDEX
  python3 - "$idx" emit_g.fa > tqueries.fa <<'PY'
import random, sys
rng = random.Random(1000 + int(sys.argv[1]))
comp = str.maketrans("ACGUTacgut", "UGCAAugcaa")
recs = []
for line in open(sys.argv[2]):
    line = line.rstrip("\n")
    if line.startswith(">"):
        recs.append([line[1:].split()[0], []])
    elif line:
        recs[-1][1].append(line)
rnd = lambda n: "".join(rng.choice("ACGU") for _ in range(n))
def out(name, s):
    print(f">{name}")
    for i in range(0, len(s), 60):
        print(s[i:i + 60])
cut = []
for k, (name, s) in enumerate(recs):
    s = "".join(s)
    a = rng.randint(len(s) // 8, len(s) // 2)   # residues cut off
    what = ("cut5", "cut3", "cut53", "cut5", "cut3")[k % 5]
    if what == "cut5":
        t = s[a:] + (rnd(rng.randint(5, 40)) if k % 2 else "")
    elif what == "cut3":
        t = (rnd(rng.randint(5, 40)) if k % 2 else "") + s[:-a]
    else:
        t = s[a // 2:len(s) - (a - a // 2)]
    t = list(t)
    for _ in range(rng.randint(0, 2) if k % 7 == 0 else 0):
        t[rng.randrange(len(t))] = rng.choice("NRYKMSWBDHV")
    t = "".join(t)
    if k % 3 == 2:
        t = t.translate(comp)[::-1]
    out(f"t{k}_{what}_{name}", t)
    cut.append((s, a))
# two windows (100,150 residues) with the first emission cut 5' at the start and the second
# cut 3' at the end
(s1, a1), (s2, a2) = cut[0], cut[1 % len(cut)]
head, tail = s1[a1:], s2[:-a2]
out("long_two_windows", head + rnd(100_150 - len(head) - len(tail)) + tail)
PY
fi
if [ "${CASES:-all}" = anytrunc ]; then
  # pieces of the glocal emissions cut at both ends, between random flanks (seeded)
  python3 - "$idx" emit_g.fa > iqueries.fa <<'PY'
import random, sys
rng = random.Random(2000 + int(sys.argv[1]))
comp = str.maketrans("ACGUTacgut", "UGCAAugcaa")
recs = []
for line in open(sys.argv[2]):
    line = line.rstrip("\n")
    if line.startswith(">"):
        recs.append([line[1:].split()[0], ""])
    elif line:
        recs[-1][1] += line
rnd = lambda n: "".join(rng.choice("ACGU") for _ in range(n))
for k, (name, s) in enumerate(recs):
    n = len(s)
    a, b = rng.randint(1, max(1, n // 3)), rng.randint(1, max(1, n // 3))
    t = rnd(rng.randint(20, 200)) + s[a:max(a + 1, n - b)] + rnd(rng.randint(20, 200))
    if k % 3 == 2:
        t = t.translate(comp)[::-1]
    print(f">i{k}_inner_{name}")
    for i in range(0, len(t), 60):
        print(t[i:i + 60])
PY
  cat tqueries.fa >> iqueries.fa
fi
case ${CASES:-all} in
  notrunc) runs=("${cases[@]/%/|queries.fa}") ;;
  trunc) runs=("${trunc_cases[@]/%/|tqueries.fa}") ;;
  anytrunc) runs=("${anytrunc_cases[@]/%/|iqueries.fa}") ;;
  hmmonly) runs=("${hmmonly_cases[@]/%/|queries.fa}") ;;
  all) runs=("${cases[@]/%/|queries.fa}" "${trunc_cases[@]/%/|tqueries.fa}") ;;
  *) echo "CASES is notrunc, trunc, anytrunc, hmmonly or all" >&2; exit 2 ;;
esac

norm_out() { sed '2,4d' "$1" | grep -v '^# CPU time:' || true; }
norm_tbl() { grep -v '^# ' "$1" | grep -v '^#$' || true; }
# hits in a table of any --fmt, and those with a truncation (5', 3' or 5'&3') in the trunc column
nhits() { awk '!/^#/ { n++; for (i = 1; i <= NF; i++) if ($i == "5'"'"'" || $i == "3'"'"'" || $i == "5'"'"'&3'"'"'") { t++; break } } END { printf "%d hits, %d truncated", n, t }' "$1"; }
timed() { /usr/bin/time -f '%e %M' -o "$1" "${@:2}"; }
: > cases.tsv
n=0
for run in "${runs[@]}"; do
  opts=${run%|*}
  q=${run##*|}
  n=$((n + 1))
  rm -rf r n n4
  mkdir -p r n n4
  ln -s ../db.cm ../db.cm.i1m ../db.cm.i1i ../db.cm.i1f ../db.cm.i1p ../db.clanin ../"$q" r/
  ln -s ../db.cm ../db.clanin ../"$q" n/
  ln -s ../db.cm ../db.clanin ../"$q" n4/
  # shellcheck disable=SC2086
  (cd r && timed ../rtime "$I/src/cmscan" --cpu 1 $opts -o out --tblout tbl db.cm "$q")
  hits=$(nhits r/tbl)
  status=same
  # shellcheck disable=SC2086
  if ! (cd n && timed ../ntime "$bin" cmscan -q --cpu 1 $opts -o out --tblout tbl db.cm "$q" 2>err); then
    if grep -q 'which mmhm does not offer yet' n/err; then status=refused; else status=FAIL; fi
    cp n/err "case$n.err"
  fi
  cpu4=-
  if [ $status = same ]; then
    if ! diff <(norm_out r/out) <(norm_out n/out) > /dev/null ||
       ! diff <(norm_tbl r/tbl) <(norm_tbl n/tbl) > /dev/null; then
      status=DIFF
      for x in out tbl; do cp "r/$x" "case$n.ref.$x"; cp "n/$x" "case$n.new.$x"; done
    fi
    # shellcheck disable=SC2086
    (cd n4 && "$bin" cmscan -q --cpu 4 $opts -o out --tblout tbl db.cm "$q")
    nothreads() { norm_out "$1" | grep -v '^# number of worker threads:' || true; }
    if diff <(nothreads n/out) <(nothreads n4/out) > /dev/null &&
       diff <(norm_tbl n/tbl) <(norm_tbl n4/tbl) > /dev/null; then
      cpu4=cpu4-same
    else
      cpu4=cpu4-DIFF
    fi
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$opts" "$status" "$cpu4" \
    "$(tail -1 rtime | tr ' ' '\t')" "$(tail -1 ntime | tr ' ' '\t')" "$hits" >> cases.tsv
done
rm -rf r n n4 rtime ntime emit_g.fa emit_l.fa db.cm.i1?
cat cases.tsv
