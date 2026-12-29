#!/usr/bin/env python3
"""Write hcf_cases.tsv: the runs of the high-confidence filter comparison.

Usage: make_hcf_cases.py > hcf_cases.tsv

Columns: id, filter (euk or mito), source, args.
  source  ref:CASE  the -o and -f files of native case CASE (../native/cases.tsv), run 1, taken
                    from the reference store (ref/CASE.tar.gz); the case's own file names are
                    worked out from its arguments here and written as ref:CASE:OUT:SS
          edge:NAME NAME.out and NAME.ss from gen_hcf_inputs.py
          none      no input files
  args    the filter's arguments, split on single spaces; {STD} stands for
          `-i in/t.out -s in/t.ss -o hc -p hc` and \\x20 for a space inside an argument.

Every native case with both files goes through both filters with their defaults; cases made
with --detail (euk) or -M (mito) go through option variants as well, as do the synthetic inputs.
"""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NATIVE = os.path.join(HERE, "..", "native")

EUK_VARIANTS = ["-r", "-c1 60 -m1 20", "-e1 -1 -e2 -1", "-e2 75 -x 80", "-c1 -1 -m1 -1 -e1 -1"]
MITO_VARIANTS = ["-r", "-c 50", "-c 0"]

EUK_EDGE = ["euk_empty", "euk_headers", "euk_cutoffs", "euk_tertiary", "euk_tertiary_nonnum", "euk_notype", "euk_notype_last", "euk_nonnum",
            "euk_crlf", "euk_noh", "euk_mt", "euk_mismatch", "euk_nocm", "euk_nonote", "euk_big", "euk_tert40"]
MITO_EDGE = ["mito_empty", "mito_headers", "mito_models", "mito_nonnum", "mito_crlf", "mito_nonote", "mito_big"]

# option handling, messages and exit statuses (Getopt::Long's defaults, die's status)
EUK_OPTS = [
    ("noargs", "none", ""),
    ("help", "none", "-h"),
    ("help_full", "edge:euk_cutoffs", "--help {STD}"),
    ("only_i", "edge:euk_cutoffs", "-i in/t.out"),
    ("unknown", "edge:euk_cutoffs", "--bogus {STD}"),
    ("ambiguous_e", "edge:euk_cutoffs", "-e 5 {STD}"),
    ("ambiguous_is", "edge:euk_cutoffs", "--is 40 {STD}"),
    ("alias_c", "edge:euk_cutoffs", "-c 60 {STD}"),
    ("abbrev_cm", "edge:euk_cutoffs", "--cm 40 {STD}"),
    ("upper", "edge:euk_cutoffs", "--CMSCORE1 60 {STD}"),
    ("bad_float", "edge:euk_cutoffs", "-c1 abc {STD}"),
    ("missing_value", "edge:euk_cutoffs", "{STD} -c1"),
    ("flag_value", "edge:euk_cutoffs", "--remove=1 {STD}"),
    ("plus", "edge:euk_cutoffs", "+ {STD}"),
    ("plus_opt", "edge:euk_cutoffs", "+r {STD}"),
    ("equals", "edge:euk_cutoffs", "-c1=60 {STD}"),
    ("below_minus1", "edge:euk_cutoffs", "-c1 -5 {STD}"),
    ("underscores", "edge:euk_cutoffs", "-x 1_0_0 {STD}"),
    ("exp_float", "edge:euk_cutoffs", "-c1 .5e2 -m1 +1. {STD}"),
    ("dashdash", "edge:euk_cutoffs", "-- {STD}"),
    ("repeat", "edge:euk_cutoffs", "-p other -r -r {STD}"),
    ("extra_args", "edge:euk_cutoffs", "{STD} extra1 extra2"),
    ("missing_result", "edge:euk_cutoffs", "-i in/missing.out -s in/t.ss -o hc -p hc"),
    ("missing_ss", "edge:euk_cutoffs", "-i in/t.out -s in/missing.ss -o hc -p hc"),
    ("nested_out", "edge:euk_cutoffs", "-i in/t.out -s in/t.ss -o hc/deep/er -p hc"),
    ("space_out", "edge:euk_cutoffs", "-i in/t.out -s in/t.ss -o \\x20hc -p hc"),
    ("space_in", "edge:euk_cutoffs", "-i \\x20in/t.out\\x20 -s in/t.ss -o hc -p hc"),
    ("lt_in", "edge:euk_cutoffs", "-i <in/t.out -s in/t.ss -o hc -p hc"),
    ("stdin_in", "edge:euk_cutoffs", "-i - -s in/t.ss -o hc -p hc"),
    ("no_mkdir", "edge:euk_cutoffs", "-i in/t.out -s in/t.ss -o /proc/hcf_nope -p hc"),
    ("no_write", "edge:euk_cutoffs", "-i in/t.out -s in/t.ss -o /dev -p hcf_nope"),
    ("tert_low_max", "edge:euk_tertiary", "{STD} -x 69"),
    ("tert_eq_max", "edge:euk_tertiary", "{STD} -x 70"),
    ("tert_wide", "edge:euk_tertiary", "{STD} -e2 60 -x 100"),
    ("tert_off", "edge:euk_tertiary", "{STD} -e2 -1"),
    ("tert_remove", "edge:euk_tertiary", "{STD} -r"),
]
MITO_OPTS = [
    ("noargs", "none", ""),
    ("help", "none", "-h"),
    ("only_i", "edge:mito_models", "-i in/t.out"),
    ("negative", "edge:mito_models", "-c -1 {STD}"),
    ("bad_float", "edge:mito_models", "-c abc {STD}"),
    ("abbrev_sc", "edge:mito_models", "--sc 40 {STD}"),
    ("ambiguous_re", "edge:mito_models", "--re {STD}"),
    ("exp_float", "edge:mito_models", "-c 1e1 {STD}"),
    ("unknown", "edge:mito_models", "--bogus {STD}"),
    ("missing_value", "edge:mito_models", "{STD} -c"),
    ("missing_result", "edge:mito_models", "-i in/missing.out -s in/t.ss -o hc -p hc"),
    ("missing_ss", "edge:mito_models", "-i in/t.out -s in/missing.ss -o hc -p hc"),
    ("space_out", "edge:mito_models", "-i in/t.out -s in/t.ss -o \\x20hc -p hc"),
    ("no_write", "edge:mito_models", "-i in/t.out -s in/t.ss -o /dev -p hcf_nope"),
]


def datasets():
    d = {}
    with open(os.path.join(NATIVE, "datasets.tsv")) as f:
        for row in csv.reader(f, delimiter="\t"):
            if row and not row[0].startswith("#") and len(row) >= 2:
                d[row[0]] = row[1]
    return d


def files_of(args, ds):
    """The case's -o and -f file names (relative to its run directory), or None."""
    tok = args.split()
    val = {}
    for i, t in enumerate(tok[:-1]):
        for opt, key in (("-o", "out"), ("--output", "out"), ("-f", "ss"), ("--struct", "ss"), ("-p", "prefix"),
                         ("--prefix", "prefix")):
            if t == opt:
                val[key] = tok[i + 1]
    if val.get("out") in (None, "-", "$") or val.get("ss") in (None, "-", "$"):
        return None
    inputs = [t[1:] for t in tok if t.startswith("@") and t[1:] in ds]
    if not inputs:
        return None
    # tRNAscan-SE: $fafile = $ARGV[0]; $fafile =~ s/\.fa|\.seq$//; -p replaces it
    link = inputs[0] + os.path.splitext(ds[inputs[0]])[1]
    stem = val.get("prefix") or re.sub(r"\.fa|\.seq$", "", link, count=1)
    out = stem + ".out" if val["out"] == "#" else val["out"]
    ss = stem + ".ss" if val["ss"] == "#" else val["ss"]
    return out, ss


def main():
    ds = datasets()
    rows = []
    with open(os.path.join(NATIVE, "cases.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            fs = files_of(r["args"], ds)
            if not fs:
                continue
            src = f"ref:{r['id']}:{fs[0]}:{fs[1]}"
            a = r["args"].split()
            detail = "--detail" in a and "-M" not in a and "--mito" not in a
            mito = "-M" in a or "--mito" in a
            rows.append((f"{r['id']}.euk", "euk", src, "{STD}"))
            rows.append((f"{r['id']}.mito", "mito", src, "{STD}"))
            if detail:
                for k, v in enumerate(EUK_VARIANTS, 1):
                    rows.append((f"{r['id']}.euk.v{k}", "euk", src, "{STD} " + v))
            if mito:
                for k, v in enumerate(MITO_VARIANTS, 1):
                    rows.append((f"{r['id']}.mito.v{k}", "mito", src, "{STD} " + v))
    for name in EUK_EDGE + MITO_EDGE:
        rows.append((f"edge.{name}.euk", "euk", f"edge:{name}", "{STD}"))
        rows.append((f"edge.{name}.mito", "mito", f"edge:{name}", "{STD}"))
    for name in ("euk_cutoffs", "euk_tertiary", "euk_mt", "euk_noh", "euk_nonnum", "euk_tert40"):
        for k, v in enumerate(EUK_VARIANTS, 1):
            rows.append((f"edge.{name}.euk.v{k}", "euk", f"edge:{name}", "{STD} " + v))
    for name in ("mito_models", "mito_nonnum"):
        for k, v in enumerate(MITO_VARIANTS, 1):
            rows.append((f"edge.{name}.mito.v{k}", "mito", f"edge:{name}", "{STD} " + v))
    # cutoffs that are not whole numbers: Perl then converts scores straight to floats
    rows.append(("edge.euk_nonnum.euk.frac", "euk", "edge:euk_nonnum", "{STD} -c1 50.5 -m1 10.5 -e1 70.5"))
    rows.append(("edge.euk_tertiary.euk.frac", "euk", "edge:euk_tertiary", "{STD} -e2 70.5 -x 95.5"))
    rows.append(("edge.euk_tertiary_nonnum.euk.frac", "euk", "edge:euk_tertiary_nonnum", "{STD} -e2 70.5 -x 95.5"))
    rows.append(("edge.mito_nonnum.mito.frac", "mito", "edge:mito_nonnum", "{STD} -c 30.5"))
    for name, src, args in EUK_OPTS:
        rows.append((f"opt.euk.{name}", "euk", src, args))
    for name, src, args in MITO_OPTS:
        rows.append((f"opt.mito.{name}", "mito", src, args))
    ids = [r[0] for r in rows]
    assert len(ids) == len(set(ids)), "duplicate ids"
    w = sys.stdout
    w.write("id\tfilter\tsource\targs\n")
    for r in rows:
        w.write("\t".join(r) + "\n")


if __name__ == "__main__":
    main()
