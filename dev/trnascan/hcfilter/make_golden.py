#!/usr/bin/env python3
"""Write the golden files of trnascan/tests/hcfilter_golden.rs from tRNAscan-SE's Perl filters.

Usage (in an LSF job): make_golden.py OUTDIR

For each case in GOLDEN (ids of hcf_cases.tsv, synthetic inputs only) runs the Perl filter as
run_hcf.py does and writes OUTDIR/ID.golden: the filter, its arguments, its input files, and
what the Perl wrote: stdout, stderr, exit status and every output file. Copy them into
trnascan/tests/data/hcfilter/. Format: a first line `hcfilter-golden 1`, then sections
`=== NAME LENGTH\\n` followed by LENGTH bytes and a newline. NAME is `filter`, `args` (one
argument per line), `in/FILE` (inputs), `stdout`, `stderr`, `exit`, `dir/PATH` (a directory
the filter made, relative to its run directory) or `out/PATH` (a file it wrote).
"""
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_hcf  # noqa: E402

GOLDEN = [
    "edge.euk_cutoffs.euk", "edge.euk_cutoffs.euk.v1", "edge.euk_cutoffs.euk.v4", "edge.euk_tertiary.euk",
    "edge.euk_tertiary_nonnum.euk.frac", "edge.euk_notype.euk", "edge.euk_notype_last.euk", "edge.euk_nonnum.euk",
    "edge.euk_nonnum.euk.frac", "edge.euk_noh.euk", "edge.euk_mt.euk", "edge.euk_mismatch.euk", "edge.euk_nocm.euk",
    "edge.euk_nonote.euk", "edge.euk_empty.euk", "edge.euk_crlf.euk", "edge.euk_tert40.euk", "edge.euk_tert40.euk.v4", "opt.euk.noargs", "opt.euk.ambiguous_e",
    "opt.euk.bad_float", "opt.euk.plus", "opt.euk.missing_result", "opt.euk.missing_ss", "opt.euk.tert_low_max",
    "edge.mito_models.mito", "edge.mito_models.mito.v1", "edge.mito_nonnum.mito", "edge.mito_nonnum.mito.frac",
    "edge.mito_nonote.mito", "edge.mito_empty.mito", "edge.euk_cutoffs.mito", "opt.mito.negative",
    "opt.mito.ambiguous_re",
]


def section(name, data):
    return f"=== {name} {len(data)}\n".encode() + data + b"\n"


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    rows = {r[0]: r for r in (l.rstrip("\n").split("\t") for l in open(os.path.join(HERE, "hcf_cases.tsv")))}
    top = tempfile.mkdtemp(prefix="hcfg.")
    try:
        edge = os.path.join(top, "edge")
        subprocess.run([sys.executable, os.path.join(HERE, "gen_hcf_inputs.py"), edge], check=True)
        for cid in GOLDEN:
            _, filt, src, args = rows[cid]
            w = os.path.join(top, "case")
            shutil.rmtree(w, ignore_errors=True)
            os.makedirs(w)
            assert run_hcf.prepare(src, os.path.join(w, "in"), edge, None)
            argv = run_hcf.split_args(args)
            p = run_hcf.run_side(w, "perl", filt, argv, None)
            b = [b"hcfilter-golden 1\n", section("filter", filt.encode()), section("args", "".join(a + "\n" for a in argv).encode())]
            for f in sorted(os.listdir(os.path.join(w, "in"))):
                b.append(section("in/" + f, open(os.path.join(w, "in", f), "rb").read()))
            b.append(section("stdout", p["stdout"]))
            b.append(section("stderr", p["stderr"]))
            b.append(section("exit", str(p["rc"]).encode()))
            for d in sorted(p["dirs"]):
                b.append(section("dir/" + d, b""))
            for f in sorted(p["files"]):
                b.append(section("out/" + f, p["files"][f]))
            with open(os.path.join(out, cid + ".golden"), "wb") as fh:
                fh.write(b"".join(b))
            print(cid, p["rc"], len(p["files"]), "files")
    finally:
        shutil.rmtree(top, ignore_errors=True)


if __name__ == "__main__":
    main()
