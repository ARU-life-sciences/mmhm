#!/usr/bin/env python3
"""Mutation check of the high-confidence filter port: does the testing catch plausible bugs?

Usage (in an LSF job, TMPDIR=/tmp): mutants.py WORKTREE OUTDIR [--ref REFDIR] [--only N,...]

Copies the worktree (git-tracked files plus the trnascan crate and dev/trnascan) to a temp
dir, then for each mutant below applies one source change and runs, in order:
  1. `cargo test -p mmhm-trnascan` (unit tests, the golden files, localtime against perl);
  2. if all pass, run_hcf.py over every case of hcf_cases.tsv with the mutant's
     examples/hcfilter against the Perl filters.
A mutant is caught by the first that fails. Writes OUTDIR/mutants.tsv (id, file, what,
caught_by, detail) and prints "N mutants, K caught". Mutant 0 is the unchanged source and
must survive both, else the checks are broken.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

# (file under trnascan/src/hcfilter, old text, new text, what the bug is)
MUTANTS = [
    ("euk.rs", "const ANTICODON_COUNT_CUTOFF: i64 = 40;", "const ANTICODON_COUNT_CUTOFF: i64 = 41;", "tertiary copy threshold 41"),
    ("euk.rs", "if n <= ANTICODON_COUNT_CUTOFF {", "if n < ANTICODON_COUNT_CUTOFF {", "anticodons of exactly 40 copies filtered"),
    ("euk.rs", "        if find {\n", "        if find || range.is_some() {\n", "last isotype filtered too (Perl skips it)"),
    ("euk.rs", "                    cutoff += 1.0;", "                    cutoff += 0.5;", "tertiary cutoff step 0.5"),
    ("euk.rs", "                    cutoff -= 1.0;", "                    cutoff -= 0.0;", "final tertiary cutoff not stepped back"),
    ("euk.rs", "                        code: 255,", "                        code: 25,", "line-611 crash exit status 25"),
    ("euk.rs", "                        447,\n                    ) < o.isoscore1.v))", "                        447,\n                    ) <= o.isoscore1.v))", "isotype score cutoff inclusive"),
    ("euk.rs", '            && t.isotype != b"SeC"', '            && t.isotype != b"Sec"', "SeC not exempt from the ss cutoff"),
    ("euk.rs", 's == b"chrM" || s == b"M" || s == b"chrMT" || s == b"MT"', 's == b"chrM" || s == b"M" || s == b"chrMT"', "MT sequences kept"),
    ("euk.rs", "                        t.pseudo = 2;\n                        counts.tertiary_filter += 1;", "                        t.pseudo = 1;\n                        counts.tertiary_filter += 1;", "tertiary-filtered tagged as secondary"),
    ("mito.rs", "*m = if a < b {", "*m = if a <= b {", "max() keeps the later of equal scores"),
    ("mito.rs", "                        v: a,\n                        text,\n", "                        v: a,\n                        text: None,\n", "max() copy-before-compare not modelled"),
    ("mito.rs", "(n(&iso) > 1 && ", "(n(&iso) > 0 && ", "single-copy model hits filtered"),
    ("mito.rs", '                            2 => b"extra gene",', '                            2 => b"extra_gene",', "tag text"),
    ("mito.rs", "if ctx.num_vs(&t.score, int_valued(o.score.v, true), line) < o.score.v {", "if ctx.num_vs(&t.score, int_valued(o.score.v, true), line) <= o.score.v {", "pseudo cutoff inclusive"),
    ("mito.rs", "let b_int = int_valued(b, perl_num(&t.score).1);", "let b_int = true;", "integer path always taken in max()"),
    ("mito.rs", "            if !tag.is_empty() && !has_note {\n                print_line.push(b'\\n');", "            if !tag.is_empty() && !has_note {\n                print_line.push(b' ');", "ss file: newline before the ruler"),
    ("mod.rs", 's.push_str(&format!(", <FILE_IN> line {}", self.in_line));', 's.push_str(&format!(", <FILE_IN> chunk {}", self.in_line));', "warning suffix wording"),
    ("mod.rs", 'c.starts_with(b"-----")', 'c.starts_with(b"----")', "4-dash lines read as headers"),
    ("mod.rs", "if !ok && (b_int || !infnan) {", "if !ok {", "Inf/NaN-word warnings on the float path"),
    ("perl.rs", "const LIMIT: usize = 56;", "const LIMIT: usize = 57;", "not-a-number display cut at 57"),
    ("perl.rs", "let wday = (days + 4).rem_euclid(7) as usize;", "let wday = (days + 3).rem_euclid(7) as usize;", "localtime weekday"),
]


def run(cmd, cwd, env, log):
    with open(log, "ab") as f:
        f.write(("$ " + " ".join(cmd) + "\n").encode())
        f.flush()
        return subprocess.run(cmd, cwd=cwd, env=env, stdout=f, stderr=subprocess.STDOUT).returncode


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("worktree")
    ap.add_argument("out")
    ap.add_argument("--ref", default="/lustre/scratch122/tol/teams/blaxter/users/mb39/trnascan_port/ref")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    top = tempfile.mkdtemp(prefix="hcfmut.")
    try:
        src = os.path.join(top, "src")
        files = subprocess.run(["git", "ls-files"], cwd=a.worktree, capture_output=True, text=True, check=True).stdout.split()
        extra = subprocess.run(["git", "ls-files", "--others", "--exclude-standard", "trnascan", "dev/trnascan"], cwd=a.worktree, capture_output=True, text=True, check=True).stdout.split()
        for f in files + extra:
            p = os.path.join(a.worktree, f)
            if os.path.isfile(p) and not os.path.islink(p):
                os.makedirs(os.path.dirname(os.path.join(src, f)), exist_ok=True)
                shutil.copy2(p, os.path.join(src, f))
        env = dict(os.environ, CARGO_TARGET_DIR=os.path.join(top, "target"), TMPDIR=os.environ.get("TMPDIR", "/tmp"))
        hdir = os.path.join(src, "trnascan/src/hcfilter")
        only = {int(x) for x in a.only.split(",") if x}
        rows = []
        log = os.path.join(a.out, "mutants.log")
        for i, m in enumerate([None] + MUTANTS):
            if only and i not in only:
                continue
            saved = None
            if m:
                fn, old, new, what = m
                path = os.path.join(hdir, fn)
                text = open(path).read()
                assert text.count(old) == 1, f"mutant {i}: {old!r} found {text.count(old)} times in {fn}"
                saved = text
                open(path, "w").write(text.replace(old, new))
            else:
                fn, what = "-", "unchanged source"
            caught, detail = "", ""
            rc = run(["cargo", "test", "--offline", "-p", "mmhm-trnascan", "--no-fail-fast"], src, env, log)
            if rc != 0:
                caught, detail = "cargo test", f"exit {rc}"
            else:
                port = os.path.join(top, "target/debug/examples/hcfilter")
                res = os.path.join(top, f"res{i}")
                rc = run([sys.executable, os.path.join(src, "dev/trnascan/hcfilter/run_hcf.py"), "--port", port, "--ref", a.ref, "--out", res, "--chunk", "1/1"], src, env, log)
                differ = 0
                for f in os.listdir(res):
                    if f.startswith("results."):
                        for line in open(os.path.join(res, f)):
                            c = line.rstrip("\n").split("\t")
                            if c[0] != "id" and c[2] == "differ":
                                differ += 1
                                if not detail:
                                    detail = c[0]
                if differ:
                    caught, detail = "run_hcf.py", f"{differ} cases differ, first {detail}"
                shutil.rmtree(res, ignore_errors=True)
            if saved is not None:
                open(path, "w").write(saved)
            rows.append((i, fn, what, caught or "SURVIVED", detail))
            print(i, fn, what, "->", caught or "SURVIVED", detail, flush=True)
        with open(os.path.join(a.out, "mutants.tsv"), "w") as f:
            f.write("id\tfile\twhat\tcaught_by\tdetail\n")
            for r in rows:
                f.write("\t".join(map(str, r)) + "\n")
        muts = [r for r in rows if r[0] != 0]
        print(f"{len(muts)} mutants, {sum(r[3] != 'SURVIVED' for r in muts)} caught; unchanged source: {[r[3] for r in rows if r[0] == 0]}")
    finally:
        shutil.rmtree(top, ignore_errors=True)


if __name__ == "__main__":
    main()
