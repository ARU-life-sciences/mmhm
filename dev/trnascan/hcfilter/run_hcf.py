#!/usr/bin/env python3
"""Run tRNAscan-SE's high-confidence filters (Perl) and a port on the same inputs and compare.

Usage (in an LSF job; TMPDIR=/tmp; MMHM_TRNASCAN_INSTALL the tRNAscan-SE 2.0.12 installation):
  run_hcf.py --port BIN --ref DIR --out DIR [--cases hcf_cases.tsv] [--chunk I/N]

BIN is a frozen copy of the port (`cargo build --release -p mmhm-trnascan --example hcfilter`);
it runs through links named EukHighConfidenceFilter and MitoHighConfidenceFilter, invoked as
./NAME from the run directory, as the Perl is (`perl -I lib ./NAME`, a link to the script), so
the program name in warnings is the same. DIR (--ref) is the native reference store
(ref/CASE.tar.gz). The synthetic inputs are made afresh with gen_hcf_inputs.py.

Each case runs both programs in their own directory, holding `in` (a link to the inputs) and
nothing else, with stdin /dev/null and the environment PATH=/usr/bin:/bin, LC_ALL=C (TZ passed
through). Compared, byte for byte: exit status, stdout, stderr, the list of files and
directories each leaves, and every file. One normalisation: the time in the summary's
"Completed Time: ..." line, after checking that both are in Perl's scalar(localtime) format.

Writes OUT/results.I.tsv (one line per case: id, filter, status, what differs, exit statuses,
wall seconds of each, first difference) and, for each case that differs, OUT/fail/ID.tar.gz
with both run directories. Prints "N cases, M compared, K differ" at the end.
"""
import argparse
import io
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
TS = os.environ.get("MMHM_TRNASCAN_INSTALL", "").rstrip("/")
if not TS:
    sys.exit("run_hcf.py: set MMHM_TRNASCAN_INSTALL to the tRNAscan-SE 2.0.12 installation (the Perl filters)")
NAMES = {"euk": "EukHighConfidenceFilter", "mito": "MitoHighConfidenceFilter"}
STD = "-i in/t.out -s in/t.ss -o hc -p hc"
TIME_LINE = re.compile(rb"^Completed Time: (.*)$", re.M)
TIME_FMT = re.compile(rb"^[A-Z][a-z]{2} [A-Z][a-z]{2} [ 123]\d \d\d:\d\d:\d\d \d{4}$")


def split_args(s):
    s = s.replace("{STD}", STD)
    return [t.replace("\\x20", " ") for t in s.split(" ") if t != ""] if s else []


def prepare(src, ind, edge, ref):
    """Fill the input dir; False when the source has no such files."""
    os.makedirs(ind)
    if src == "none":
        return True
    kind, rest = src.split(":", 1)
    if kind == "edge":
        shutil.copy(os.path.join(edge, rest + ".out"), os.path.join(ind, "t.out"))
        shutil.copy(os.path.join(edge, rest + ".ss"), os.path.join(ind, "t.ss"))
        return True
    case, out, ss = rest.split(":")
    tar = os.path.join(ref, case + ".tar.gz")
    if not os.path.exists(tar):
        return False
    with tarfile.open(tar) as t:
        names = set(t.getnames())
        for member, dst in ((f"run1/files/{out}", "t.out"), (f"run1/files/{ss}", "t.ss")):
            if "./" + member in names:
                member = "./" + member
            elif member not in names:
                return False
            with open(os.path.join(ind, dst), "wb") as f:
                f.write(t.extractfile(member).read())
    return True


def tree(d, skip):
    """Every file (path -> bytes) and directory under d, but the top-level names in skip."""
    files, dirs = {}, set()
    for root, ds, fs in os.walk(d):
        rel = os.path.relpath(root, d)
        if rel == ".":
            ds[:] = [x for x in ds if x not in skip]
            fs = [x for x in fs if x not in skip]
        for x in ds:
            dirs.add(os.path.normpath(os.path.join(rel, x)))
        for x in fs:
            p = os.path.join(root, x)
            k = os.path.normpath(os.path.join(rel, x))
            files[k] = open(p, "rb").read() if os.path.isfile(p) else b"<not a regular file>"
    return files, dirs


def run_side(w, side, filt, argv, port):
    d = os.path.join(w, side)
    os.makedirs(d)
    os.symlink("../in", os.path.join(d, "in"))
    name = NAMES[filt]
    if side == "perl":
        os.symlink(f"{TS}/bin/{name}", os.path.join(d, name))
        cmd = ["perl", f"-I{TS}/lib", "./" + name] + argv
    else:
        os.symlink(port, os.path.join(d, name))
        cmd = ["./" + name] + argv
    env = {"PATH": "/usr/bin:/bin", "LC_ALL": "C"}
    if "TZ" in os.environ:
        env["TZ"] = os.environ["TZ"]
    t0 = time.monotonic()
    try:
        p = subprocess.run(cmd, cwd=d, stdin=subprocess.DEVNULL, capture_output=True, env=env, timeout=1800)
        rc, so, se = p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired as e:
        rc, so, se = "timeout", e.stdout or b"", e.stderr or b""
    secs = time.monotonic() - t0
    files, dirs = tree(d, {"in", name})
    return {"rc": rc, "stdout": so, "stderr": se, "files": files, "dirs": dirs, "secs": secs}


def norm_log(b):
    bad = [m.group(1) for m in TIME_LINE.finditer(b) if not TIME_FMT.match(m.group(1))]
    return TIME_LINE.sub(b"Completed Time: <time>", b), bad


def first_diff(a, b):
    la, lb = a.split(b"\n"), b.split(b"\n")
    for i, (x, y) in enumerate(zip(la, lb)):
        if x != y:
            return f"line {i + 1}: {x[:150]!r} vs {y[:150]!r}"
    return f"lengths {len(la)} vs {len(lb)} lines"


def compare(p, r):
    diffs = []
    if p["rc"] != r["rc"]:
        diffs.append(("exit", f"{p['rc']} vs {r['rc']}"))
    for k in ("stdout", "stderr"):
        if p[k] != r[k]:
            diffs.append((k, first_diff(p[k], r[k])))
    if p["dirs"] != r["dirs"]:
        diffs.append(("dirs", f"{sorted(p['dirs'])} vs {sorted(r['dirs'])}"))
    if set(p["files"]) != set(r["files"]):
        diffs.append(("filelist", f"{sorted(p['files'])} vs {sorted(r['files'])}"))
    for f in sorted(set(p["files"]) & set(r["files"])):
        a, b = p["files"][f], r["files"][f]
        if f.endswith(".log"):
            a, bad_a = norm_log(a)
            b, bad_b = norm_log(b)
            if bad_a or bad_b:
                diffs.append((f, f"time format {bad_a} {bad_b}"))
        if a != b:
            diffs.append((f, first_diff(a, b)))
    return diffs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cases", default=os.path.join(HERE, "hcf_cases.tsv"))
    ap.add_argument("--chunk", default=os.environ.get("LSB_JOBINDEX", "1") + "/" + os.environ.get("HCF_CHUNKS", "1"))
    ap.add_argument("--only", help="comma-separated case ids")
    a = ap.parse_args()
    ci, cn = (int(x) for x in a.chunk.split("/"))
    port = os.path.abspath(a.port)
    os.makedirs(os.path.join(a.out, "fail"), exist_ok=True)
    rows = [l.rstrip("\n").split("\t") for l in open(a.cases)][1:]
    rows = [r for k, r in enumerate(rows) if k % cn == ci - 1]
    if a.only:
        keep = set(a.only.split(","))
        rows = [r for r in rows if r[0] in keep]
    top = tempfile.mkdtemp(prefix="hcf.")
    n = compared = differ = 0
    try:
        edge = os.path.join(top, "edge")
        subprocess.run([sys.executable, os.path.join(HERE, "gen_hcf_inputs.py"), edge], check=True)
        with open(os.path.join(a.out, f"results.{ci}.tsv"), "w") as res:
            res.write("id\tfilter\tstatus\tdiffers\tperl_exit\tport_exit\tperl_s\tport_s\tfirst_difference\n")
            for cid, filt, src, args in rows:
                n += 1
                w = os.path.join(top, "case")
                shutil.rmtree(w, ignore_errors=True)
                os.makedirs(w)
                if not prepare(src, os.path.join(w, "in"), edge, a.ref):
                    res.write(f"{cid}\t{filt}\tnofile\t\t\t\t\t\t\n")
                    continue
                argv = split_args(args)
                p = run_side(w, "perl", filt, argv, port)
                r = run_side(w, "port", filt, argv, port)
                compared += 1
                d = compare(p, r)
                status = "differ" if d else "same"
                if d:
                    differ += 1
                    with tarfile.open(os.path.join(a.out, "fail", cid + ".tar.gz"), "w:gz") as t:
                        for side, x in (("perl", p), ("port", r)):
                            for k in ("stdout", "stderr"):
                                info = tarfile.TarInfo(f"{side}/{k}")
                                info.size = len(x[k])
                                t.addfile(info, io.BytesIO(x[k]))
                            info = tarfile.TarInfo(f"{side}/exit")
                            e = str(x["rc"]).encode() + b"\n"
                            info.size = len(e)
                            t.addfile(info, io.BytesIO(e))
                            t.add(os.path.join(w, side), f"{side}/run", filter=lambda ti: None if ti.name.endswith("/in") else ti)
                        tout = os.path.join(w, "in", "t.out")
                        if not os.path.exists(tout) or os.path.getsize(tout) < 5_000_000:
                            t.add(os.path.join(w, "in"), "in")
                parts = ",".join(k for k, _ in d)
                fd = d[0][0] + ": " + d[0][1] if d else ""
                fd = fd.replace("\t", "\\t").replace("\n", "\\n")
                res.write(f"{cid}\t{filt}\t{status}\t{parts}\t{p['rc']}\t{r['rc']}\t{p['secs']:.3f}\t{r['secs']:.3f}\t{fd}\n")
                res.flush()
    finally:
        shutil.rmtree(top, ignore_errors=True)
    print(f"{n} cases, {compared} compared, {differ} differ")


if __name__ == "__main__":
    main()
