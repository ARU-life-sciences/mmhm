#!/usr/bin/env python3
"""Compare tRNAscan-SE outputs of the baseline (every cmsearch on Infernal 1.1.5) with the
shim run (--notrunc cmsearch calls on mmhm), case by case, and summarise the shim logs.

Usage: compare.py [RESULTS_DIR] > results.tsv     (diffs of differing files on stderr)

Every file the two runs wrote is compared byte for byte (out.txt, ss.txt, iso.txt, stats.txt,
out.bed, out.gff, out.fa, and tRNAscan-SE's own stdout/stderr), except time.txt and
cmshim.log, which are this harness's timing records. Both runs use the same output names
(relative, in their own directory), the same input path and the same temp-dir path, so
paths and temp file names need no normalisation. Runs without the shim (run_links.sh: no
cmshim.log in either run) get NA in the columns from the shim's per-call log.

Normalised before comparing (column raw_identical says whether a case matched even without it):
  N1 'scan results (on host H)'       -> host name (both runs are on one node anyway)
  N2 'Started: DATE', '... ended: DATE' -> the date/time stamps tRNAscan-SE writes with `date`
  N3 'Script CPU time: X s', 'Scan CPU time: X s', '<label> CPU time: X s',
     'Scan speed: X Kbp/sec|bp/sec', 'Overall scan speed: X bp/sec'
                                      -> the run-time measurements in the -m stats file
Nothing else is changed.
"""
import difflib
import os
import re
import sys

NORM = [
    (re.compile(r"scan results \(on host [^)]*\)"), "scan results (on host H)"),
    (re.compile(r"^(Started: ).*$", re.M), r"\1DATE"),
    (re.compile(r"^(.* ended: ).*$", re.M), r"\1DATE"),
    (re.compile(r"^(.*CPU time:\s+)[0-9.]+( s)$", re.M), r"\1X\2"),
    (re.compile(r"^(\s*(?:Overall s|S)can speed:\s+)[0-9.]+", re.M), r"\1X"),
]
SKIP = {"time.txt", "cmshim.log"}


def norm(b):
    s = b.decode("latin-1")
    for rx, rep in NORM:
        s = rx.sub(rep, s)
    return s


def read_time(d):
    """(wall_s, maxrss_kb, exit) from /usr/bin/time -f '%e %M' plus the driver's exit line."""
    wall = rss = ext = ""
    try:
        for ln in open(os.path.join(d, "time.txt")):
            ln = ln.strip()
            if ln.startswith("exit "):
                ext = ln.split()[1]
            elif re.match(r"^[0-9.]+ [0-9]+$", ln):
                wall, rss = ln.split()
    except FileNotFoundError:
        pass
    return wall, rss, ext


def read_shim(d):
    """Per-call records from the shim log: (engine, kind, wall, rss, rc, args)."""
    calls = []
    try:
        for ln in open(os.path.join(d, "cmshim.log")):
            f = ln.rstrip("\n").split("\t")
            eng, wall, rss, rc, args = f[0], float(f[1]), int(f[2]), f[5], f[6] if len(f) > 6 else ""
            a = args.split()
            if eng in ("cmscan", "mmhm-cmscan"):
                kind = "cmscan"
            elif a == ["-h"]:
                kind = "help"
            elif "--notrunc" in a:
                kind = "notrunc"
            else:
                kind = "trunc"
            calls.append((eng, kind, wall, rss, rc, args))
    except FileNotFoundError:
        pass
    return calls


def summ(calls, pred):
    sel = [c for c in calls if pred(c)]
    return len(sel), sum(c[2] for c in sel), max((c[3] for c in sel), default=0)


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.environ["TRNACMP_WORK"], "results")
    cols = ["id", "dataset", "args", "threads", "order", "host", "identical", "raw_identical", "files",
            "differing", "raw_differing", "base_exit", "var_exit",
            "var_calls_mmhm", "var_calls_infernal", "var_calls_cmscan", "help_calls",
            "base_wall_s", "var_wall_s", "speedup", "base_rss_mb", "var_rss_mb",
            "base_cmsearch_s", "base_notrunc_s", "base_notrunc_n", "base_trunc_s", "base_trunc_n",
            "base_cmscan_s", "base_other_s", "var_mmhm_s", "var_infernal_s", "var_cmscan_s", "var_other_s",
            "base_max_call_rss_mb", "var_mmhm_max_rss_mb", "nonzero_call_exits"]
    print("\t".join(cols))
    for cid in sorted(os.listdir(root)):
        cdir = os.path.join(root, cid)
        if not os.path.exists(os.path.join(cdir, "case.txt")):
            continue
        meta = dict(ln.rstrip("\n").split("\t", 1) for ln in open(os.path.join(cdir, "case.txt")))
        order = meta["order"].split()
        var = [e for e in order if e != "infernal"][0]
        bd, vd = os.path.join(cdir, "infernal"), os.path.join(cdir, var)
        if not (os.path.isdir(bd) and os.path.isdir(vd)):
            continue
        names = sorted((set(os.listdir(bd)) | set(os.listdir(vd))) - SKIP)
        diffs, rawdiffs = [], []
        for n in names:
            pb, pv = os.path.join(bd, n), os.path.join(vd, n)
            if not (os.path.exists(pb) and os.path.exists(pv)):
                diffs.append(n + "(missing)")
                rawdiffs.append(n)
                continue
            b, v = open(pb, "rb").read(), open(pv, "rb").read()
            if b != v:
                rawdiffs.append(n)
                nb, nv = norm(b), norm(v)
                if nb != nv:
                    diffs.append(n)
                    d = list(difflib.unified_diff(nb.splitlines(), nv.splitlines(),
                                                  f"{cid}/infernal/{n}", f"{cid}/{var}/{n}", lineterm="", n=1))
                    print("\n".join(d[:60]), file=sys.stderr)
        bw, brss, bx = read_time(bd)
        vw, vrss, vx = read_time(vd)
        bc, vc = read_shim(bd), read_shim(vd)
        b_cms = summ(bc, lambda c: c[1] in ("notrunc", "trunc"))
        b_nt = summ(bc, lambda c: c[1] == "notrunc")
        b_tr = summ(bc, lambda c: c[1] == "trunc")
        b_scan = summ(bc, lambda c: c[1] == "cmscan")
        b_help = summ(bc, lambda c: c[1] == "help")
        v_mm = summ(vc, lambda c: c[0] == "mmhm" and c[1] != "help")
        v_inf = summ(vc, lambda c: c[0] == "infernal" and c[1] != "help")
        v_scan = summ(vc, lambda c: c[1] == "cmscan")
        v_help = summ(vc, lambda c: c[1] == "help")
        bad = sum(1 for c in bc + vc if c[4] != "0")

        def f(x, p=1):
            return f"{x:.{p}f}"

        bwf = float(bw) if bw else float("nan")
        vwf = float(vw) if vw else float("nan")
        row = [cid, meta.get("id", cid).split(".")[0], meta["args"], meta["threads"], meta["order"].replace(" ", ">"),
               meta["host"], "yes" if not diffs else "no", "yes" if not rawdiffs else "no", str(len(names)),
               ",".join(diffs) or "-", ",".join(rawdiffs) or "-", bx, vx,
               str(v_mm[0]), str(v_inf[0]), str(v_scan[0]), f"{b_help[0]}+{v_help[0]}",
               bw, vw, f(bwf / vwf, 2) if vw and float(vw) > 0 else "NA",
               f(int(brss) / 1024) if brss else "", f(int(vrss) / 1024) if vrss else "",
               f(b_cms[1]), f(b_nt[1]), str(b_nt[0]), f(b_tr[1]), str(b_tr[0]),
               f(b_scan[1]), f(bwf - b_cms[1] - b_scan[1] - b_help[1]),
               f(v_mm[1]), f(v_inf[1]), f(v_scan[1]), f(vwf - v_mm[1] - v_inf[1] - v_scan[1] - v_help[1]),
               f(max(c[3] for c in bc if c[1] != "help") / 1024 if any(c[1] != "help" for c in bc) else 0),
               f(v_mm[2] / 1024), str(bad)]
        if not (os.path.exists(os.path.join(bd, "cmshim.log")) or os.path.exists(os.path.join(vd, "cmshim.log"))):
            per_call = set(cols[cols.index("var_calls_mmhm"):cols.index("base_wall_s")]) | \
                set(cols[cols.index("base_cmsearch_s"):])
            row = ["NA" if c in per_call else v for c, v in zip(cols, row)]
        print("\t".join(row))


if __name__ == "__main__":
    main()
