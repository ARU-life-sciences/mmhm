#!/usr/bin/env python3
"""Pair each cmsearch call of a baseline run with the same call of the shim run (same order:
the outputs are identical) and total Infernal vs mmhm wall time and peak RSS per option set.
Usage: calls_by_option.py [RESULTS_DIR] > calls_by_option.tsv"""
import collections, os, re, sys
root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
agg = collections.defaultdict(lambda: [0, 0.0, 0.0, 0, 0])
for c in sorted(os.listdir(root)):
    d = os.path.join(root, c)
    if not os.path.exists(f"{d}/case.txt"):
        continue
    var = "all" if os.path.isdir(f"{d}/all") else "mmhm"
    try:
        b = [l.rstrip("\n").split("\t") for l in open(f"{d}/infernal/cmshim.log")]
        v = [l.rstrip("\n").split("\t") for l in open(f"{d}/{var}/cmshim.log")]
    except FileNotFoundError:
        continue
    b = [x for x in b if not x[0].endswith("cmscan") and x[6] != "-h"]
    v = [x for x in v if not x[0].endswith("cmscan") and x[6] != "-h"]
    if len(b) != len(v):
        print(f"{c}: call counts differ ({len(b)} vs {len(v)})", file=sys.stderr)
        continue
    thr = c.rsplit(".", 1)[1]
    for x, y in zip(b, v):
        if y[0] != "mmhm":
            continue
        opts = re.sub(r"--cpu \d+", "", re.sub(r" /\S+", "", x[6])).strip()
        a = agg[(thr, opts)]
        a[0] += 1; a[1] += float(x[1]); a[2] += float(y[1])
        a[3] = max(a[3], int(x[2])); a[4] = max(a[4], int(y[2]))
print("threads\toptions\tcalls\tinfernal_s\tmmhm_s\tspeedup\tinfernal_maxrss_MB\tmmhm_maxrss_MB")
for (t, o), a in sorted(agg.items()):
    print(f"{t}\t{o}\t{a[0]}\t{a[1]:.1f}\t{a[2]:.1f}\t{a[1] / max(a[2], 1e-9):.2f}\t{a[3] / 1024:.0f}\t{a[4] / 1024:.0f}")
