#!/usr/bin/env python3
"""Summarise results.tsv (from compare.py): identity counts, a per-case table and the time split.
For runs without the shim (run_links.sh; per-call columns NA): identity counts and whole-run
times by mode only.
Usage: summarise.py results.tsv"""
import csv
import sys
from collections import defaultdict

rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
n = len(rows)
ident = sum(r["identical"] == "yes" for r in rows)
ok = sum(r["base_exit"] == "0" and r["var_exit"] == "0" for r in rows)
print(f"cases: {n}; outputs identical: {ident}/{n}; both runs exit 0: {ok}/{n}")
print(f"raw differing files: {dict((k, sum(r['raw_differing'] == k for r in rows)) for k in set(r['raw_differing'] for r in rows))}")
if all(r["var_calls_mmhm"] == "NA" for r in rows):
    print(f"files compared: {sum(int(r['files']) for r in rows)}")
    agg = defaultdict(lambda: defaultdict(float))
    for r in rows:
        a = agg[(r["args"], r["threads"])]
        a["n"] += 1
        a["base"] += float(r["base_wall_s"])
        a["var"] += float(r["var_wall_s"])
        a["base_mb"] = max(a["base_mb"], float(r["base_rss_mb"]))
        a["var_mb"] = max(a["var_mb"], float(r["var_rss_mb"]))
    print()
    print("| mode | thr | cases | Infernal s | mmhm s | faster | peak MB Infernal | peak MB mmhm |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    for (m, t), a in sorted(agg.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        print(f"| `{m}` | {t} | {int(a['n'])} | {a['base']:.1f} | {a['var']:.1f} | {a['base'] / a['var']:.2f}x "
              f"| {a['base_mb']:.0f} | {a['var_mb']:.0f} |")
    b, v = sum(float(r["base_wall_s"]) for r in rows), sum(float(r["var_wall_s"]) for r in rows)
    print(f"| all | | {n} | {b:.1f} | {v:.1f} | {b / v:.2f}x | | |")
    sys.exit(0)
calls = defaultdict(int)
for r in rows:
    calls["mmhm"] += int(r["var_calls_mmhm"])
    calls["infernal"] += int(r["var_calls_infernal"])
    calls["cmscan"] += int(r["var_calls_cmscan"])
print(f"search calls in shim runs: mmhm {calls['mmhm']}, Infernal cmsearch {calls['infernal']}, cmscan {calls['cmscan']} (plus -h checks)")
print()


def fl(x):
    try:
        return float(x)
    except ValueError:
        return float("nan")


hdr = ["case", "mode", "thr", "ident", "mmhm/inf/cmscan calls", "base s", "shim s", "speedup", "base MB", "shim MB",
       "base: cmsearch s (mmhm-able / trunc)", "base: cmscan s", "base: other s", "mmhm-able % of base", "shim: mmhm s"]
print("| " + " | ".join(hdr) + " |")
print("|" + "---|" * len(hdr))
for r in rows:
    bw = fl(r["base_wall_s"])
    nt = fl(r["base_notrunc_s"])
    print("| " + " | ".join([
        r["id"], r["args"], r["threads"], r["identical"],
        f"{r['var_calls_mmhm']}/{r['var_calls_infernal']}/{r['var_calls_cmscan']}",
        f"{bw:.1f}", f"{fl(r['var_wall_s']):.1f}", r["speedup"], r["base_rss_mb"], r["var_rss_mb"],
        f"{fl(r['base_cmsearch_s']):.1f} ({nt:.1f} / {fl(r['base_trunc_s']):.1f})",
        f"{fl(r['base_cmscan_s']):.1f}", f"{fl(r['base_other_s']):.1f}",
        f"{100 * nt / bw:.0f}%", f"{fl(r['var_mmhm_s']):.1f}"]) + " |")

# aggregate by mode over 1-thread cases
print()
agg = defaultdict(lambda: defaultdict(float))
for r in rows:
    key = (r["args"], r["threads"])
    a = agg[key]
    a["n"] += 1
    for k in ("base_wall_s", "var_wall_s", "base_cmsearch_s", "base_notrunc_s", "base_trunc_s", "base_cmscan_s",
              "base_other_s", "var_mmhm_s", "var_infernal_s", "var_cmscan_s", "var_other_s"):
        a[k] += fl(r[k])
hdr = ["mode", "thr", "cases", "base s", "shim s", "speedup", "notrunc s base->mmhm", "cmsearch speedup",
       "mmhm-able % of base", "trunc+cmscan % of base", "other % of base"]
print("| " + " | ".join(hdr) + " |")
print("|" + "---|" * len(hdr))
for (m, t), a in sorted(agg.items(), key=lambda kv: (kv[0][1], kv[0][0])):
    bw = a["base_wall_s"]
    print("| " + " | ".join([
        m, t, str(int(a["n"])), f"{bw:.1f}", f"{a['var_wall_s']:.1f}", f"{bw / a['var_wall_s']:.2f}",
        f"{a['base_notrunc_s']:.1f} -> {a['var_mmhm_s']:.1f}",
        f"{a['base_notrunc_s'] / max(a['var_mmhm_s'], 1e-9):.2f}",
        f"{100 * a['base_notrunc_s'] / bw:.0f}%",
        f"{100 * (a['base_trunc_s'] + a['base_cmscan_s']) / bw:.0f}%",
        f"{100 * a['base_other_s'] / bw:.0f}%"]) + " |")
