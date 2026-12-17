#!/usr/bin/env python3
"""Writes the targets of the truncated-hit goldens, tests/data/cm/trunc.fa and
tests/data/cm/trunc_long.fa.gz: tRNAs of tests/data/cm/targets.fa (mrum-tRNA.1-10) cut at the
5' end, the 3' end or both by the ends of their sequence, on either strand, among random
flanks (seeded), in sequences shorter than, equal to and longer than maxW (90 for tRNA5.c.cm),
and one sequence of two windows (100,150 residues) with a cut tRNA at each end.

  python3 dev/ref/make_trunc_targets.py      (from the repository root)
"""
import gzip
import random
from pathlib import Path

root = Path(__file__).resolve().parents[2]
data = root / "tests/data/cm"

trna = {}
name = None
for line in open(data / "targets.fa"):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:].split()[0]
        trna[name] = ""
    elif name is not None:
        trna[name] += line
t = [trna[f"mrum-tRNA.{i}"] for i in range(1, 11)]

rng = random.Random(20261217)


def flank(n):
    return "".join(rng.choice("ACGU") for _ in range(n))


def rc(s):
    return s[::-1].translate(str.maketrans("ACGU", "UGCA"))


seqs = [
    ("full_flanks", "tRNA 1 whole, 20 nt each side (112 nt)",
     flank(20) + t[0] + flank(20)),
    ("cut5_15", "tRNA 2 without its first 15 nt", t[1][15:] + flank(15)),
    ("cut5_40", "tRNA 3 without its first 40 nt", t[2][40:] + flank(5)),
    ("cut3_12", "tRNA 4 without its last 12 nt", flank(10) + t[3][:-12]),
    ("cut3_45", "the first 30 nt of tRNA 5", t[4][:30]),
    ("cut53", "tRNA 6 without 10 nt at each end", t[5][10:-10]),
    ("cut5_rc", "tRNA 7 without its first 20 nt, bottom strand",
     rc(t[6][20:] + flank(10))),
    ("cut3_rc", "tRNA 8 without its last 20 nt, bottom strand",
     rc(flank(10) + t[7][:-20])),
    ("cut53_rc", "tRNA 10 without 8 nt at each end, bottom strand", rc(t[9][8:-8])),
    ("both_90", "the last 40 nt of tRNA 1 and the first 40 of tRNA 2 (90 nt)",
     t[0][-40:] + flank(10) + t[1][:40]),
    ("both_91", "the last 40 nt of tRNA 1 and the first 40 of tRNA 2 (91 nt)",
     t[0][-40:] + flank(11) + t[1][:40]),
    ("ends_200", "tRNA 3 cut 5' and tRNA 4 cut 3', 100 nt apart",
     t[2][25:] + flank(100) + t[3][:-25]),
    ("tiny", "20 nt of tRNA 9", t[8][50:70]),
    ("mixed", "bottom-strand tRNA 6 cut 3', then tRNA 5 cut 5'",
     rc(t[5][:-15]) + flank(30) + t[4][15:]),
]
with open(data / "trunc.fa", "w") as f:
    for n, d, s in seqs:
        f.write(f">{n} {d}\n")
        for i in range(0, len(s), 60):
            f.write(s[i:i + 60] + "\n")

head, tail = t[6][20:], t[7][:-20]
long = head + flank(100_150 - len(head) - len(tail)) + tail
with gzip.GzipFile(data / "trunc_long.fa.gz", "wb", mtime=0) as f:
    f.write(b">long tRNA 7 cut 5' at the start and tRNA 8 cut 3' at the end, two windows\n")
    for i in range(0, len(long), 60):
        f.write(long[i:i + 60].encode() + b"\n")
