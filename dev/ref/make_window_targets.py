#!/usr/bin/env python3
"""Writes tests/data/cm/windows.fa.gz, the target of the window-boundary goldens: sequences
longer than cmsearch's 100,000-residue windows, with tRNAs of tests/data/cm/targets.fa
(mrum-tRNA.1-10) and two snR75 emissions (Infernal's `cmemit -N 2 --seed 28 snR75.c.cm`) on
both strands, across window boundaries (whole in the window before, in the window after, in
both, in neither), and cut by both ends of their sequences; a sequence of exactly one window
and one of a window and one residue; short ones between them, and an empty one, so that a
segment of the target holds several sequences and a sequence starts in one segment and has
its first residues in the next. tRNA5.c.cm's windows overlap by maxW = 90 residues, snR75's
by 177. The flanks repeat one random block of 9,960 residues (166 lines; seeded), so the file
compresses to a few kB.

  python3 dev/ref/make_window_targets.py      (from the repository root)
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
snr = [
    "AGAACAUGACUAGUCCGAUGAUGAGUCAGAAAUGCCCCCAACCCGCGAUUUCUUGCUGUC"
    "AGCUGAGUAAACAUACUUUCAAUCCCAUCAUGCCCUACCGAA",
    "CGACGACGAGUGCUUCUUUAGAUGACGAGUCUGAUUACCGUCAGUGCUGCGAGGACAAUG"
    "UAUCAAUUCCAUUUAUGCCUUGCUCAAA",
]

rng = random.Random(20261228)
block = "".join(rng.choice("ACGU") for _ in range(9960))


def rc(s):
    return s[::-1].translate(str.maketrans("ACGU", "UGCA"))


def seq(length, plants, degenerate=()):
    """`length` residues of flank, then each (1-based start, residues) written over it."""
    s = list((block * (length // len(block) + 1))[:length])
    for start, r in plants:
        assert 1 <= start and start - 1 + len(r) <= length, (start, len(r), length)
        s[start - 1:start - 1 + len(r)] = r
    for p, c in degenerate:
        s[p - 1] = c
    return "".join(s)


def at_end(length, r):
    """`r` as the last residues of a sequence of `length`."""
    return (length - len(r) + 1, r)


seqs = [
    ("win4", "four windows of tRNA5: tRNAs across the boundaries, cut at both ends",
     seq(310_000, [
         (1, t[0][15:]),                # top, 5' end cut by the start
         (50_001, rc(t[1])),            # bottom, inside window 1
         (99_840, rc(t[3])),            # bottom, whole in window 1 only (2 starts at 99,911)
         (99_931, t[2]),                # top, whole in window 2 only (1 ends at 100,000)
         (150_001, snr[0]),             # top, inside window 2
         (199_895, t[8]),               # top, 110 nt: whole in neither window
         (260_001, rc(snr[1])),         # bottom, inside window 3
         (299_915, rc(t[4])),           # bottom, whole in windows 3 and 4
         at_end(310_000, rc(t[5][12:])),  # bottom, 5' end cut by the end of the sequence
     ], degenerate=[(99_990, "N"), (200_050, "R"), (300_010, "N")])),
    ("short1", "1,500 nt, a tRNA inside", seq(1_500, [(700, t[6])])),
    ("empty", "no residues", ""),
    ("w100000", "exactly one window, tRNAs cut at both ends",
     seq(100_000, [
         (1, rc(t[7][:-10])),           # bottom, 3' end cut by the start of the sequence
         (40_001, t[5]),                # top, inside
         at_end(100_000, t[9][:-14]),   # top, 3' end cut by the end
     ])),
    ("w100001", "one window and one residue",
     seq(100_001, [
         (1, t[6][30:]),                # top, 5' end cut by the start
         at_end(100_001, t[0][:-20]),   # top, 3' end cut by the end: in the 91-residue window 2
     ])),
    ("snr2w", "two windows of snR75 (its windows overlap by 177)",
     seq(120_000, [
         (99_950, snr[1]),              # top, whole in window 2 only (it starts at 99,824)
         at_end(120_000, rc(snr[0])),   # bottom, at the end
     ])),
    ("short2", "200 nt of flank", seq(200, [])),
    ("tiny", "30 nt of a tRNA", t[8][40:70]),
]
with gzip.GzipFile(data / "windows.fa.gz", "wb", mtime=0) as f:
    for n, d, s in seqs:
        f.write(f">{n} {d}\n".encode())
        for i in range(0, len(s), 60):
            f.write(s[i:i + 60].encode() + b"\n")
