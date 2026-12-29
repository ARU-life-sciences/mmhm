#!/usr/bin/env python3
"""Generate the synthetic inputs of the high-confidence filter comparison (hcf_cases.tsv).

Usage: gen_hcf_inputs.py OUTDIR

Writes NAME.out and NAME.ss pairs in tRNAscan-SE 2.0's tabular (-o) and secondary structure (-f)
formats, built to reach the parts of EukHighConfidenceFilter and MitoHighConfidenceFilter that
real tRNAscan-SE output rarely does: scores at each cutoff, more than 40 copies of an anticodon
(in the last isotype too), NNN anticodons, isotypes with no tRNA of that type, scores that are
not numbers, missing header columns, CRLF line ends, records missing from one file, and files
long enough for the progress dots. Deterministic (fixed seeds), random sequence only.
"""
import os
import random
import sys
import zlib

SEED = 20261229

HDR = {
    # -H --detail (euk): HMM and 2'Str columns, isotype CM and score
    "euk_h": (
        ["Sequence", "", "tRNA", "Bounds", "tRNA", "Anti", "Intron Bounds", "Inf", "HMM", "2'Str", "Isotype", "Isotype", "      "],
        ["Name", "tRNA #", "Begin", "End", "Type", "Codon", "Begin", "End", "Score", "Score", "Score", "CM", "Score", "Note"],
    ),
    # --detail without -H
    "euk_d": (
        ["Sequence", "", "tRNA", "Bounds", "tRNA", "Anti", "Intron Bounds", "Inf", "Isotype", "Isotype", "      "],
        ["Name", "tRNA #", "Begin", "End", "Type", "Codon", "Begin", "End", "Score", "CM", "Score", "Note"],
    ),
    # --detail --mt mammal: the isotype model's Type (cytosolic or mito)
    "euk_mt": (
        ["Sequence", "", "tRNA", "Bounds", "tRNA", "Anti", "Intron Bounds", "Inf", "Isotype", "Isotype", "Type", "      "],
        ["Name", "tRNA #", "Begin", "End", "Type", "Codon", "Begin", "End", "Score", "CM", "Score", "         ", "Note"],
    ),
    # -M (mitochondrial models)
    "mito": (
        ["Sequence", "", "tRNA", "Bounds", "tRNA", "Anti", "Intron Bounds", "Inf", "      "],
        ["Name", "tRNA #", "Begin", "End", "Type", "Codon", "Begin", "End", "Score", "Note"],
    ),
}

AA = {
    "Ala": "AGC GGC CGC TGC", "Gly": "ACC GCC CCC TCC", "Pro": "AGG GGG CGG TGG", "Thr": "AGT GGT CGT TGT",
    "Val": "AAC GAC CAC TAC", "Ser": "AGA GGA CGA TGA ACT GCT", "Arg": "ACG GCG CCG TCG CCT TCT",
    "Leu": "AAG GAG CAG TAG CAA TAA", "Phe": "AAA GAA", "Asn": "ATT GTT", "Lys": "CTT TTT", "Asp": "ATC GTC",
    "Glu": "CTC TTC", "His": "ATG GTG", "Gln": "CTG TTG", "Tyr": "ATA GTA", "Sup": "CTA TTA",
    "Ile": "AAT GAT TAT", "Met": "CAT", "Cys": "ACA GCA", "Trp": "CCA", "SeC": "TCA",
}
AA = {k: v.split() for k, v in AA.items()}
ISOS = list(AA)
RULER = "         *    |    *    |    *    |    *    |    *    |    *    |    *    |    *    |    *    |"


def rng_for(name):
    return random.Random(SEED + zlib.crc32(name.encode()))


class Set:
    """One input pair: rows of the -o file and records of the -f file."""

    def __init__(self, name, layout, eol="\n", hdr=None, short_rule=False):
        self.name, self.layout, self.eol, self.hdr = name, layout, eol, hdr
        # short_rule: a rule line starting with 4 dashes, which the filters (/^-----/) read as a tRNA
        self.short_rule = short_rule
        self.rng = rng_for(name)
        self.rows, self.ss, self.n = [], [], {}
        self.header = True

    def add(self, seq="chr1", iso=None, ac=None, inf=None, hmm=None, ss=None, cm=None, isc=None, note="",
            hit="cytosolic", begin=None, end=None, intron=None, in_out=True, in_ss=True, ss_extra=None, trna=None):
        r = self.rng
        iso = iso or r.choice(ISOS)
        ac = ac or r.choice(AA.get(iso, ["NNN"]))
        n = trna if trna is not None else self.n.get(seq, 0) + 1
        self.n[seq] = max(self.n.get(seq, 0), n)
        length = r.randint(71, 90)
        if begin is None:
            begin = r.randint(1, 10_000_000)
            end = begin + length - 1 if r.random() < 0.5 else begin - length + 1
        fmt = lambda v, d=1: v if isinstance(v, str) else f"{v:.{d}f}"
        inf = fmt(inf if inf is not None else round(r.uniform(20, 95), 1))
        hmm = fmt(hmm if hmm is not None else round(r.uniform(10, 70), 2), 2)
        ss = fmt(ss if ss is not None else round(r.uniform(2, 30), 2), 2)
        cm = cm or iso
        isc = fmt(isc if isc is not None else round(r.uniform(40, 130), 1))
        ib, ie = intron or (0, 0)
        cols = [f"{seq} ", str(n), str(begin), str(end), iso, ac, str(ib), str(ie), inf]
        if self.layout == "euk_h":
            cols += [hmm, ss, cm, isc, note]
        elif self.layout == "euk_d":
            cols += [cm, isc, note]
        elif self.layout == "euk_mt":
            cols += [cm, isc, hit, note]
        else:
            cols += [note]
        if in_out:
            self.rows.append("\t".join(cols))
        if in_ss:
            lo, hi = sorted((int(begin), int(end))) if str(begin).isdigit() and str(end).isdigit() else (1, length)
            rec = [f"{seq}.trna{n} ({begin}-{end})\tLength: {length} bp",
                   f"Type: {iso}\tAnticodon: {ac} at 34-36 ({lo + 33}-{lo + 35})\tScore: {inf}"]
            if intron:
                rec.append(f"Possible intron: 38-{38 + ie - ib} ({ib}-{ie})")
            if self.layout == "euk_h":
                if "pseudo" in note:
                    rec.append(f"Possible pseudogene:  HMM Sc={hmm}\tSec struct Sc={ss}")
                else:
                    rec.append(f"HMM Sc={hmm}\tSec struct Sc={ss}")
            rec += ss_extra or []
            rec.append(RULER[: length + 5])
            rec.append("Seq: " + "".join(r.choice("ACGT") for _ in range(length)))
            rec.append("Str: " + "".join(r.choice("<>.") for _ in range(length)))
            rec.append("")
            self.ss.append(rec)

    def write(self, outdir):
        e = self.eol
        with open(os.path.join(outdir, self.name + ".out"), "w", newline="") as f:
            if self.header:
                h1, h2 = self.hdr or HDR[self.layout]
                rule = ["----" if self.short_rule else "--------"] + ["-" * max(4, len(c)) for c in h2[1:]]
                f.write("\t".join(h1) + e + "\t".join(h2) + e + "\t".join(rule) + e)
            for row in self.rows:
                f.write(row + e)
        with open(os.path.join(outdir, self.name + ".ss"), "w", newline="") as f:
            for rec in self.ss:
                f.write("".join(line + e for line in rec))


def euk_sets():
    sets = []

    s = Set("euk_empty", "euk_h")
    s.header = False
    sets.append(s)
    sets.append(Set("euk_headers", "euk_h"))

    # every cutoff hit exactly, just under and just over, and each kind of note
    s = Set("euk_cutoffs", "euk_h")
    for inf in (49.9, 50.0, 50.1):
        for ss in (9.99, 10.0, 10.01):
            for isc in (69.9, 70.0, 70.1):
                s.add(iso="Ala", inf=inf, ss=ss, isc=isc)
    s.add(iso="Ala", cm="Gly", inf=80, ss=20, isc=100)          # isotype mismatch
    s.add(iso="Undet", ac="NNN", cm="Ala", inf=80, ss=20, isc=100)  # undetermined isotype
    s.add(iso="Ala", ac="CCC", inf=80, ss=20, isc=100)          # unexpected anticodon
    s.add(iso="SeC", ac="TCA", inf=80, ss=2, isc=100)           # SeC escapes the ss cutoff
    s.add(iso="Leu", inf=80, ss=20, isc=100, note="pseudo")
    s.add(iso="Leu", inf=80, ss=20, isc=100, note="IPD:-3.1")
    s.add(iso="Ser", inf=80, ss=20, isc=100, intron=(120, 140))
    for chrom in ("chrM", "M", "chrMT", "MT", "chrM2"):
        s.add(seq=chrom, iso="Gly", inf=80, ss=20, isc=100)
    s.add(seq="12", iso="Pro", inf=80, ss=20, isc=100)
    sets.append(s)

    # tertiary filter: 45 Gly GCC (filtered, a later isotype exists), 46 Val TAC (the last
    # isotype: Perl skips it), 42 NNN (no isotype: Perl warns), and some of everything else
    s = Set("euk_tertiary", "euk_h")
    for i in range(45):
        s.add(seq=f"chr{i % 3 + 1}", iso="Gly", ac="GCC", inf=60 + i % 30, ss=20, isc=70 + i * 0.6)
    for i in range(46):
        s.add(seq=f"chr{i % 2 + 1}", iso="Val", ac="TAC", inf=70, ss=20, isc=70 + i * 0.5)
    for i in range(42):
        s.add(seq="chr4", iso="Undet", ac="NNN", cm="Leu", inf=70, ss=20, isc=90)
    for iso in ISOS:
        s.add(iso=iso, inf=70, ss=20, isc=95)
    sets.append(s)

    # the tertiary filter on isotype scores that are not numbers
    s = Set("euk_tertiary_nonnum", "euk_h")
    odd = ["Inf5", "abc", "nan(1)", "infx", "", "75.5", "1e2x"]
    for i in range(45):
        s.add(seq="chr1", iso="Gly", ac="GCC", inf=70, ss=20, isc=odd[i % len(odd)] if i % 3 == 0 else 70 + i * 0.5)
    s.add(iso="Leu", inf=70, ss=20, isc=90)
    sets.append(s)

    # the copy-count boundary: 40 Gly GCC (at the cutoff: not filtered) and 41 Ala AGC (over
    # it), isotype scores spread from 70 so that -e2 above 70 has copies to tag, and a later
    # isotype so neither is the last
    s = Set("euk_tert40", "euk_h")
    for i in range(40):
        s.add(seq=f"chr{i % 2 + 1}", iso="Gly", ac="GCC", inf=70, ss=20, isc=70 + i * 0.5)
    for i in range(41):
        s.add(seq=f"chr{i % 3 + 1}", iso="Ala", ac="AGC", inf=70, ss=20, isc=70 + i * 0.5)
    s.add(iso="Val", ac="TAC", inf=70, ss=20, isc=90)
    sets.append(s)

    # 41 copies of Gly GCC but none of Type Gly, and a later isotype: Perl dies at line 611
    s = Set("euk_notype", "euk_h")
    for i in range(41):
        s.add(iso="Ala", ac="GCC", inf=70, ss=20, isc=90)
    s.add(iso="Leu", inf=70, ss=20, isc=90)
    sets.append(s)

    # the same with no later isotype: skipped, no crash
    s = Set("euk_notype_last", "euk_h")
    for i in range(41):
        s.add(iso="Ala", ac="GCC", inf=70, ss=20, isc=90)
    sets.append(s)

    # scores and coordinates that are not numbers
    s = Set("euk_nonnum", "euk_h", short_rule=True)
    odd = ["abc", "", "1e2x", " 7", "inf", "nan", "-Infinity", "0x1A", "1_000", "  ", "+.5", "5.",
           "\x01ctl\x7f", "x" * 70, "Inf5", "nanq", "1e", "--3", "infx", "nan(1)", "1.#INF", "nan()", "80.5", "\xe9t\xe9"]
    for v in odd:
        s.add(iso="Ala", inf=v, ss=20, isc=90)
        s.add(iso="Gly", inf=80, ss=v, isc=90)
        s.add(iso="Pro", inf=80, ss=20, isc=v)
    s.add(iso="Thr", begin="10x", end="abc")
    s.add(iso="Thr", begin="", end="5")
    sets.append(s)

    s = Set("euk_crlf", "euk_h", eol="\r\n")
    for i in range(20):
        s.add(inf=70, ss=20, isc=90)
    sets.append(s)

    # no -H: Perl reads the seqname column as the ss score (column 0)
    s = Set("euk_noh", "euk_d")
    for seq in ("chr1", "12", "9", "10.5x", "0"):
        for i in range(3):
            s.add(seq=seq, inf=70, isc=90)
    sets.append(s)

    s = Set("euk_mt", "euk_mt")
    for i in range(30):
        s.add(inf=70, isc=90, hit="mito" if i % 3 == 0 else "cytosolic")
    s.add(inf=70, isc=90, hit="other")
    sets.append(s)

    # the same tRNA twice, rows missing from the ss file, records missing from the -o file, a
    # Type line before any record, and lines the patterns do not take
    s = Set("euk_mismatch", "euk_h")
    s.add(seq="chr1", trna=1, iso="Ala", inf=70, ss=20, isc=90)
    s.add(seq="chr1", trna=1, iso="Ala", inf=30, ss=20, isc=90)
    s.add(seq="chr1", trna=2, iso="Gly", inf=70, ss=20, isc=90, in_ss=False)
    s.add(seq="chr1", trna=3, iso="Gly", inf=30, ss=20, isc=90, in_out=False)
    s.add(seq="chr1", trna=4, iso="Gly", inf=70, ss=20, isc=90, in_out=False)
    s.add(seq="chr2", iso="Pro", inf=70, ss=20, isc=90, ss_extra=["Possible truncation, pseudogene:  HMM Sc=1\tSec struct Sc=2",
                                                                  "Seq: AC GT", "Str: >>>> ", "HMM Sc=\tSec struct Sc=1"])
    s.add(seq="chr2", iso="Pro", inf=30, ss=20, isc=90, ss_extra=["Possible pseudogene: HMM Sc=1 Sec struct Sc=2"])
    s.ss.insert(0, ["Type: Ala\tAnticodon: AGC at 1-3 (4-6)\tScore: 5", "Str: ...", ""])
    s.ss.append(["nodot (1-2)\tLength: 2 bp", "Type: Ala\tAnticodon: AGC at 1-3 (4-6)\tScore: 5", "Str: ..", ""])
    sets.append(s)

    # header problems: no Isotype CM, no Note
    s = Set("euk_nocm", "mito")
    s.add(inf=70)
    sets.append(s)
    s = Set("euk_nonote", "euk_h", hdr=(HDR["euk_h"][0], HDR["euk_h"][1][:-1] + ["Notes"]))
    s.add(inf=70)
    sets.append(s)

    # long enough for progress dots (every 1,000 lines) and a newline (every 50,000)
    s = Set("euk_big", "euk_h")
    for i in range(51_000):
        s.add(seq=f"scaf{i // 500}", inf=60, ss=20, isc=90)
    sets.append(s)
    return sets


def mito_sets():
    sets = []
    s = Set("mito_empty", "mito")
    s.header = False
    sets.append(s)
    sets.append(Set("mito_headers", "mito"))

    s = Set("mito_models", "mito")
    s.add(iso="Ala", inf=60)
    s.add(iso="Ala", inf=25)             # below the best and the cutoff: pseudo
    for v in (70, 45, 30, 29.9, 20):
        s.add(iso="Gly", inf=v)          # extra genes and pseudogenes
    s.add(iso="Pro", inf=10)             # alone: kept whatever its score
    for ac in ("TAA", "TAG", "CAG"):
        s.add(iso="Leu", ac=ac, inf=50)  # Leu CAG: both Leu models seen, so tagged
    s.add(iso="Ser", ac="GCT", inf=50)
    s.add(iso="Ser", ac="AGA", inf=50)   # SerTGA not seen: not tagged
    s.add(iso="Undet", ac="NNN", inf=40)
    s.add(iso="SeC", ac="TCA", inf=20)
    s.add(iso="Sup", ac="CTA", inf=35)
    s.add(iso="Thr", inf=-5)
    s.add(iso="Thr", inf=-2)             # all below 0, the starting best: both tagged
    s.add(iso="Met", inf=55, note="pseudo", ss_extra=["Note: from tRNAscan-SE"])
    s.add(iso="Met", inf=50, ss_extra=["Note: second"])
    s.add(iso="Trp", inf=40, in_ss=False)
    sets.append(s)

    s = Set("mito_nonnum", "mito", short_rule=True)
    for v in ["abc", "", "1e2x", " 7", "inf", "nan", "0x1A", "\x01ctl", "x" * 70, "nan", "abc", "Inf5", "nanx", "1.#INF",
              "nan(1)", "45.5", "infx", "50"]:
        s.add(iso="Ala", inf=v)
        s.add(iso="Undet", ac="NNN", inf=v)
    # a model whose best score is not a whole number, then texts that are infinities with more
    for v in ["45.5", "Inf5", "20", "nanx"]:
        s.add(iso="Gly", inf=v)
    for v in ["-5", "abc", "Inf5"]:
        s.add(iso="Pro", inf=v)
    s.add(iso="Gly", begin="10x", end="abc")
    sets.append(s)

    s = Set("mito_crlf", "mito", eol="\r\n")
    for i in range(15):
        s.add(inf=40)
    sets.append(s)

    s = Set("mito_nonote", "mito", hdr=(HDR["mito"][0], HDR["mito"][1][:-1] + ["Notes"]))
    s.add(inf=70)
    sets.append(s)

    s = Set("mito_big", "mito")
    for i in range(51_000):
        s.add(seq=f"mt{i // 30}", inf=40)
    sets.append(s)
    return sets


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    for s in euk_sets() + mito_sets():
        s.write(out)


if __name__ == "__main__":
    main()
