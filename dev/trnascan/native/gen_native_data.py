#!/usr/bin/env python3
"""Generate the synthetic edge-case inputs of the native tRNAscan-SE corpus (cases.tsv).

Usage: gen_native_data.py OUTDIR [--skip-big]

Deterministic: every file comes from a fixed seed (random.Random seeded per file name), so a
rerun writes the same bytes. The only tRNA sequences used are public ones shipped with the
tools: tRNAscan-SE's Demo/Example1.fa and Demo/Example2.fa, and Infernal's tutorial file
mrum-tRNAs10.fa; everything else is random sequence. --skip-big leaves out the three files of
50 Mb and more (chunking cases), which take most of the time and space.

Files written (each described where it is made below): syn_feat.fa, syn_soft.fa,
syn_iupac.fa, syn_gaps.fa, syn_names.fa, syn_emptyname.fa, syn_multi.fa, syn_multi_nz.fa, syn_crlf.fa,
syn_nonl.fa, syn_notrna.fa, syn_empty.fa, syn_noheader.fa, syn_headeronly.fa, syn_blank.fa,
syn_wide.fa, syn_tertiary.fa, syn_chunk.fa, syn_chunk1line.fa, syn_chunkmissed.fa, and two
configuration files, alt.conf (alternate models for -U) and tweaked.conf (other cutoffs).
"""
import os
import random
import sys
import zlib


def need(var, what):
    """The folder environment variable VAR names, or exit saying what it should be."""
    v = os.environ.get(var, "").rstrip("/")
    if not v:
        sys.exit(f"gen_native_data.py: set {var} to {what}")
    return v


TS = need("MMHM_TRNASCAN_INSTALL", "a tRNAscan-SE 2.0.12 installation (with its Demo/ files)")
INF = need("INFERNAL_SRC", "a built Infernal 1.1.5 source tree")
SEED = 20261229
# tRNAscan-SE's read buffer (Sequence.pm: max_seq_buffer) and overlap (seq_buf_overlap)
MAX_BUF = 50_000_000
OVERLAP = 200


def rng_for(name):
    return random.Random(SEED + zlib.crc32(name.encode()))


TABLE = bytes.maketrans(bytes(range(256)), bytes(b"ACGT"[v & 3] for v in range(256)))


def rand_dna(rng, n):
    return rng.randbytes(n).translate(TABLE).decode()


COMP = str.maketrans("ACGTUacgtuRYSWKMBDHVNryswkmbdhvn", "TGCAAtgcaaYRSWMKVHDBNyrswmkvhdbn")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    recs, name, seq = [], None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(seq)))
            name, seq = line[1:].strip(), []
        else:
            seq.append(line.strip())
    if name is not None:
        recs.append((name, "".join(seq)))
    return recs


def wrap(seq, width=60):
    if width <= 0:
        return seq + "\n"
    return "".join(seq[i:i + width] + "\n" for i in range(0, len(seq), width))


def rec(name, seq, width=60):
    return f">{name}\n" + wrap(seq, width)


def mutate(rng, seq, rate, keep=()):
    """Substitute bases at the given rate, leaving 0-based positions in keep alone."""
    out = list(seq)
    for i, c in enumerate(out):
        if i in keep or rng.random() >= rate:
            continue
        out[i] = rng.choice([b for b in "ACGT" if b != c.upper()])
    return "".join(out)


# ---- tRNA units from the public files ----------------------------------------------------
ex1 = read_fasta(f"{TS}/Demo/Example1.fa")[0][1]
ex2 = dict((n.split()[0], s) for n, s in read_fasta(f"{TS}/Demo/Example2.fa"))
mrum = [s.replace("U", "T") for _, s in read_fasta(f"{INF}/tutorial/mrum-tRNAs10.fa")]


def ex1_region(a, b, pad=10):
    """Example1 (C. elegans cosmid F22B7) bases a..b (1-based, inclusive), padded both sides."""
    lo, hi = min(a, b), max(a, b)
    return ex1[lo - 1 - pad:hi + pad]


# tRNAs of Example1 from tRNAscan-SE's Demo/Example1-tRNAs.out
LEU_INTRON = ex1_region(12619, 12738)      # Leu CAA with a 36-nt intron, + strand
SER = ex1_region(19480, 19561)             # Ser AGA, + strand
PHE = ex1_region(26367, 26439)             # Phe GAA, + strand
PHE_MINUS = ex1_region(26992, 26920)       # Phe GAA, - strand in the cosmid
PRO_MINUS = ex1_region(23765, 23694)       # Pro CGG, - strand in the cosmid
PHE_CORE = ex1[26367 - 1:26439]            # the 73-nt tRNA alone (anticodon GAA at 34-36)
SER_CORE = ex1[19480 - 1:19561]            # 82 nt
THR = ex2["MySeq1"]                        # Thr TGT at 13-85, anticodon at 46-48
ARG = ex2["MySeq2"]                        # Arg TCT 6-79
SER_INTRON = ex2["MySeq3"]                 # Ser CGA 14-114, intron 51-69
LEU = ex2["MySeq4"]                        # Leu AAG 6-88
SEC = ex2["MySeq5"]                        # SeC TCA 3-89
LYS_ISM = ex2["MySeq6"]                    # Lys CTT, isotype model says Leu (ISM)
THR_CORE = THR[12:85]


def thr_with_anticodon(ac):
    """MySeq1's Thr tRNA with its anticodon (record positions 46-48) replaced."""
    return THR[:45] + ac + THR[48:]


def flank(rng, n=150):
    return rand_dna(rng, n)


def write(outdir, name, text, mode="w", newline="\n"):
    path = os.path.join(outdir, name)
    with open(path, mode, newline=newline) as f:
        f.write(text)
    return path


# ---- the files ---------------------------------------------------------------------------
def syn_feat(outdir):
    """tRNA features: both strands, introns, SeC, isotype mismatch, a suppressor anticodon,
    close and abutting tRNAs, degraded copies (pseudogenes), tRNAs cut by the sequence ends
    (for the truncated-tRNA search), archaeal tRNAs, RNA alphabet, a record that is only the
    tRNA."""
    r = rng_for("syn_feat")
    F = lambda n=150: flank(r, n)
    recs = [
        ("feat_thr_plus", F() + THR + F()),
        ("feat_phe_minus", F() + revcomp(PHE) + F()),
        ("feat_leu_intron", F() + LEU_INTRON + F()),
        ("feat_leu_intron_minus", F() + revcomp(LEU_INTRON) + F()),
        ("feat_ser_intron_minus", F() + revcomp(SER_INTRON) + F()),
        ("feat_leu_long_intron", F() + LEU_INTRON[:60] + rand_dna(r, 60) + LEU_INTRON[60:] + F()),
        ("feat_sec", F() + SEC + F()),
        ("feat_lys_ism", F() + LYS_ISM + F()),
        ("feat_sup_cta", F() + thr_with_anticodon("CTA") + F()),
        ("feat_sup_tta", F() + thr_with_anticodon("TTA") + F()),
        ("feat_undet_nna", F() + thr_with_anticodon("TCN") + F()),
        ("feat_two_close", F() + THR + rand_dna(r, 5) + ARG + F()),
        ("feat_abut_strands", F() + PHE + revcomp(PRO_MINUS) + F()),
        ("feat_same_twice", F() + SER + rand_dna(r, 40) + SER + F()),
    ]
    keep = set(range(33, 36))  # the anticodon of the core Phe (0-based 33-35)
    for pct in (5, 8, 12, 16, 20, 25):
        core = mutate(r, PHE_CORE, pct / 100, keep)
        recs.append((f"feat_phe_mut{pct}", F() + core + F()))
    recs += [
        ("feat_trunc5_d3", SER_CORE[3:] + F()),
        ("feat_trunc5_d8", SER_CORE[8:] + F()),
        ("feat_trunc3_d3", F() + SER_CORE[:-3]),
        ("feat_trunc3_d10", F() + SER_CORE[:-10]),
        ("feat_trunc53", PHE_CORE[2:-2]),
        ("feat_trunc_minus5", revcomp(PHE_CORE[:-4]) + F()),
        ("feat_exact", THR_CORE),
        ("feat_mrum_mix", F() + mrum[0] + F(80) + revcomp(mrum[3]) + F(80) + mrum[8] + F()),
        ("feat_rna", (F() + ARG + F()).replace("T", "U")),
        ("feat_rna_lower", (F() + LEU + F()).lower().replace("t", "u")),
    ]
    write(outdir, "syn_feat.fa", "".join(rec(n, s) for n, s in recs))


def syn_soft(outdir):
    """Lowercase and soft-masked sequence (tRNAscan-SE upper-cases everything it reads)."""
    r = rng_for("syn_soft")
    t = PHE
    half = len(t) // 2
    mixed = "".join(c.lower() if (i // 7) % 2 else c for i, c in enumerate(SER))
    recs = [
        ("soft_all", (flank(r) + t + flank(r)).lower()),
        ("soft_half_trna", flank(r) + t[:half].lower() + t[half:] + flank(r)),
        ("soft_flanks", flank(r).lower() + t + flank(r).lower()),
        ("soft_mixed", flank(r) + mixed + flank(r)),
        ("soft_intron", flank(r) + LEU_INTRON.lower() + flank(r)),
    ]
    write(outdir, "syn_soft.fa", "".join(rec(n, s) for n, s in recs))


def syn_iupac(outdir):
    """N runs, IUPAC codes in flanks and in tRNAs, X, digits and spaces in sequence lines
    (tRNAscan-SE strips spaces, tabs and digits), an all-N record."""
    r = rng_for("syn_iupac")
    codes = "RYSWKMBDHVN"

    def sprinkle(s, rate):
        return "".join(r.choice(codes) if r.random() < rate else c for c in s)

    phe_iupac = PHE[:20] + "N" + PHE[21:52] + "R" + PHE[53:]
    numbered_seq = flank(r) + PHE + flank(r)
    numbered = ">iupac_numbered genbank-style lines\n"
    for i in range(0, len(numbered_seq), 60):
        chunk = numbered_seq[i:i + 60].lower()
        numbered += f"{i + 1:>9} " + " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10)) + "\n"
    recs = [
        rec("iupac_nrun", flank(r) + THR + "N" * 500 + revcomp(PHE) + "N" * 37 + flank(r)),
        rec("iupac_flanks", sprinkle(flank(r, 300), 0.1) + SER + sprinkle(flank(r, 300), 0.1)),
        rec("iupac_in_trna", flank(r) + phe_iupac + flank(r)),
        rec("iupac_x", flank(r) + "XXXXX" + ARG + "xx" + flank(r)),
        rec("iupac_lower_n", flank(r) + "n" * 120 + LEU + "nnnn" + flank(r)),
        numbered,
        rec("iupac_all_n", "N" * 300),
        rec("iupac_n_ends", "N" * 50 + THR_CORE + "N" * 50),
    ]
    write(outdir, "syn_iupac.fa", "".join(recs))


def syn_gaps(outdir):
    """Alignment gap characters in sequence lines (kept by tRNAscan-SE, passed to Infernal)."""
    r = rng_for("syn_gaps")
    gapped = PHE[:30] + "-" + PHE[30:]
    recs = [
        rec("gaps_flank", flank(r) + "---" + THR + "..." + flank(r)),
        rec("gaps_in_trna", flank(r) + gapped + flank(r)),
    ]
    write(outdir, "syn_gaps.fa", "".join(recs))


def syn_names(outdir):
    """Long and odd names and descriptions, duplicates, mitochondrial-looking names (which the
    eukaryotic high-confidence filter drops), dots in names, non-ASCII bytes."""
    r = rng_for("syn_names")
    long_name = "L" + "".join(r.choice("abcdefghijklmnopqrstuvwxyz0123456789_") for _ in range(249))
    long_desc = " ".join(rand_dna(r, 9) for _ in range(100))
    headers = [
        long_name + " a 250-character name",
        "name|with|pipes some description",
        "gi|12345|ref|NC_000001.1|  description with  double  spaces",
        "   leading_space desc after leading spaces",
        "nodesc",
        "trailspace ",
        "tabname\tdescription after a tab",
        "dup_name first copy",
        "dup_name second copy",
        "chrM nuclear-looking mito name",
        "MT",
        "chrMT",
        "M",
        "seq.with.dots.1 dots",
        "seqX.trna1 looks like a tRNA id",
        "weird:chars;=#()[]{}%+ punctuation",
        "utf8_s\u00e9q_\u00fc non-ASCII name",
        "longdesc " + long_desc,
        "desc_trailing_spaces description   ",
    ]
    units = [THR, ARG, LEU, PHE, SER, revcomp(PHE), SEC, LYS_ISM]
    out = []
    for i, h in enumerate(headers):
        out.append(f">{h}\n" + wrap(flank(r, 100) + units[i % len(units)] + flank(r, 100)))
    with open(os.path.join(outdir, "syn_names.fa"), "w", encoding="utf-8", newline="\n") as f:
        f.write("".join(out))


def syn_emptyname(outdir):
    """A record with an empty name ('>' alone) between two normal records."""
    r = rng_for("syn_emptyname")
    out = rec("before_empty", flank(r) + THR + flank(r))
    out += ">\n" + wrap(flank(r) + PHE + flank(r))
    out += rec("after_empty", flank(r) + ARG + flank(r))
    write(outdir, "syn_emptyname.fa", out)


def syn_multi(outdir):
    """Many records: very short ones (0 to 100 nt), records without tRNAs, records with one or
    two tRNAs, adjacent tiny records. syn_multi_nz.fa: the same without the records of length 0."""
    r = rng_for("syn_multi")
    lens = [0, 1, 2, 5, 10, 30, 50, 60, 61, 70, 71, 72, 73, 100]
    units = [THR, PHE, revcomp(SER), LEU_INTRON, ARG, SEC]
    out = []
    n = 0
    for i in range(48):
        if i % 4 == 1:
            u = units[(i // 4) % len(units)]
            s = flank(r, 50 + i) + u + flank(r, 30)
            if i % 8 == 5:
                s += units[(i // 4 + 1) % len(units)] + flank(r, 40)
        else:
            s = rand_dna(r, lens[i % len(lens)])
        n += 1
        out.append((f"multi_{n:02d} record {n}", s))
    out.append(("multi_exact_thr", THR_CORE))
    write(outdir, "syn_multi.fa", "".join(rec(name, s) for name, s in out))
    # without the empty records, for -O and -M: tRNAscan-SE's single-pass scan spins forever on
    # a record of length 0 (Sequence.pm read_fasta_subseq, line 378)
    write(outdir, "syn_multi_nz.fa", "".join(rec(name, s) for name, s in out if s))


def syn_crlf(outdir):
    """CRLF line ends (tRNAscan-SE strips spaces, tabs and newlines from sequence lines but not
    carriage returns)."""
    r = rng_for("syn_crlf")
    recs = [
        ("crlf_thr", flank(r) + THR + flank(r)),
        ("crlf_phe_minus desc", flank(r) + revcomp(PHE) + flank(r)),
        ("crlf_intron", flank(r) + LEU_INTRON + flank(r)),
        ("crlf_none", flank(r, 200)),
    ]
    text = "".join(rec(n, s) for n, s in recs).replace("\n", "\r\n")
    write(outdir, "syn_crlf.fa", text, newline="")


def syn_nonl(outdir):
    """No newline at the end of the file; the last line holds the end of a tRNA."""
    r = rng_for("syn_nonl")
    text = rec("nonl_first", flank(r) + ARG + flank(r))
    s = flank(r) + PHE[:-6]
    text += ">nonl_last ends inside a tRNA\n" + wrap(s).rstrip("\n")
    write(outdir, "syn_nonl.fa", text)
    s2 = flank(r) + SER + flank(r, 47)
    write(outdir, "syn_nonl2.fa", ">nonl_only\n" + wrap(s2).rstrip("\n"))


def syn_notrna(outdir):
    """Random sequence: no tRNAs."""
    r = rng_for("syn_notrna")
    write(outdir, "syn_notrna.fa", rec("random_a", rand_dna(r, 20000)) + rec("random_b", rand_dna(r, 5000)))


def syn_small(outdir):
    """Empty file; sequence without a header; a header without sequence; blank lines."""
    r = rng_for("syn_small")
    write(outdir, "syn_empty.fa", "")
    write(outdir, "syn_noheader.fa", wrap(flank(r) + THR + flank(r)))
    write(outdir, "syn_headeronly.fa", ">only_header with a description\n")
    blank = "\n\n" + rec("blank_first", flank(r) + PHE + flank(r)) + "\n\n"
    s = flank(r) + SER + flank(r)
    blank += ">blank_inside\n" + wrap(s[:120]) + "\n" + "  \t\n" + wrap(s[120:]) + "\n"
    blank += rec("blank_last", flank(r) + ARG + flank(r)) + "\n\n\n"
    write(outdir, "syn_blank.fa", blank)


def syn_wide(outdir):
    """Line widths from 1 to 200,000; tRNAs next to tRNAscan-SE's 100-kb line-index steps
    (Sequence.pm: seq_index_inc), where it seeks to read a tRNA's region back."""
    r = rng_for("syn_wide")
    out = rec("wide_w1", flank(r, 40) + THR + flank(r, 40), width=1)
    out += rec("wide_w7", flank(r) + revcomp(PHE) + flank(r), width=7)
    out += rec("wide_w1000", flank(r, 1500) + SER + flank(r, 1500), width=1000)
    s = list(rand_dna(r, 200_000))
    for pos, unit in ((50_000, THR), (99_990, PHE), (150_000, revcomp(SER))):
        s[pos:pos + len(unit)] = unit
    out += rec("wide_oneline", "".join(s), width=0)
    s = list(rand_dna(r, 320_000))
    # tRNA starts 70 nt (upstream_len) after an index step, at one, and straddling one
    for pos, unit in ((100_070, THR), (199_995, PHE), (299_960, revcomp(ARG))):
        s[pos:pos + len(unit)] = unit
    out += rec("wide_index_steps", "".join(s), width=60)
    write(outdir, "syn_wide.fa", out)


def syn_tertiary(outdir):
    """Over 40 copies of tRNA-Phe-GAA and of tRNA-Thr-TGT (variants with a few substitutions
    outside the anticodon) and a few of tRNA-Ser, so that the eukaryotic high-confidence
    filter's tertiary step (anticodons with more than 40 copies) has work to do."""
    r = rng_for("syn_tertiary")
    phe_keep = set(range(33, 36))
    thr_keep = set(range(33, 36))
    out = ""
    for name, core, keep, n, rate in (("tert_phe", PHE_CORE, phe_keep, 70, 0.07),
                                      ("tert_thr", THR_CORE, thr_keep, 55, 0.05),
                                      ("tert_ser", SER_CORE, set(range(33, 36)), 6, 0.03)):
        s = flank(r, 200)
        for i in range(n):
            u = mutate(r, core, rate * (i % 4) / 3, keep)
            s += (revcomp(u) if i % 3 == 2 else u) + flank(r, 120 + r.randrange(200))
        out += rec(name, s)
    write(outdir, "syn_tertiary.fa", out)


def place(seq, pos, unit):
    """Overwrite seq (a bytearray) at 1-based pos with unit."""
    seq[pos - 1:pos - 1 + len(unit)] = unit.encode()


def big_record(rng, length, units, width, fh, name):
    s = bytearray(rand_dna(rng, length).encode())
    for pos, unit in units:
        place(s, pos, unit)
    fh.write(f">{name}\n".encode())
    if width <= 0:
        fh.write(bytes(s) + b"\n")
    else:
        for i in range(0, len(s), width):
            fh.write(bytes(s[i:i + width]) + b"\n")


def syn_chunk(outdir):
    """Sequences longer than tRNAscan-SE's 50,000,000-nt read buffer (Sequence.pm), in
    60-column lines. The first buffer of a record ends at the end of the line that reaches
    50,000,000 nt (50,000,040 with 60-nt lines); its last 200 nt (49,999,841-50,000,040,
    1-based) are read again at the start of the next buffer. chunk_a has tRNAs before the
    overlap, across its start, across the buffer's end and after it; chunk_b one inside the
    overlap and one on the minus strand across the buffer's end."""
    r = rng_for("syn_chunk")
    L = MAX_BUF + 30_000
    end1 = -(-MAX_BUF // 60) * 60  # 50,000,040
    ov = end1 - OVERLAP + 1        # 49,999,841
    with open(os.path.join(outdir, "syn_chunk.fa"), "wb") as fh:
        big_record(r, L, [(ov - 9_841, THR), (ov - 40, PHE), (end1 - 40, SER_CORE),
                          (end1 + 9_960, ARG)], 60, fh, "chunk_a two buffers, tRNAs at the boundary")
        big_record(r, L, [(ov + 60, PHE_CORE), (end1 - 20, revcomp(THR_CORE))], 60, fh,
                   "chunk_b tRNA inside the overlap")
        fh.write(rec("chunk_small", flank(r) + LEU + flank(r)).encode())


def syn_chunk1line(outdir):
    """One sequence over 50,000,000 nt on a single line (the first read takes all of it, and
    tRNAscan-SE flags a buffer overrun with nothing left to read), then a small record."""
    r = rng_for("syn_chunk1line")
    with open(os.path.join(outdir, "syn_chunk1line.fa"), "wb") as fh:
        big_record(r, MAX_BUF + 1_000, [(MAX_BUF - 300, PHE), (MAX_BUF + 700, revcomp(SER))], 0, fh,
                   "oneline_big")
        fh.write(rec("oneline_small", flank(r) + THR + flank(r)).encode())


def syn_chunkmissed(outdir):
    """A sequence over 50,000,000 nt without tRNAs and a small one with none either, for
    --missed (which writes only the last buffer of a long sequence)."""
    r = rng_for("syn_chunkmissed")
    with open(os.path.join(outdir, "syn_chunkmissed.fa"), "wb") as fh:
        big_record(r, MAX_BUF + 700, [], 60, fh, "missed_big no tRNAs")
        fh.write(rec("missed_small none here", rand_dna(r, 500)).encode())


def confs(outdir):
    """alt.conf: the install's configuration with alternate models for -U (alt_cm: the
    eukaryotic domain model and three vertebrate mito isotype models). tweaked.conf: other
    cutoffs and flank lengths, so a port reads the values rather than assuming them.
    badmodel.conf: the eukaryotic model path points at a missing file."""
    base = open(f"{TS}/tRNAscan-SE.conf").read()
    alt = base + ("\nalt_cm_dir: {lib_dir}/models\n"
                  "alt_cm.euk: {alt_cm_dir}/TRNAinf-euk.cm\n"
                  "alt_cm.MtPhe: {alt_cm_dir}/TRNAinf-mito-vert-Phe.cm\n"
                  "alt_cm.MtSerTGA: {alt_cm_dir}/TRNAinf-mito-vert-SerTGA.cm\n"
                  "alt_cm.MtThr: {alt_cm_dir}/TRNAinf-mito-vert-Thr.cm\n")
    write(outdir, "alt.conf", alt)
    write(outdir, "badmodel.conf", base.replace("{cm_dir}/TRNAinf-euk.cm", "{cm_dir}/TRNAinf-euk-missing.cm"))
    tw = []
    for line in base.splitlines():
        for key, val in (("infernal_fp_cutoff", "12"), ("cm_cutoff", "25"), ("organelle_cm_cutoff", "12"),
                         ("upstream_len", "40"), ("downstream_len", "55"),
                         ("min_cmsearch_pseudo_filter_score", "60"), ("min_ss_score", "6"),
                         ("min_hmm_score", "12"), ("isotype_cm_cutoff.euk", "25")):
            if line.startswith(key + ":"):
                line = f"{key}: {val}"
        tw.append(line)
    write(outdir, "tweaked.conf", "\n".join(tw) + "\n")


def main():
    outdir = sys.argv[1]
    big = "--skip-big" not in sys.argv[2:]
    os.makedirs(outdir, exist_ok=True)
    for f in (syn_feat, syn_soft, syn_iupac, syn_gaps, syn_names, syn_emptyname, syn_multi, syn_crlf,
              syn_nonl, syn_notrna, syn_small, syn_wide, syn_tertiary, confs):
        f(outdir)
    if big:
        for f in (syn_chunk, syn_chunk1line, syn_chunkmissed):
            f(outdir)


if __name__ == "__main__":
    main()
