#!/usr/bin/env python3
"""Compare tRNAscan-SE runs stored by run_native.sh (one ID.tar.gz per case of cases.tsv).

  compare_native.py compare REF CAND [--kind in] [--subst OLD=NEW]... [--tsv FILE]
      A candidate (a port, or tRNAscan-SE on other engines) against the reference: run 1 of
      each case in CAND against run 1 in REF. Prints the first differing line of every
      differing file, then "N cases, M files compared, K differ". Exit 1 if anything differs
      or a case is missing.
  compare_native.py selfcheck REF [--tsv FILE]
      Run 1 against run 2 of the reference, raw and normalised: nondeterminism.
  compare_native.py manifest REF > manifest.tsv
      case, run, file, bytes, md5 of every stored file.
  compare_native.py rows [--threads N] [--kind K] [--skip-kind K]
      The cases.tsv rows to run, as an LSF array index list (1-29,34-61).

Compared, byte for byte: every file a run left in its run directory, its stdout and stderr,
and its exit status. Not compared: time (GNU time's wall seconds and peak RSS) and meta.tsv.
Missing and extra files count as differences.

Normalised before comparing (each run the same way; nothing else is changed):
  N1 host name: 'scan results (on host H)' in the -m stats file and the 'Host: H' line of the
     -l log (both from `hostname`).
  N2 dates and times of day: 'Started: DATE' and '<phase> ended: DATE' in the -m stats file
     (from `date`), 'Start Time: DATE' and 'End Time: DATE' in the -l log (Perl localtime).
  N3 run-time measurements in the -m stats file: 'Script CPU time', 'Scan CPU time', every
     '<label> CPU time: X s', 'Scan speed: X Kbp/sec|bp/sec', 'Overall scan speed: X bp/sec'.
  N4 process ids in temporary file names: tRNAscan-SE names its temp files tscan<PID>...
     (Utils.pm tempname, the configuration's $$), and the -l log and -d progress output print
     the cmsearch and cmscan command lines that read and write them.
  N5 the 'User: NAME' line of the -l log: Perl's getlogin, which depends on how the job was
     started (a login terminal or none), not on the program.
  --subst OLD=NEW (opt-in, for comparing runs made with another infernal_dir, e.g. the links
     check: the directory appears in the command lines of the -l log and -d output) replaces
     OLD by NEW in the candidate before comparing.
"""
import argparse
import hashlib
import os
import re
import sys
import tarfile

HERE = os.path.dirname(os.path.abspath(__file__))

NORM = [
    ("N1", re.compile(rb"scan results \(on host [^)\n]*\)"), b"scan results (on host H)"),
    ("N1", re.compile(rb"^Host: .*$", re.M), b"Host: H"),
    ("N2", re.compile(rb"^(Started: ).*$", re.M), rb"\1DATE"),
    ("N2", re.compile(rb"^(.* ended: ).*$", re.M), rb"\1DATE"),
    ("N2", re.compile(rb"^(Start Time: |End Time: ).*$", re.M), rb"\1DATE"),
    ("N3", re.compile(rb"^(.*CPU time:\s+)[0-9.]+( s)$", re.M), rb"\1X\2"),
    ("N3", re.compile(rb"^(\s*(?:Overall s|S)can speed:\s+)[0-9.]+", re.M), rb"\1X"),
    ("N4", re.compile(rb"tscan[0-9]+"), b"tscanPID"),
    ("N5", re.compile(rb"^User: .*$", re.M), b"User: U"),
]
SKIP = {"time"}


def read_cases(path):
    rows = []
    for i, ln in enumerate(open(path)):
        f = ln.rstrip("\n").split("\t")
        if i == 0:
            hdr = f
            continue
        f += [""] * (len(hdr) - len(f))
        rows.append(dict(zip(hdr, f)))
    return rows


def load(path):
    """{run: {name: bytes}} and meta dict from a case tarball."""
    runs, meta = {}, {}
    with tarfile.open(path) as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            name = m.name[2:] if m.name.startswith("./") else m.name
            data = tf.extractfile(m).read()
            if name == "meta.tsv":
                for ln in data.decode("utf-8", "replace").splitlines():
                    k, _, v = ln.partition("\t")
                    meta[k] = v
                continue
            run, _, rest = name.partition("/")
            if rest.startswith("files/"):
                rest = rest[6:]
            runs.setdefault(run, {})[rest] = data
    return runs, meta


def norm(b, subst=()):
    for old, new in subst:
        b = b.replace(old, new)
    for _, rx, rep in NORM:
        b = rx.sub(rep, b)
    return b


def first_diff(a, b):
    la, lb = a.split(b"\n"), b.split(b"\n")
    for i in range(max(len(la), len(lb))):
        x = la[i] if i < len(la) else None
        y = lb[i] if i < len(lb) else None
        if x != y:
            show = lambda s: "<end of file>" if s is None else s.decode("utf-8", "replace")[:200]
            return i + 1, show(x), show(y)
    return None


def timing(files):
    t = files.get("time", b"").decode("utf-8", "replace").split("\n")
    for ln in t:
        m = re.match(r"^([0-9.]+) ([0-9]+)$", ln.strip())
        if m:
            return float(m.group(1)), int(m.group(2))
    return None, None


def compare_files(fa, fb, subst=(), raw=False):
    """[(name, kind, detail)] for differing files; number of files compared."""
    names = sorted((set(fa) | set(fb)) - SKIP)
    out = []
    for n in names:
        if n not in fa:
            out.append((n, "extra", None))
        elif n not in fb:
            out.append((n, "missing", None))
        else:
            a, b = fa[n], fb[n]
            if not raw:
                a, b = norm(a), norm(b, subst)
            if a != b:
                out.append((n, "differs", first_diff(a, b)))
    return out, len(names)


def cmd_compare(a):
    subst = []
    for s in a.subst:
        old, _, new = s.partition("=")
        subst.append((old.encode(), new.encode()))
    cases = [c for c in read_cases(a.cases) if a.kind == "all" or c["kind"] == a.kind]
    tsv = open(a.tsv, "w") if a.tsv else None
    if tsv:
        tsv.write("id\tkind\tfiles\tdiffering\tref_exit\tcand_exit\tref_wall_s\tcand_wall_s\tref_rss_kb\tcand_rss_kb\tdiffering_files\n")
    ncase = nfiles = ndiff = ncdiff = nmiss = 0
    rw = cw = 0.0
    for c in cases:
        pr, pc = os.path.join(a.ref, c["id"] + ".tar.gz"), os.path.join(a.cand, c["id"] + ".tar.gz")
        if not os.path.exists(pr) or not os.path.exists(pc):
            nmiss += 1
            print(f"{c['id']}: missing {'reference' if not os.path.exists(pr) else 'candidate'} tarball")
            continue
        ref, _ = load(pr)
        cand, _ = load(pc)
        fa, fb = ref.get(f"run{a.run}", {}), cand.get("run1", {})
        diffs, n = compare_files(fa, fb, subst)
        ncase += 1
        nfiles += n
        ndiff += len(diffs)
        ncdiff += bool(diffs)
        for name, kind, d in diffs:
            if kind == "differs":
                ln, x, y = d
                print(f"{c['id']}/{name}: line {ln}\n  ref:  {x}\n  cand: {y}")
            else:
                print(f"{c['id']}/{name}: {kind} in candidate")
        (tr, rr), (tc, rc) = timing(fa), timing(fb)
        rw += tr or 0
        cw += tc or 0
        if tsv:
            tsv.write("\t".join(map(str, [c["id"], c["kind"], n, len(diffs), fa.get("exit", b"").strip().decode(),
                                          fb.get("exit", b"").strip().decode(), tr, tc, rr, rc,
                                          ",".join(d[0] for d in diffs) or "-"])) + "\n")
    print(f"{ncase} cases, {nfiles} files compared, {ndiff} differ ({ncdiff} cases with differences"
          + (f"; {nmiss} cases missing" if nmiss else "") + f"); wall s: reference {rw:.1f}, candidate {cw:.1f}")
    return 1 if ndiff or nmiss else 0


def cmd_selfcheck(a):
    tsv = open(a.tsv, "w") if a.tsv else None
    if tsv:
        tsv.write("id\tkind\tfiles\traw_differing\tnorm_differing\texit1\texit2\twall1_s\twall2_s\trss1_kb\trss2_kb\tnorm_differing_files\n")
    ncase = nfiles = nraw = nnorm = 0
    for c in read_cases(a.cases):
        p = os.path.join(a.ref, c["id"] + ".tar.gz")
        if not os.path.exists(p):
            print(f"{c['id']}: missing tarball")
            continue
        runs, _ = load(p)
        f1, f2 = runs.get("run1", {}), runs.get("run2", {})
        if not f2:
            print(f"{c['id']}: no second run")
            continue
        raw, n = compare_files(f1, f2, raw=True)
        nd, _ = compare_files(f1, f2)
        ncase += 1
        nfiles += n
        nraw += len(raw)
        nnorm += len(nd)
        for name, kind, d in nd:
            print(f"{c['id']}/{name}: {kind}" + (f" line {d[0]}\n  run1: {d[1]}\n  run2: {d[2]}" if d else ""))
        (t1, r1), (t2, r2) = timing(f1), timing(f2)
        if tsv:
            tsv.write("\t".join(map(str, [c["id"], c["kind"], n, len(raw), len(nd), f1.get("exit", b"").strip().decode(),
                                          f2.get("exit", b"").strip().decode(), t1, t2, r1, r2,
                                          ",".join(d[0] for d in nd) or "-"])) + "\n")
    print(f"{ncase} cases, {nfiles} files compared run 1 against run 2: {nraw} differ raw, {nnorm} after normalisation")
    return 1 if nnorm else 0


def cmd_manifest(a):
    print("case\trun\tfile\tbytes\tmd5")
    for c in read_cases(a.cases):
        p = os.path.join(a.ref, c["id"] + ".tar.gz")
        if not os.path.exists(p):
            continue
        runs, _ = load(p)
        for run in sorted(runs):
            for name in sorted(runs[run]):
                d = runs[run][name]
                print(f"{c['id']}\t{run}\t{name}\t{len(d)}\t{hashlib.md5(d).hexdigest()}")
    return 0


def cmd_rows(a):
    idx = [i + 1 for i, c in enumerate(read_cases(a.cases))
           if (a.threads is None or c["threads"] == str(a.threads))
           and (a.kind is None or c["kind"] == a.kind) and c["kind"] not in a.skip_kind]
    spans, start = [], None
    for k, i in enumerate(idx):
        if start is None:
            start = i
        if k + 1 == len(idx) or idx[k + 1] != i + 1:
            spans.append(f"{start}-{i}" if i > start else str(i))
            start = None
    print(",".join(spans))
    return 0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cases", default=os.path.join(HERE, "cases.tsv"))
    sp = p.add_subparsers(dest="cmd", required=True)
    c = sp.add_parser("compare")
    c.add_argument("ref")
    c.add_argument("cand")
    c.add_argument("--kind", default="in", help="cases of this kind (in, install, refuse) or all")
    c.add_argument("--run", default=1, type=int, help="reference run to compare with (default 1)")
    c.add_argument("--subst", action="append", default=[], metavar="OLD=NEW")
    c.add_argument("--tsv")
    s = sp.add_parser("selfcheck")
    s.add_argument("ref")
    s.add_argument("--tsv")
    m = sp.add_parser("manifest")
    m.add_argument("ref")
    r = sp.add_parser("rows")
    r.add_argument("--threads", type=int)
    r.add_argument("--kind")
    r.add_argument("--skip-kind", action="append", default=[])
    a = p.parse_args()
    sys.exit({"compare": cmd_compare, "selfcheck": cmd_selfcheck, "manifest": cmd_manifest, "rows": cmd_rows}[a.cmd](a))


if __name__ == "__main__":
    main()
