#!/usr/bin/env python3
"""Mutation checks for the CM alignment and report: apply one change at a time, build, run
tests/cm_ref.rs (release), record caught/survived, restore the file. Run from the repo root:

    python3 dev/cm_mutate.py [NAME ...]     # all mutants, or the named ones

It rebuilds the release target for each mutant and puts the file back afterwards (also on
failure); results and what the survivors were checked against are in dev/README.md."""
import os, subprocess, sys

MUTANTS = [
    ("dpsmall B-state k range", "src/cm/dpsmall.rs",
     "let kmax = if dmaxz < d - dminy { dmaxz } else { d - dminy };",
     "let kmax = if dmaxz < d - dminy { dmaxz } else { d - dminy - 1 };"),
    ("dpsmall vinside EL length", "src/cm/dpsmall.rs",
     "let e = endsc + self.el(((jp + j1) - (ip + i0) + 1) - delta);",
     "let e = endsc + self.el((jp + j1) - (ip + i0) + 1);"),
    ("dpsmall outside EL from MP", "src/cm/dpsmall.rs",
     "cur[g.ix(j + 1, d + 2)] + endsc + self.el(d) + e",
     "cur[g.ix(j + 1, d + 2)] + endsc + self.el(d + 1) + e"),
    ("dpsmall v_splitter EL scan order", "src/cm/dpsmall.rs",
     "            for ip in 0..=(i1 - i0) {\n                for jp in 0..=(j0 - j1) {\n                    let sc = el[g.ix(jp, ip)];",
     "            for jp in 0..=(j0 - j1) {\n                for ip in 0..=(i1 - i0) {\n                    let sc = el[g.ix(jp, ip)];"),
    ("dpsmall generic EL nonbanded descending", "src/cm/dpsmall.rs",
     "for d in (0..=jp).rev() {\n                        consider(d, &mut best_sc);",
     "for d in 0..=jp {\n                        consider(d, &mut best_sc);"),
    ("dpsmall inside local begin into root", "src/cm/dpsmall.rs",
     "if allow_begin && v == 0 && bsc > cur[top] {\n                cur[top] = bsc;\n                if want_shadow {\n                    ysh[top]",
     "if allow_begin && v == 0 && bsc > cur[top] + 1.0 {\n                cur[top] = bsc;\n                if want_shadow {\n                    ysh[top]"),
    ("display mline +", "src/cm/display.rs",
     "} else if favg(symi, &c.esc[v][..4]) > 0.0 {",
     "} else if favg(symi, &c.esc[v][..4]) >= 0.0 {"),
    ("display NC v", "src/cm/display.rs",
     "if tmpsc < 0.0 && !bp_is_canonical(lseq, rseq) {",
     "if tmpsc < 0.0 {"),
    ("display BEGR stale y", "src/cm/display.rs",
     "                let left = cm.ndidx[cm.cfirst[y] as usize];",
     "                let left = cm.ndidx[cm.cfirst[cm.nodemap[cm.ndidx[cm.plast[v] as usize]]] as usize];"),
    ("report descw", "src/cm/report.rs",
     "32i64.max(lay.textw as i64 - namew as i64 - 2 * posw as i64 - 31)",
     "32i64.max(lay.textw as i64 - namew as i64 - 2 * posw as i64 - 30)"),
    ("report residues searched", "src/cm/search.rs",
     "let nres_searched = nres * (o.top as u64 + o.bottom as u64);",
     "let nres_searched = nres * 2;"),
]

env = dict(os.environ, CARGO_TARGET_DIR=os.path.abspath("target"))
only = set(sys.argv[1:])
for name, path, old, new in MUTANTS:
    if only and name not in only:
        continue
    src = open(path).read()
    if src.count(old) != 1:
        print(f"{name}\tNOT APPLIED ({src.count(old)} matches)", flush=True)
        continue
    try:
        open(path, "w").write(src.replace(old, new))
        b = subprocess.run(["cargo", "build", "--release", "--tests", "-q"], env=env,
                           capture_output=True, text=True)
        if b.returncode != 0:
            print(f"{name}\tBUILD FAILED\t{b.stderr[-300:]!r}", flush=True)
            continue
        t = subprocess.run(["cargo", "test", "--release", "-q", "--test", "cm_ref"], env=env,
                           capture_output=True, text=True)
        failed = [l.split()[1] for l in t.stdout.splitlines() if l.startswith("test ") and l.endswith("FAILED")]
        verdict = "caught" if t.returncode != 0 else "SURVIVED"
        print(f"{name}\t{verdict}\t{','.join(failed)}", flush=True)
    finally:
        open(path, "w").write(src)
