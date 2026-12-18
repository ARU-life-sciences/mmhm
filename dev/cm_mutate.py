#!/usr/bin/env python3
"""Mutation checks for the CM alignment and report: apply one change at a time, build, run
tests/cm_ref.rs (release; a mutant can name another test file, as the cmscan ones do), record
caught/survived, restore the file. Run from the repo root:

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
     "let nres_std = nres * (o.top as u64 + o.bottom as u64);",
     "let nres_std = nres * 2;"),
    # truncated hits (December 2026)
    ("trunc Rgm entry 1/(M+1)", "src/cm/trunc.rs",
     "let entry = to_f32(log(1.0 / gm.m as i32 as f64));",
     "let entry = to_f32(log(1.0 / (gm.m as i32 + 1) as f64));"),
    ("trunc length model L+2", "src/cm/trunc.rs",
     "let pmove = ftz((1.0 + nj) / ((l as i32 as f32 + 1.0) + nj));",
     "let pmove = ftz((1.0 + nj) / ((l as i32 as f32 + 2.0) + nj));"),
    ("pipeline 5'&3' pass n < maxW", "src/cm/search.rs",
     "_ => tr && have5term && have3term && n <= max_w,",
     "_ => tr && have5term && have3term && n < max_w,"),
    ("pipeline re-searched residues n", "src/cm/search.rs",
     "out.nres_re += max_w.min(n) as u64;",
     "out.nres_re += n as u64;"),
    ("pipeline no skip after empty std pass", "src/cm/search.rs",
     "if p != pass::STD_ANY && nwin_pass_std_any == Some(0) {",
     "if p != pass::STD_ANY && nwin_pass_std_any == Some(usize::MAX) {"),
    ("pipeline 3' offset +1", "src/cm/search.rs",
     "(&w[n - max_w..], (n - max_w) as i64)",
     "(&w[n - max_w..], (n - max_w + 1) as i64)"),
    ("pipeline rc ends not swapped", "src/cm/search.rs",
     "if in_rc { (last, first) } else { (first, last) };",
     "if in_rc { (first, last) } else { (first, last) };"),
    ("pipeline sort pass ascending", "src/cm/search.rs",
     ".then(y.pass.cmp(&x.pass))",
     ".then(x.pass.cmp(&y.pass))"),
    ("envdef no final-residue window check", "src/cm/p7filter.rs",
     "if enforces_first_res(p) && s != 1 || enforces_final_res(p) && e != n {",
     "if enforces_first_res(p) && s != 1 {"),
    ("envdef gfwd bias with filter score", "src/cm/p7filter.rs",
     "Some(safe) => surv(bits(safe, nullsc)),",
     "Some(safe) => surv(bits(safe, fs)),"),
    ("envdef standard stats in trunc passes", "src/cm/p7filter.rs",
     "let local_stats = pidx != pass::STD_ANY;",
     "let local_stats = pidx == pass::P5_AND_3P_ANY;"),
    ("display 5' span guess off", "src/cm/display.rs",
     "if tri.pass == pass::P5_ONLY_FORCE && tri.have_i0 {",
     "if tri.pass == pass::P5_ONLY_FORCE && tri.have_i0 && tri.have_j0 {"),
    ("display have_j0 off", "src/cm/search.rs",
     "have_j0: h.stop == sq.len() as i64,",
     "have_j0: h.stop == sq.len() as i64 - 1,"),
    ("report trunc residues left out", "src/cm/report.rs",
     "g(frac(s.pos_output + s.pos_output_trunc), 0, 4),",
     "g(frac(s.pos_output), 0, 4),"),
    ("report 5'&3' hits not truncated", "src/cmsearch_cmd.rs",
     "if h.pass != 1 {",
     "if h.pass == 2 || h.pass == 3 {"),
    ("scan glocal L mode any lpos", "src/cm/scan_trhb.rs",
     "trmode::L => stop == j0 && lpos == 1,",
     "trmode::L => stop == j0,"),
    ("scan local R mode anywhere", "src/cm/scan_trhb.rs",
     "trmode::R => start == i0,\n            _ => false,\n        }\n    } else {",
     "trmode::R => true,\n            _ => false,\n        }\n    } else {"),
    ("align TrCYK fallback at 1x", "src/cm/align_trhb.rs",
     "let mx2 = 2.0 * mxsize;",
     "let mx2 = 1.0 * mxsize;"),
    # cmscan's truncated hits (tests/cmscan_ref.rs)
    ("cmscan trunc off", "src/cmscan_cmd.rs",
     "trunc: strategy.hmm() && !self.notrunc,",
     "trunc: false,", "cmscan_ref"),
    ("cmscan E-value sort pass key", "src/cm/cmscan.rs",
     "            .then(x.start.cmp(&y.start))\n            .then(y.pass.cmp(&x.pass))\n",
     "            .then(x.start.cmp(&y.start))\n", "cmscan_ref"),
    ("cmscan fmt 1/3 pass column", "src/cm/cmscan.rs",
     "        trunc_of(sh),\n        h.pass,",
     "        trunc_of(sh),\n        1,", "cmscan_ref"),
    ("cmscan fmt 2 trunc column", "src/cm/cmscan.rs",
     "            trunc_of(sh),\n            h.pass,",
     "            \"no\",\n            h.pass,", "cmscan_ref"),
    ("cmscan stats residues searched", "src/cm/cmscan.rs",
     "((nres - t.nres_researched) / t.nmodels as u64)",
     "(nres / t.nmodels as u64)", "cmscan_ref"),
    ("cmscan stats re-searched count", "src/cm/cmscan.rs",
     "        t.trunc as i64,",
     "        1,", "cmscan_ref"),
    ("cmscan stats truncated residues twice", "src/cm/cmscan.rs",
     "g(frac(t.pos_output + t.pos_output_trunc), 0, 4)",
     "g(frac(t.pos_output), 0, 4)", "cmscan_ref"),
    ("cmscan truncated hit tally", "src/cm/cmscan.rs",
     "if h.hit.pass != STD_ANY {",
     "if h.hit.pass == STD_ANY {", "cmscan_ref"),
]

env = dict(os.environ, CARGO_TARGET_DIR=os.environ.get("CARGO_TARGET_DIR", os.path.abspath("target")))
only = set(sys.argv[1:])
for name, path, old, new, *test in MUTANTS:
    test = test[0] if test else "cm_ref"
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
        t = subprocess.run(["cargo", "test", "--release", "-q", "--test", test], env=env,
                           capture_output=True, text=True)
        failed = [l.split()[1] for l in t.stdout.splitlines() if l.startswith("test ") and l.endswith("FAILED")]
        verdict = "caught" if t.returncode != 0 else "SURVIVED"
        print(f"{name}\t{verdict}\t{','.join(failed)}", flush=True)
    finally:
        open(path, "w").write(src)
