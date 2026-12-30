#!/usr/bin/env python3
"""Mutation check of mmhm-trnascan's tests: each mutant must make `cargo test -p mmhm-trnascan` fail.

  mutants.py WORKSPACE_COPY [ID...]

WORKSPACE_COPY is a copy of the mmhm workspace (not the working tree: the mutants are written
into it, one at a time, and undone). Run it as an LSF job with MMHM_TRNASCAN_INSTALL set, so the
golden tests run, and CARGO_TARGET_DIR pointing at a target dir of its own. Prints one line a
mutant: caught (tests failed, with the failing tests) or SURVIVED.
"""
import os
import re
import subprocess
import sys

# (id, file under trnascan/src, old text, new text, what it breaks)
MUTANTS = [
    ("M01", "stats.rs", "let mut vivified = !intron_ac_ar.is_empty();", "let mut vivified = false;",
     "stats '|' line only with introns (TP-11 in the review notes)"),
    ("M02", "stats.rs", "            vivified = true;\n", "",
     "same, the other half"),
    ("M03", "perl.rs", 'ENOTTY => "Inappropriate ioctl for device",', 'ENOTTY => "",',
     "Perl's $! after an open"),
    ("M04", "run.rs", "self.seq_file.set_key(&k, s);", "let _ = (k, s);",
     "--match/--search ignored"),
    ("M05", "opts.rs", "self.deferred_outputs = Some(Vec::new());", "",
     "legacy runs create their output files"),
    ("M06", "search.rs", "if let Some(m) = easel_fasta_error(fasta) {\n            // cm_Fail",
     "if let Some(m) = None::<B> {\n            // cm_Fail", "no Infernal parse-failure message"),
    ("M07", "perl.rs", "let mut p2 = if len < 0 { n + len } else { p1 + len };",
     "let mut p2 = if len < 0 { n + len + 1 } else { p1 + len };", "substr with a negative length"),
    ("M08", "perl.rs", "    if p2 < 0 {\n        if p1 < 0 {\n            return &[];\n        }\n        p2 = 0;",
     "    if p2 < 0 {\n        p2 = 0;", "substr with both ends before the start"),
    ("M09", "modes.rs", "                if j % 2 == 0 {\n                    j = -j;",
     "                if j % 2 == 1 {\n                    j = -j;", "mito anticodon search order"),
    ("M10", "search.rs", "let pairs: Vec<(usize, usize)> = (0..seqs.len()).flat_map(|q| (0..models.len()).map(move |m| (q, m))).collect();",
     "let mut pairs: Vec<(usize, usize)> = (0..seqs.len()).flat_map(|q| (0..models.len()).map(move |m| (q, m))).collect();\n        if pairs.len() > 2 { pairs.swap(0, 1); }",
     "cmscan results out of order"),
    ("M11", "fpresult.rs", "crate::perl::errno_eof(&mut self.eof);", "",
     "end of the first-pass file leaves $! alone"),
    ("M12", "seq.rs", "if !(c.is_ascii_alphanumeric() || c == b'_') {", "if !(c.is_ascii_alphanumeric() || c == b'_' || c == b'.') {",
     "'.' not escaped in name keys"),
]


def run_tests(ws):
    p = subprocess.run(["cargo", "test", "--offline", "--release", "-p", "mmhm-trnascan", "--no-fail-fast"],
                       cwd=ws, capture_output=True, text=True)
    out = p.stdout + p.stderr
    failed = sorted(set(re.findall(r"^test (\S+) \.\.\. FAILED", out, re.M)))
    if p.returncode != 0 and not failed:
        failed = ["(build failed)"] if "error[" in out or "error:" in out else ["(exit %d)" % p.returncode]
    return p.returncode, failed


def main():
    ws, ids = sys.argv[1], set(sys.argv[2:])
    rc, failed = run_tests(ws)
    print(f"baseline: exit {rc} {' '.join(failed)}", flush=True)
    if rc != 0:
        sys.exit("baseline fails; not mutating")
    caught = survived = 0
    for mid, f, old, new, what in MUTANTS:
        if ids and mid not in ids:
            continue
        path = os.path.join(ws, "trnascan", "src", f)
        src = open(path).read()
        if src.count(old) != 1:
            print(f"{mid}: text not found once in {f} ({src.count(old)}x); skipped", flush=True)
            continue
        open(path, "w").write(src.replace(old, new))
        try:
            rc, failed = run_tests(ws)
        finally:
            open(path, "w").write(src)
        if rc != 0:
            caught += 1
            print(f"{mid} caught   {what}: {' '.join(failed)}", flush=True)
        else:
            survived += 1
            print(f"{mid} SURVIVED {what}", flush=True)
    print(f"{caught} caught, {survived} survived")


if __name__ == "__main__":
    main()
