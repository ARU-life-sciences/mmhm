//! cmsearch on targets longer than its 100,000-residue windows. As Infernal, mmhm reads a target
//! file twice: once to count its residues (the search space, which sets the filters and the
//! E-values), then a segment of windows at a time while the segments before it are searched, so
//! the file is never held whole (a target from stdin is). The goldens are Infernal 1.1.5's
//! (`dev/ref/cm_window_golden.sh` makes `tests/data/ref/cmsearch_windows.txt`), on
//! `windows.fa.gz` (`dev/ref/make_window_targets.py`): a sequence of four windows of tRNA5 with
//! tRNAs on both strands across and beside the windows' boundaries (whole in the window before,
//! in the one after, in both, in neither) and cut by both ends of the sequence; sequences of
//! exactly one window and of one window and one residue, with tRNAs cut by their ends; two
//! windows of snR75, whose windows overlap by 177; short and empty sequences between them.
//!
//! Each case runs as its golden was made (`--cpu 1`, the gzipped file), then on 4 threads a
//! window a segment, on 3 threads two windows a segment from a plain copy, from stdin (held
//! whole), and held whole from the file (`MMHM_CMSEARCH_STREAM=never`). Those runs differ from
//! the golden only in the header's thread count and target file, left out of their comparison.

use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::OnceLock;

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

const CASES: [&str; 10] = [
    "local",
    "glocal",
    "glocal_notrunc_top",
    "trnascan_mid",
    "anytrunc_bottom",
    "hmmonly",
    "snr75_hmm_anytrunc",
    "search_space",
    "snr75_hmm",
    "snr75_cm",
];

/// A case of the golden file: its model and options, Infernal's report and table.
struct Golden {
    model: String,
    opts: String,
    report: String,
    table: String,
}

fn goldens() -> Vec<(String, Golden)> {
    let all = std::fs::read_to_string(data().join("ref/cmsearch_windows.txt")).unwrap();
    let mut out: Vec<(String, Golden)> = Vec::new();
    let mut in_table = false;
    for l in all.lines() {
        if let Some(head) = l.strip_prefix("== ") {
            let mut f = head.splitn(3, ' ');
            let (name, model, opts) = (f.next().unwrap(), f.next().unwrap(), f.next().unwrap());
            out.push((
                name.to_string(),
                Golden {
                    model: model.to_string(),
                    opts: opts.to_string(),
                    report: String::new(),
                    table: String::new(),
                },
            ));
            in_table = false;
        } else if l == "@@ tblout" {
            in_table = true;
        } else {
            let g = &mut out.last_mut().unwrap().1;
            let s = if in_table {
                &mut g.table
            } else {
                &mut g.report
            };
            s.push_str(l);
            s.push('\n');
        }
    }
    out
}

fn golden(name: &str) -> Golden {
    goldens()
        .into_iter()
        .find(|(n, _)| n == name)
        .unwrap_or_else(|| panic!("no case {name} in cmsearch_windows.txt"))
        .1
}

/// The report as the golden keeps it: without lines 2-4 (version, copyright, licence; mmhm
/// names itself), the CPU time and the table's path.
fn report_body(t: &str) -> String {
    t.lines()
        .enumerate()
        .filter(|&(i, l)| {
            !(1..=3).contains(&i)
                && !l.starts_with("# CPU time:")
                && !l.starts_with("# tabular output of hits:")
        })
        .map(|(_, l)| format!("{l}\n"))
        .collect()
}

/// For the runs not made as the golden was: the report without the thread count and the
/// target's name.
fn loosen(t: &str) -> String {
    t.lines()
        .filter(|l| {
            !l.starts_with("# number of worker threads:")
                && !l.starts_with("# target sequence database:")
        })
        .map(|l| format!("{l}\n"))
        .collect()
}

/// The table without its trailer (the run's options, directory and date).
fn table_body(t: &str) -> String {
    t.lines()
        .filter(|l| !l.starts_with("# ") && *l != "#" && !l.starts_with("#mm "))
        .map(|l| format!("{l}\n"))
        .collect()
}

fn tmp() -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("cm_windows");
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// windows.fa.gz decompressed, once for all the tests.
fn plain() -> &'static Path {
    static PLAIN: OnceLock<PathBuf> = OnceLock::new();
    PLAIN.get_or_init(|| {
        let mut text = Vec::new();
        mmhm::seqfile::open_input(data().join("cm/windows.fa.gz").to_str().unwrap(), 1)
            .unwrap()
            .read_to_end(&mut text)
            .unwrap();
        let p = tmp().join("windows.fa");
        std::fs::write(&p, text).unwrap();
        p
    })
}

/// How a case is run.
struct Run {
    what: &'static str,
    cpu: usize,
    target: Target,
    env: &'static [(&'static str, &'static str)],
}

enum Target {
    Gz,
    Plain,
    Stdin,
}

const RUNS: [Run; 5] = [
    Run {
        what: "as the golden was made",
        cpu: 1,
        target: Target::Gz,
        env: &[],
    },
    Run {
        what: "4 threads, a window a segment",
        cpu: 4,
        target: Target::Gz,
        env: &[("MMHM_CMSEARCH_SEGMENT", "1")],
    },
    Run {
        what: "3 threads, two windows a segment, plain file",
        cpu: 3,
        target: Target::Plain,
        env: &[("MMHM_CMSEARCH_SEGMENT", "2")],
    },
    Run {
        what: "2 threads, stdin",
        cpu: 2,
        target: Target::Stdin,
        env: &[],
    },
    Run {
        what: "4 threads, held whole",
        cpu: 4,
        target: Target::Gz,
        env: &[("MMHM_CMSEARCH_STREAM", "never")],
    },
];

fn check(name: &str) {
    let g = golden(name);
    let cm = data().join("cm");
    for (k, run) in RUNS.iter().enumerate() {
        let tbl = tmp().join(format!("{name}.{k}.tbl"));
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_mmhm"));
        // in tests/data/cm with these arguments, as the golden was made, so the header names
        // the same files
        cmd.current_dir(&cm)
            .arg("cmsearch")
            .args(["--cpu", &run.cpu.to_string()])
            .arg("--tblout")
            .arg(&tbl)
            .args(g.opts.split(' '))
            .arg(&g.model)
            .env("MM_NO_PROVENANCE", "1")
            .envs(run.env.iter().copied());
        match run.target {
            Target::Gz => cmd.arg("windows.fa.gz"),
            Target::Plain => cmd.arg(plain()),
            Target::Stdin => cmd
                .arg("-")
                .stdin(std::fs::File::open(cm.join("windows.fa.gz")).unwrap()),
        };
        let out = cmd.stderr(Stdio::piped()).output().unwrap();
        assert!(
            out.status.success(),
            "{name} ({}): {}",
            run.what,
            String::from_utf8_lossy(&out.stderr)
        );
        let got = report_body(&String::from_utf8(out.stdout).unwrap());
        let (got, want) = if k == 0 {
            (got, g.report.clone())
        } else {
            (loosen(&got), loosen(&g.report))
        };
        if got != want {
            let line = got
                .lines()
                .zip(want.lines())
                .position(|(a, b)| a != b)
                .unwrap_or(got.lines().count().min(want.lines().count()));
            panic!(
                "cmsearch {} {} ({}): report differs from Infernal's at line {}:\n  mmhm:     {:?}\n  Infernal: {:?}",
                g.opts,
                g.model,
                run.what,
                line + 1,
                got.lines().nth(line),
                want.lines().nth(line)
            );
        }
        let table = table_body(&std::fs::read_to_string(&tbl).unwrap());
        assert_eq!(
            table, g.table,
            "cmsearch {} {} ({}): table differs",
            g.opts, g.model, run.what
        );
        std::fs::remove_file(&tbl).unwrap();
    }
}

#[test]
fn every_golden_case_has_a_test() {
    let names: Vec<String> = goldens().into_iter().map(|(n, _)| n).collect();
    assert_eq!(names, CASES);
}

/// Local, the default: hits on both strands across and beside the windows' boundaries, and
/// the truncated passes' hits cut by the ends of the sequences (5' at the start of the long
/// one, 3' at the end of the one of exactly one window, both in that of a window and one).
#[test]
fn local_hits_across_boundaries_and_cut_by_the_ends() {
    check("local");
}

#[test]
fn glocal_hits_across_boundaries_and_cut_by_the_ends() {
    check("glocal");
}

#[test]
fn glocal_no_truncated_hits_top_strand() {
    check("glocal_notrunc_top");
}

/// tRNAscan-SE's second pass (`-g --mid --notrunc`).
#[test]
fn trnascan_mid_across_boundaries() {
    check("trnascan_mid");
}

/// Pass 5 too (hits truncated anywhere), bottom strand.
#[test]
fn anytrunc_bottom_strand() {
    check("anytrunc_bottom");
}

#[test]
fn hmm_only_across_boundaries() {
    check("hmmonly");
}

/// snR75 (no base pairs) searched with its filter HMM alone, with `--anytrunc`, whose
/// statistics take the windows' context off pass 5's residues.
#[test]
fn hmm_only_anytrunc_takes_the_windows_context_off() {
    check("snr75_hmm_anytrunc");
}

/// `-Z`: the search space given, not counted (the target is read twice all the same).
#[test]
fn given_search_space() {
    check("search_space");
}

/// snR75's windows overlap by 177 residues: a hit whole in the second window only.
#[test]
fn snr75_hmm_only_wide_overlap() {
    check("snr75_hmm");
}

#[test]
fn snr75_cm_wide_overlap() {
    check("snr75_cm");
}

/// A target that can't be read is an error before any output, as in Infernal, which reads the
/// whole file first (`dbsize_and_seq_lengths()`): here a bad residue after the hits.
#[test]
fn a_bad_target_is_refused_before_any_search() {
    let mut text = std::fs::read(plain()).unwrap();
    text.extend_from_slice(b">bad\nACGU\nAC!GU\n");
    let bad = tmp().join("bad.fa");
    std::fs::write(&bad, text).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mmhm"))
        .args(["cmsearch", "--cpu", "2"])
        .arg(data().join("cm/tRNA5.c.cm"))
        .arg(&bad)
        .env("MM_NO_PROVENANCE", "1")
        .output()
        .unwrap();
    assert!(!out.status.success());
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(!stdout.contains("Hit scores"), "{stdout}");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("bad.fa"), "{err}");
}
