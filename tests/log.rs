//! The run log on stderr (mm-io's `mmio::log`): the start line, steps and summary by default;
//! `-q` and `MM_LOG`; `-v` and `-vv`; `--log FILE`; the summary and error of a failed run; and
//! the same tables at every level.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

fn tmpdir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// The binary in tests/data, with none of the caller's logging or provenance settings.
fn mmhm(env: &[(&str, &str)], args: &[&str]) -> Output {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmhm"));
    c.current_dir(data());
    for k in [
        "MM_LOG",
        "MM_PROGRESS",
        "MM_PROGRESS_EVERY",
        "MM_NO_PROVENANCE",
        "MMHM_MATRIX_SETS",
        "MMHM_SCAN_SETS",
    ] {
        c.env_remove(k);
    }
    c.envs(env.iter().copied()).args(args).output().unwrap()
}

fn stderr(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

/// A table without the lines that name the command line, directory or date.
fn table(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| {
            !(l.starts_with("#mm ")
                || l.starts_with("# Option settings:")
                || l.starts_with("# Current dir:")
                || l.starts_with("# Date:"))
        })
        .map(String::from)
        .collect()
}

#[test]
fn nhmmer_logs_at_every_level_with_the_same_table() {
    let w = tmpdir("log_levels");
    let tbl = w.join("t.tbl");
    let tbl_s = tbl.to_str().unwrap();
    let log = w.join("run.log");
    let log_s = log.to_str().unwrap();
    let search = |env: &[(&str, &str)], flags: &[&str]| -> (String, Vec<String>) {
        let mut args = vec!["nhmmer", "--cpu", "2"];
        args.extend(flags);
        args.extend([
            "--tblout",
            tbl_s,
            "-o",
            "/dev/null",
            "models/MADE1.hmm",
            "seqs/dna_target.fa",
        ]);
        let o = mmhm(env, &args);
        assert!(o.status.success(), "{flags:?}: {}", stderr(&o));
        (stderr(&o), table(&tbl))
    };

    // the default: the start line, the steps, the summary
    let (err, want) = search(&[], &[]);
    let rows = want.iter().filter(|l| !l.starts_with('#')).count();
    assert!(rows > 0, "no hits: the test would show nothing");
    let lines: Vec<&str> = err.lines().collect();
    let start = format!("mmhm {} nhmmer · started ", env!("CARGO_PKG_VERSION"));
    assert!(lines[0].starts_with(&start), "{err}");
    assert!(
        lines[0].contains("2 threads") && lines[0].contains("seqs/dna_target.fa ("),
        "{err}"
    );
    assert!(
        lines
            .contains(&"mmhm [0:00:00] searching the sequences in seqs/dna_target.fa with 1 model"),
        "{err}"
    );
    // the hits reported are the table's rows
    let reported = format!("searched with 1 model: {rows} hits reported");
    assert!(lines.iter().any(|l| l.ends_with(&reported)), "{err}");
    assert!(lines.last().unwrap().starts_with("mmhm done in "), "{err}");
    assert!(
        !err.contains("a pass over the target"),
        "details at -v only: {err}"
    );

    // quiet: nothing on success, from the flag or MM_LOG
    let (err, got) = search(&[], &["-q"]);
    assert_eq!(err, "", "-q");
    assert_eq!(got, want, "-q");
    let (err, got) = search(&[("MM_LOG", "quiet")], &[]);
    assert_eq!(err, "", "MM_LOG=quiet");
    assert_eq!(got, want, "MM_LOG=quiet");

    // -v adds details and wins over MM_LOG; -vv adds debug lines
    let (err, got) = search(&[("MM_LOG", "quiet")], &["-v"]);
    assert!(
        err.contains("up to 8 models a pass over the target"),
        "{err}"
    );
    assert!(
        !err.contains("log: stderr"),
        "debug lines at -vv only: {err}"
    );
    assert_eq!(got, want, "-v");
    let (err, got) = search(&[], &["-vv"]);
    assert!(err.contains("log: stderr is a file or pipe"), "{err}");
    assert_eq!(got, want, "-vv");

    // --log FILE: the provenance record, then every line at the debug level, whatever stderr
    // shows; without the record under --no-provenance
    let (err, got) = search(&[], &["-q", "--log", log_s]);
    assert_eq!(err, "", "-q --log");
    assert_eq!(got, want, "--log");
    let text = std::fs::read_to_string(&log).unwrap();
    assert!(text.starts_with("#mm {\"tool\":\"mmhm\""), "{text}");
    assert!(text.contains(&reported), "{text}");
    assert!(
        text.contains("up to 8 models a pass over the target"),
        "{text}"
    );
    let (_, got) = search(&[], &["-q", "--no-provenance", "--log", log_s]);
    assert_eq!(got, want, "--no-provenance --log");
    let text = std::fs::read_to_string(&log).unwrap();
    assert!(!text.starts_with("#mm"), "{text}");
    assert!(text.contains(&reported), "{text}");
    let _ = std::fs::remove_dir_all(&w);
}

/// A failed run: the summary (`mmhm failed after ...`) and the error at the normal and verbose
/// levels; quiet (`-q`, `MM_LOG=quiet`) leaves the error line alone, as Infernal's and HMMER's
/// programs print it (and tRNAscan-SE passes mmhm's stderr on through its links). With
/// `--log FILE` a quiet run still ends with the summary, on stderr and in the file.
#[test]
fn a_failed_run_says_so_and_quiet_leaves_the_error_alone() {
    let missing = ["-o", "/dev/null", "models/MADE1.hmm", "nothere.fa"];
    let error = "mmhm: error: nothere.fa: No such file";
    for (env, flags) in [
        (&[][..], &[][..]),
        (&[], &["-v"]),
        (&[("MM_LOG", "normal")], &[]),
    ] {
        let mut args = vec!["nhmmer"];
        args.extend(flags);
        args.extend(missing);
        let o = mmhm(env, &args);
        assert_eq!(o.status.code(), Some(1), "{env:?} {flags:?}");
        let err = stderr(&o);
        let lines: Vec<&str> = err.lines().collect();
        let n = lines.len();
        assert!(n >= 2, "{env:?} {flags:?}: {err}");
        assert!(lines[n - 2].starts_with("mmhm failed after "), "{err}");
        assert!(lines[n - 1].starts_with(error), "{err}");
    }
    for (env, flags) in [(&[][..], &["-q"][..]), (&[("MM_LOG", "quiet")], &[])] {
        let mut args = vec!["nhmmer"];
        args.extend(flags);
        args.extend(missing);
        let o = mmhm(env, &args);
        assert_eq!(o.status.code(), Some(1), "{env:?} {flags:?}");
        let err = stderr(&o);
        assert!(err.starts_with(error), "{env:?} {flags:?}: {err}");
        assert_eq!(err.lines().count(), 1, "quiet: the error line alone: {err}");
        assert!(err.ends_with('\n'), "{err:?}");
    }
    let w = tmpdir("log_quiet_fail");
    let log = w.join("run.log");
    let logs = log.to_str().unwrap();
    let mut args = vec!["nhmmer", "-q", "--log", logs];
    args.extend(missing);
    let o = mmhm(&[], &args);
    assert_eq!(o.status.code(), Some(1));
    let err = stderr(&o);
    let lines: Vec<&str> = err.lines().collect();
    assert_eq!(lines.len(), 2, "-q --log: the summary and the error: {err}");
    assert!(lines[0].starts_with("mmhm failed after "), "{err}");
    assert!(lines[1].starts_with(error), "{err}");
    let text = std::fs::read_to_string(&log).unwrap();
    assert!(text.contains("mmhm failed after "), "{text}");
    assert!(text.contains("error: nothere.fa: No such file"), "{text}");
    let _ = std::fs::remove_dir_all(&w);
}

#[test]
fn every_subcommand_starts_and_ends_its_log() {
    let w = tmpdir("log_subcommands");
    std::fs::copy(data().join("scan/pfam12.hmm"), w.join("pfam12.hmm")).unwrap();
    let db = w.join("pfam12.hmm");
    let db = db.to_str().unwrap();
    let cases: [(&str, Vec<&str>, &str); 5] = [
        (
            "hmmsearch",
            vec!["models/globins4.hmm", "seqs/globins45.fa"],
            "searched with 1 model: ",
        ),
        ("hmmpress", vec![db], "pressing "),
        ("hmmscan", vec![db, "seqs/scan_query.fa"], "scanned "),
        (
            "nhmmer",
            vec!["models/MADE1.hmm", "seqs/dna_target.fa"],
            "searched with 1 model: ",
        ),
        (
            "nhmmscan",
            vec!["models/MADE1.hmm", "seqs/dna_target.fa"],
            "scanned 1 sequence: ",
        ),
    ];
    for (cmd, files, step) in cases {
        let mut args = vec![cmd];
        if cmd != "hmmpress" {
            args.extend(["-o", "/dev/null"]);
        }
        args.extend(files);
        let o = mmhm(&[("MM_NO_PROVENANCE", "1")], &args);
        let err = stderr(&o);
        assert!(o.status.success(), "{cmd}: {err}");
        let lines: Vec<&str> = err.lines().collect();
        let start = format!("mmhm {} {cmd} · started ", env!("CARGO_PKG_VERSION"));
        assert!(lines[0].starts_with(&start), "{cmd}: {err}");
        assert!(
            lines
                .iter()
                .any(|l| l.starts_with("mmhm [") && l.contains(step)),
            "{cmd}: no step {step:?}: {err}"
        );
        assert!(
            lines.last().unwrap().starts_with("mmhm done in "),
            "{cmd}: {err}"
        );
    }
    let _ = std::fs::remove_dir_all(&w);
}
