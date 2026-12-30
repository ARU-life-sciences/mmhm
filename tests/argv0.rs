//! argv[0] dispatch: mmhm run under the name of one of its subcommands (a link named `cmsearch`,
//! `cmscan`, `hmmscan`... to the binary) is that program, `mmhm NAME ARGS`. tRNAscan-SE runs
//! `cmsearch` and `cmscan` from the directory its configuration's `infernal_dir` names, so a
//! directory of links runs it on mmhm alone (docs/trnascan.md). The links are made here, under
//! CARGO_TARGET_TMPDIR; the searches reuse the cmsearch and cmscan goldens (Infernal 1.1.5's
//! output, `dev/ref/cm_golden.sh`, `dev/ref/cmscan_golden.sh`) and fixtures in `tests/data/cm`.
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::OnceLock;

const MMHM: &str = env!("CARGO_BIN_EXE_mmhm");

/// The subcommands, as `mmhm --help` lists them (`help` apart), so new ones are tested too.
fn subcommands() -> Vec<String> {
    let out = Command::new(MMHM).arg("--help").output().unwrap();
    let help = String::from_utf8(out.stdout).unwrap();
    let names: Vec<String> = help
        .lines()
        .skip_while(|l| *l != "Commands:")
        .skip(1)
        .take_while(|l| !l.is_empty())
        // a wrapped description continues on a line with more indentation
        .filter(|l| l.starts_with("  ") && !l.starts_with("   "))
        .filter_map(|l| l.split_whitespace().next())
        .filter(|n| *n != "help")
        .map(str::to_owned)
        .collect();
    for n in [
        "cmsearch",
        "cmscan",
        "nhmmer",
        "hmmsearch",
        "hmmscan",
        "hmmpress",
    ] {
        assert!(names.iter().any(|x| x == n), "{n} not in {names:?}");
    }
    names
}

/// A directory of links to the binary: one per subcommand, and three names that are not
/// subcommands (`bogus`, `help`, `cmsearch.sh`).
fn links() -> &'static Path {
    static DIR: OnceLock<PathBuf> = OnceLock::new();
    DIR.get_or_init(|| {
        let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("argv0_links");
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        for n in subcommands()
            .iter()
            .map(String::as_str)
            .chain(["bogus", "help", "cmsearch.sh"])
        {
            std::os::unix::fs::symlink(MMHM, d.join(n)).unwrap();
        }
        d
    })
}

fn link(name: &str) -> Command {
    let mut c = Command::new(links().join(name));
    c.env_remove("MM_LOG");
    c
}

fn mmhm() -> Command {
    let mut c = Command::new(MMHM);
    c.env_remove("MM_LOG");
    c
}

fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

/// tRNAscan-SE's check (`check_infernal_version` in tRNAscan-SE 2.0.12's CM.pm): `PROG -h | grep
/// INFERNAL` must match `INFERNAL 1.1.(\d+) ` with a minor version of 2 or more.
fn infernal_minor(help: &str) -> Option<u32> {
    let line = help.lines().find(|l| l.contains("INFERNAL"))?;
    let rest = &line[line.find("INFERNAL 1.1.")? + "INFERNAL 1.1.".len()..];
    let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
    rest[digits.len()..]
        .starts_with(' ')
        .then(|| digits.parse().ok())?
}

#[test]
fn trnascan_version_check_passes_through_links() {
    for prog in ["cmsearch", "cmscan"] {
        let out = link(prog).arg("-h").output().unwrap();
        assert!(out.status.success(), "{prog} -h: {}", text(&out.stderr));
        let help = text(&out.stdout);
        let minor = infernal_minor(&help);
        assert!(
            minor.is_some_and(|m| m >= 2),
            "{prog} -h: {minor:?} in\n{help}"
        );
        assert_eq!(minor, Some(5));
    }
    // the check itself fails on a help without the banner
    assert_eq!(infernal_minor("# INFERNAL 1.1.\n"), None);
    assert_eq!(infernal_minor("Usage: cmsearch\n"), None);
}

/// Every subcommand's help through its link is `mmhm NAME -h`'s, byte for byte, and so are
/// `--help` and the usage error for no arguments.
#[test]
fn a_link_is_its_subcommand() {
    let names = subcommands();
    for n in &names {
        for args in [&["-h"][..], &["--help"], &[]] {
            let via = link(n).args(args).output().unwrap();
            let direct = mmhm().arg(n).args(args).output().unwrap();
            assert_eq!(via.status.code(), direct.status.code(), "{n} {args:?}");
            assert_eq!(
                text(&via.stdout),
                text(&direct.stdout),
                "{n} {args:?}: stdout"
            );
            assert_eq!(
                text(&via.stderr),
                text(&direct.stderr),
                "{n} {args:?}: stderr"
            );
        }
    }
    assert!(names.len() >= 7, "{names:?}");
}

/// Bad arguments through a link: clap's error and usage, as `mmhm cmsearch` gives them (exit 2);
/// a missing input: mmhm's error line alone on stderr (exit 1), as the run log is quiet: no start
/// line and no `mmhm failed after ...` summary (tRNAscan-SE passes stderr on).
#[test]
fn errors_through_a_link() {
    let via = link("cmsearch")
        .args(["--bogus", "a.cm", "b.fa"])
        .output()
        .unwrap();
    let direct = mmhm()
        .args(["cmsearch", "--bogus", "a.cm", "b.fa"])
        .output()
        .unwrap();
    assert_eq!(via.status.code(), Some(2));
    assert_eq!(text(&via.stderr), text(&direct.stderr));
    assert!(text(&via.stderr).contains("Usage: mmhm cmsearch"));

    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let out = link("cmsearch")
        .current_dir(dir)
        .args(["argv0_missing.cm", "argv0_missing.fa"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1));
    let err = text(&out.stderr);
    assert!(
        err.starts_with("mmhm: error: argv0_missing.cm: No such file"),
        "{err}"
    );
    assert_eq!(err.lines().count(), 1, "the error line alone: {err}");
    // asked for (-v or MM_LOG), the run log is back, with the summary of the failure
    let out = link("cmsearch")
        .current_dir(dir)
        .env("MM_LOG", "normal")
        .args(["argv0_missing.cm", "argv0_missing.fa"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1));
    let err = text(&out.stderr);
    assert!(err.contains("mmhm failed after "), "{err}");
    assert!(
        err.contains("mmhm: error: argv0_missing.cm: No such file"),
        "{err}"
    );
}

/// Names that are not subcommands' leave mmhm as it is: `bogus cmsearch -h` is `mmhm cmsearch
/// -h` (named `bogus` in the usage, as clap names the binary), and `bogus ARGS` doesn't run any
/// subcommand. `help` is not a subcommand of mmhm's own (clap adds it), and `cmsearch.sh` is
/// not `cmsearch`.
#[test]
fn other_names_run_as_mmhm() {
    let rename = |s: String, name: &str| s.replace(&format!("Usage: {name}"), "Usage: mmhm");
    for name in ["bogus", "help", "cmsearch.sh"] {
        for args in [&["cmsearch", "-h"][..], &["--help"], &["--version"]] {
            let via = link(name).args(args).output().unwrap();
            let direct = mmhm().args(args).output().unwrap();
            assert_eq!(via.status.code(), direct.status.code(), "{name} {args:?}");
            assert_eq!(
                rename(text(&via.stdout), name),
                text(&direct.stdout),
                "{name} {args:?}"
            );
        }
        let out = link(name)
            .args(["--notrunc", "x.cm", "y.fa"])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(2), "{name}");
        assert!(text(&out.stderr).contains("unexpected argument '--notrunc'"));
    }
    let v = link("bogus").arg("--version").output().unwrap();
    assert_eq!(
        text(&v.stdout),
        format!("mmhm {}\n", env!("CARGO_PKG_VERSION"))
    );
}

/// The text report without what Infernal and mmhm write differently on purpose: lines 2-4
/// (version, copyright and licence) and the CPU time line.
fn report_body(t: &str) -> String {
    t.lines()
        .enumerate()
        .filter(|(i, l)| !(1..=3).contains(i) && !l.starts_with("# CPU time:"))
        .map(|(_, l)| format!("{l}\n"))
        .collect()
}

/// The table without its comment lines (the trailer: options, directory and date).
fn table_body(t: &str) -> String {
    t.lines()
        .filter(|l| !l.starts_with("# ") && *l != "#" && !l.starts_with("#mm "))
        .map(|l| format!("{l}\n"))
        .collect()
}

/// The lines that name the run or its time: the trailer's command line and date, and the
/// report's CPU time.
fn untimed(t: &str) -> String {
    t.lines()
        .filter(|l| {
            !l.starts_with("# Option settings:")
                && !l.starts_with("# Date:")
                && !l.starts_with("# CPU time:")
        })
        .map(|l| format!("{l}\n"))
        .collect()
}

/// One golden case (`== HEAD` then the body up to the next case) of a golden file.
fn golden<'a>(file: &'a str, head: &str) -> &'a str {
    let start = file
        .find(&format!("== {head}\n"))
        .unwrap_or_else(|| panic!("no case {head}"));
    let body = &file[start + head.len() + 4..];
    &body[..body.find("\n== ").map_or(body.len(), |e| e + 1)]
}

/// Panics at the first line where `got` and `want` differ.
fn same(what: &str, got: &str, want: &str) {
    if got != want {
        let line = got
            .lines()
            .zip(want.lines())
            .position(|(a, b)| a != b)
            .unwrap_or(got.lines().count().min(want.lines().count()));
        panic!(
            "{what} differs from line {}:\n  got:  {:?}\n  want: {:?}",
            line + 1,
            got.lines().nth(line),
            want.lines().nth(line)
        );
    }
}

/// Runs `PROG ARGS` in `dir` through the link and as `mmhm PROG ARGS` (the table to `tbl` both
/// times): (report, table) of each. Both exit 0; the link's run writes nothing on stderr.
fn both(dir: &Path, prog: &str, args: &[&str]) -> [(String, String); 2] {
    let run = |mut c: Command| -> (String, String, String) {
        let _ = std::fs::remove_file(dir.join("tbl"));
        let out: Output = c.current_dir(dir).args(args).output().unwrap();
        assert!(
            out.status.success(),
            "{prog} {args:?}: {}",
            text(&out.stderr)
        );
        let table = std::fs::read_to_string(dir.join("tbl")).unwrap();
        (text(&out.stdout), table, text(&out.stderr))
    };
    let (report, table, err) = run(link(prog));
    assert_eq!(err, "", "{prog} {args:?}: stderr through the link");
    let mut c = mmhm();
    c.arg(prog);
    let (report_mmhm, table_mmhm, _) = run(c);
    [(report, table), (report_mmhm, table_mmhm)]
}

#[test]
fn cmsearch_through_a_link() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("argv0_cmsearch");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    for f in ["tRNA5.c.cm", "targets.fa"] {
        std::fs::copy(data.join("cm").join(f), dir.join(f)).unwrap();
    }
    let reports = std::fs::read_to_string(data.join("ref/cmsearch_report.txt")).unwrap();
    let tables = std::fs::read_to_string(data.join("ref/cmsearch.txt")).unwrap();
    // a report golden (`-g --notrunc`, tRNAscan-SE's first-pass shape) and a table golden
    for (opts, want_report, want_table) in [
        (
            "-g --notrunc",
            Some(golden(&reports, "targets.fa -g --notrunc")),
            None,
        ),
        (
            "-g --notrunc -E 1000",
            None,
            Some(golden(&tables, "targets.fa -g --notrunc -E 1000")),
        ),
    ] {
        let mut args = vec!["--cpu", "1"];
        args.extend(opts.split(' '));
        args.extend(["--tblout", "tbl", "tRNA5.c.cm", "targets.fa"]);
        let [(report, table), (report_mmhm, table_mmhm)] = both(&dir, "cmsearch", &args);
        if let Some(want) = want_report {
            // the golden was made without --tblout, so its header has no line for it
            let report: String = report_body(&report)
                .lines()
                .filter(|l| !l.starts_with("# tabular output of hits:"))
                .map(|l| format!("{l}\n"))
                .collect();
            same(&format!("cmsearch {opts}: report"), &report, want);
        }
        if let Some(want) = want_table {
            same(
                &format!("cmsearch {opts}: table"),
                &table_body(&table),
                want,
            );
        }
        // the same as `mmhm cmsearch` bar the run's command line and times; the provenance
        // line too (`"cmd":["cmsearch",...]` both ways)
        let what = format!("cmsearch {opts} against mmhm cmsearch");
        same(&what, &untimed(&report), &untimed(&report_mmhm));
        same(&what, &untimed(&table), &untimed(&table_mmhm));
        assert!(table.starts_with("#mm {") && table.contains(r#""cmd":["cmsearch","--cpu""#));
        // the trailer names the program as it was run, as Infernal's does
        let link_path = links().join("cmsearch");
        let want = format!("# Option settings: {} --cpu 1 ", link_path.display());
        assert!(
            table.lines().any(|l| l.starts_with(&want)),
            "no {want:?} in\n{table}"
        );
    }
}

#[test]
fn cmscan_through_a_link() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("argv0_cmscan");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let cm = |f: &str| std::fs::read(data.join("cm").join(f)).unwrap();
    std::fs::write(
        dir.join("duo.cm"),
        [cm("tRNA5.c.cm"), cm("tRNA.c.cm")].concat(),
    )
    .unwrap();
    std::fs::copy(data.join("cm/hb_targets.fa"), dir.join("hb_targets.fa")).unwrap();
    let want = std::fs::read_to_string(data.join("ref/cmscan.txt")).unwrap();
    let case = golden(&want, "duo.cm hb_targets.fa --notrunc -E 100");
    let (want_report, want_table) = case.split_once("=- tblout\n").unwrap();
    let args = [
        "--cpu",
        "1",
        "--notrunc",
        "-E",
        "100",
        "--tblout",
        "tbl",
        "duo.cm",
        "hb_targets.fa",
    ];
    let [(report, table), (report_mmhm, table_mmhm)] = both(&dir, "cmscan", &args);
    same("cmscan: report", &report_body(&report), want_report);
    same("cmscan: table", &table_body(&table), want_table);
    let what = "cmscan against mmhm cmscan";
    same(what, &untimed(&report), &untimed(&report_mmhm));
    same(what, &untimed(&table), &untimed(&table_mmhm));
}

/// Run as Infernal's or HMMER's program, mmhm's run log is quiet unless asked for: `MM_LOG` or
/// `-v` bring it back; `mmhm cmsearch` itself logs as always.
#[test]
fn the_run_log_through_a_link() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cm");
    let args = ["--cpu", "1", "-g", "--notrunc", "tRNA5.c.cm", "targets.fa"];
    let start = format!("mmhm {} cmsearch · started", env!("CARGO_PKG_VERSION"));
    let err = |mut c: Command| -> String {
        let out = c.current_dir(&data).output().unwrap();
        assert!(out.status.success(), "{}", text(&out.stderr));
        text(&out.stderr)
    };
    let mut c = link("cmsearch");
    c.args(args);
    assert_eq!(err(c), "");
    let mut c = link("cmsearch");
    c.args(args).env("MM_LOG", "normal");
    assert!(err(c).starts_with(&start));
    let mut c = link("cmsearch");
    c.arg("-v").args(args);
    assert!(err(c).starts_with(&start));
    let mut c = mmhm();
    c.arg("cmsearch").args(args);
    assert!(err(c).starts_with(&start));
}
