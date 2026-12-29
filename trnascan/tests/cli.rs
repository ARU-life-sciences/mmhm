//! The command line without a tRNAscan-SE installation: usage, help, and the refusal of the
//! legacy searches. Expected output in tests/data/cli is tRNAscan-SE 2.0.12's own (run with
//! stdin from /dev/null, LC_ALL=C).

use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_mmhm-trnascan")
}

fn data(name: &str) -> Vec<u8> {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cli").join(name);
    std::fs::read(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

fn run_in(prog: &Path, dir: &Path, args: &[&str]) -> Output {
    Command::new(prog)
        .args(args)
        .current_dir(dir)
        .env("LC_ALL", "C")
        .stdin(Stdio::null())
        .output()
        .expect("run mmhm-trnascan")
}

fn scratch(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("cli-{name}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn show(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

#[test]
fn no_arguments_prints_usage_and_exits_1() {
    let d = scratch("noargs");
    let o = run_in(Path::new(bin()), &d, &[]);
    assert_eq!(o.status.code(), Some(1));
    assert_eq!(show(&o.stdout), "");
    assert_eq!(show(&o.stderr), show(&data("noargs.stderr")));
}

#[test]
fn help_prints_usage_and_exits_0() {
    let d = scratch("help");
    for flag in ["-h", "--help"] {
        let o = run_in(Path::new(bin()), &d, &[flag]);
        assert_eq!(o.status.code(), Some(0), "{flag}");
        assert_eq!(show(&o.stdout), show(&data("help.stdout")), "{flag}");
        assert_eq!(show(&o.stderr), show(&data("help.stderr")), "{flag}");
    }
}

/// The binary behaves the same when run as tRNAscan-SE (a link of that name).
#[cfg(unix)]
#[test]
fn answers_to_the_name_trnascan_se() {
    let d = scratch("argv0");
    let link = d.join("tRNAscan-SE");
    std::os::unix::fs::symlink(bin(), &link).unwrap();
    let o = run_in(&link, &d, &["-h"]);
    assert_eq!(o.status.code(), Some(0));
    assert_eq!(show(&o.stdout), show(&data("help.stdout")));
    let o = run_in(&link, &d, &[]);
    assert_eq!(o.status.code(), Some(1));
    assert_eq!(show(&o.stderr), show(&data("noargs.stderr")));
}

/// -L, -C, -t and -e run tRNAscan 1.4, EufindtRNA or COVE, which the port leaves out: it says
/// so and exits 3 without writing any output file.
#[test]
fn legacy_searches_are_refused() {
    let d = scratch("legacy");
    std::fs::write(d.join("x.fa"), b">x\nACGT\n").unwrap();
    std::fs::write(d.join("t.conf"), b"temp_dir: .\n").unwrap();
    for flag in ["-L", "-C", "-t", "-e"] {
        let o = run_in(Path::new(bin()), &d, &["-c", "t.conf", flag, "-o", "out.txt", "x.fa"]);
        assert_eq!(o.status.code(), Some(3), "{flag}: {}", show(&o.stderr));
        let err = show(&o.stderr);
        assert!(err.contains(&format!("{flag} runs tRNAscan-SE's legacy search")), "{flag}: {err}");
        assert!(!d.join("out.txt").exists(), "{flag} wrote out.txt");
    }
}
