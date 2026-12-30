//! The command line without a tRNAscan-SE installation: usage, help, and the refusal of the
//! legacy searches. Expected output in tests/data/cli is tRNAscan-SE 2.0.12's own (run with
//! stdin from /dev/null, LC_ALL=C).

use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_mmhm-trnascan")
}

fn data(name: &str) -> Vec<u8> {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/cli")
        .join(name);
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

/// Through links named after tRNAscan-SE's two high-confidence filters the binary is those
/// filters (`hcfilter`): with no arguments each prints its usage and exits 255, as the Perl does
/// (tests/data/hcfilter/opt.euk.noargs.golden).
#[test]
fn answers_to_the_filter_names() {
    let d = scratch("argv0_filters");
    for name in ["EukHighConfidenceFilter", "MitoHighConfidenceFilter"] {
        let link = d.join(name);
        std::os::unix::fs::symlink(bin(), &link).unwrap();
        let o = run_in(&link, &d, &[]);
        assert_eq!(o.status.code(), Some(255), "{name}: {}", show(&o.stderr));
        assert!(o.stdout.is_empty());
        assert!(
            show(&o.stderr).starts_with(&format!("Usage: {name} [options]\n")),
            "{name}: {}",
            show(&o.stderr)
        );
    }
    let golden = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/data/hcfilter/opt.euk.noargs.golden"
    ))
    .unwrap();
    let o = run_in(&d.join("EukHighConfidenceFilter"), &d, &[]);
    let want = golden
        .split("=== stderr 1103\n")
        .nth(1)
        .unwrap()
        .split("\n=== exit")
        .next()
        .unwrap();
    assert_eq!(show(&o.stderr), want);
}

/// Corpus notes TS-02: an output name can be an input file (a "#" default name: `-a #` on
/// X.fa is X.fa), and tRNAscan-SE then asks for ever whether to overwrite it once standard
/// input has ended, or with -Q truncates it to 0 bytes. The port refuses (exit 3) before
/// prompting or opening, whatever the spelling of the path; the input is left as it was.
#[test]
fn ts02_output_naming_an_input_is_refused() {
    let d = scratch("input_as_output");
    let fa: &[u8] = b">x\nACGTACGTACGTACGT\n";
    std::fs::write(d.join("X.fa"), fa).unwrap();
    std::fs::write(d.join("t.conf"), b"temp_dir: .\n").unwrap();
    std::os::unix::fs::symlink("X.fa", d.join("link.fa")).unwrap();
    let cases: [(&[&str], &str); 5] = [
        (
            &["-Q", "-a", "#", "X.fa"],
            "FATAL: output file X.fa is also an input file;",
        ),
        (
            &["-a", "#", "X.fa"],
            "FATAL: output file X.fa is also an input file;",
        ),
        (
            &["-Q", "-o", "./X.fa", "X.fa"],
            "FATAL: output file ./X.fa is the input file X.fa;",
        ),
        (
            &["-Q", "-f", "link.fa", "X.fa"],
            "FATAL: output file link.fa is the input file X.fa;",
        ),
        (
            &["-Q", "-m", "t.conf", "X.fa"],
            "FATAL: output file t.conf is also an input file;",
        ),
    ];
    for (args, want) in cases {
        let mut a = vec!["-c", "t.conf"];
        a.extend_from_slice(args);
        let o = run_in(Path::new(bin()), &d, &a);
        assert_eq!(o.status.code(), Some(3), "{args:?}: {}", show(&o.stderr));
        assert!(
            show(&o.stderr).contains(want),
            "{args:?}: {}",
            show(&o.stderr)
        );
        assert!(!show(&o.stderr).contains("Overwrite"), "{args:?} prompted");
        assert_eq!(
            std::fs::read(d.join("X.fa")).unwrap(),
            fa,
            "{args:?} changed the input"
        );
        assert_eq!(
            std::fs::read(d.join("t.conf")).unwrap(),
            b"temp_dir: .\n",
            "{args:?} changed the conf"
        );
    }
}

/// -L, -C, -t and -e run tRNAscan 1.4, EufindtRNA or COVE, which the port leaves out: it says
/// so and exits 3 without writing any output file.
#[test]
fn legacy_searches_are_refused() {
    let d = scratch("legacy");
    std::fs::write(d.join("x.fa"), b">x\nACGT\n").unwrap();
    std::fs::write(d.join("t.conf"), b"temp_dir: .\n").unwrap();
    for flag in ["-L", "-C", "-t", "-e"] {
        let o = run_in(
            Path::new(bin()),
            &d,
            &["-c", "t.conf", flag, "-o", "out.txt", "x.fa"],
        );
        assert_eq!(o.status.code(), Some(3), "{flag}: {}", show(&o.stderr));
        let err = show(&o.stderr);
        assert!(
            err.contains(&format!("{flag} runs tRNAscan-SE's legacy search")),
            "{flag}: {err}"
        );
        assert!(!d.join("out.txt").exists(), "{flag} wrote out.txt");
    }
}
