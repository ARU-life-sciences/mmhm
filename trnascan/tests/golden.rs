//! Whole runs against tRNAscan-SE 2.0.12 (on Infernal 1.1.5): every output file, stdout,
//! stderr and the exit status, byte for byte. tests/data/golden/CASE holds tRNAscan-SE's own
//! run of each case (trnascan/dev/make_golden.py), with the installation directory written
//! {INSTALL} and the temporary directory {TMP}.
//!
//! The models are read from an installation of tRNAscan-SE 2.0.12, as the port always reads
//! them: set MMHM_TRNASCAN_INSTALL to its directory (the one with tRNAscan-SE.conf). Without
//! it these tests pass without running (CI has no installation).
//!
//! Normalised on both sides, as in dev/trnascan/native/compare_native.py: N1 host names,
//! N2 dates, N3 CPU times and scan speeds, N4 process ids in temporary file names, N5 the
//! user name of the -l log.

use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use regex::bytes::Regex;

fn norm(b: &[u8]) -> Vec<u8> {
    let rules: [(&str, &[u8]); 9] = [
        (
            r"scan results \(on host [^)\n]*\)",
            b"scan results (on host H)",
        ),
        (r"(?m)^Host: .*$", b"Host: H"),
        (r"(?m)^(Started: ).*$", b"${1}DATE"),
        (r"(?m)^(.* ended: ).*$", b"${1}DATE"),
        (r"(?m)^(Start Time: |End Time: ).*$", b"${1}DATE"),
        (r"(?m)^(.*CPU time:\s+)[0-9.]+( s)$", b"${1}X${2}"),
        (r"(?m)^(\s*(?:Overall s|S)can speed:\s+)[0-9.]+", b"${1}X"),
        (r"tscan[0-9]+", b"tscanPID"),
        (r"(?m)^User: .*$", b"User: U"),
    ];
    let mut v = b.to_vec();
    for (pat, rep) in rules {
        v = Regex::new(&format!("(?-u){pat}"))
            .unwrap()
            .replace_all(&v, rep)
            .into_owned();
    }
    v
}

fn replace(b: &[u8], from: &[u8], to: &[u8]) -> Vec<u8> {
    if from.is_empty() {
        return b.to_vec();
    }
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i..].starts_with(from) {
            out.extend_from_slice(to);
            i += from.len();
        } else {
            out.push(b[i]);
            i += 1;
        }
    }
    out
}

fn first_diff(name: &str, a: &[u8], b: &[u8]) -> String {
    let la: Vec<&[u8]> = a.split(|&c| c == b'\n').collect();
    let lb: Vec<&[u8]> = b.split(|&c| c == b'\n').collect();
    for i in 0..la.len().max(lb.len()) {
        let (x, y) = (la.get(i), lb.get(i));
        if x != y {
            let s = |l: Option<&&[u8]>| {
                l.map_or("<end of file>".into(), |l| {
                    String::from_utf8_lossy(l).into_owned()
                })
            };
            return format!(
                "{name} line {}:\n  tRNAscan-SE: {}\n  port:        {}",
                i + 1,
                s(x),
                s(y)
            );
        }
    }
    format!("{name}: differs")
}

/// Runs CASE and returns its differences from tRNAscan-SE's run (empty when identical).
fn run_case(install: &Path, case: &str, threads: Option<&str>) -> Vec<String> {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let gold = manifest.join("tests/data/golden").join(case);
    let base = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("golden-{case}-{}", threads.unwrap_or("1")));
    let _ = std::fs::remove_dir_all(&base);
    let (run, tmp) = (base.join("run"), base.join("tmp"));
    std::fs::create_dir_all(&run).unwrap();
    std::fs::create_dir_all(&tmp).unwrap();
    let args_text = std::fs::read_to_string(gold.join("args")).unwrap();
    let inst = install.to_str().expect("installation path is UTF-8");
    let mut args: Vec<String> = args_text
        .split_whitespace()
        .map(|a| a.replace("{INSTALL}", inst))
        .collect();
    if let Some(n) = threads {
        let i = args
            .iter()
            .position(|a| a == "--thread")
            .expect("case has --thread");
        args[i + 1] = n.to_string();
    }
    let mut inputs = Vec::new();
    for a in &args {
        if a.ends_with(".fa")
            && !a.starts_with('-')
            && manifest.join("tests/data").join(a).is_file()
        {
            std::fs::copy(manifest.join("tests/data").join(a), run.join(a)).unwrap();
            inputs.push(a.clone());
        }
    }
    let o = Command::new(env!("CARGO_BIN_EXE_mmhm-trnascan"))
        .args(&args)
        .current_dir(&run)
        .env("TMPDIR", &tmp)
        .env("LC_ALL", "C")
        .stdin(Stdio::null())
        .output()
        .expect("run mmhm-trnascan");
    let tmp_b = tmp.to_str().unwrap().as_bytes().to_vec();
    let fix = |b: &[u8]| {
        norm(&replace(
            &replace(b, &tmp_b, b"{TMP}"),
            inst.as_bytes(),
            b"{INSTALL}",
        ))
    };
    let mut got: Vec<(String, Vec<u8>)> = vec![
        (
            "exit".into(),
            format!("{}\n", o.status.code().unwrap_or(-1)).into_bytes(),
        ),
        ("stdout".into(), o.stdout.clone()),
        ("stderr".into(), o.stderr.clone()),
    ];
    for e in std::fs::read_dir(&run).unwrap() {
        let e = e.unwrap();
        let name = e.file_name().into_string().unwrap();
        if !inputs.contains(&name) {
            got.push((name, std::fs::read(e.path()).unwrap()));
        }
    }
    let mut want: Vec<(String, Vec<u8>)> = Vec::new();
    for e in std::fs::read_dir(&gold).unwrap() {
        let e = e.unwrap();
        let name = e.file_name().into_string().unwrap();
        if name != "args" {
            want.push((name, std::fs::read(e.path()).unwrap()));
        }
    }
    got.sort();
    want.sort();
    let mut diffs = Vec::new();
    for (name, w) in &want {
        match got.iter().find(|(n, _)| n == name) {
            None => diffs.push(format!("{case}: {name} not written")),
            Some((_, g)) => {
                let (w, g) = (norm(w), fix(g));
                if w != g {
                    diffs.push(format!("{case}: {}", first_diff(name, &w, &g)));
                }
            }
        }
    }
    for (name, _) in &got {
        if !want.iter().any(|(n, _)| n == name) {
            diffs.push(format!("{case}: {name} written, but not by tRNAscan-SE"));
        }
    }
    if diffs.is_empty() {
        let _ = std::fs::remove_dir_all(&base);
    }
    diffs
}

fn install() -> Option<PathBuf> {
    match std::env::var_os("MMHM_TRNASCAN_INSTALL") {
        Some(d) => {
            let d = PathBuf::from(d);
            assert!(
                d.join("tRNAscan-SE.conf").is_file(),
                "no tRNAscan-SE.conf in MMHM_TRNASCAN_INSTALL={}",
                d.display()
            );
            Some(d)
        }
        None => {
            eprintln!(
                "golden tests not run: set MMHM_TRNASCAN_INSTALL to a tRNAscan-SE 2.0.12 installation"
            );
            None
        }
    }
}

fn check(cases: &[&str], threads: Option<&str>) {
    let Some(inst) = install() else { return };
    let diffs: Vec<String> = cases
        .iter()
        .flat_map(|c| run_case(&inst, c, threads))
        .collect();
    assert!(
        diffs.is_empty(),
        "{} difference(s):\n{}",
        diffs.len(),
        diffs.join("\n")
    );
}

/// Eukaryotic first pass and second pass, introns, pseudogenes, SeC, isotype models, every
/// output file.
#[test]
fn golden_eukaryotic() {
    check(&["feat.E", "feat.E_mid"], None);
}

#[test]
fn golden_bacterial_archaeal_general() {
    check(&["feat.B", "feat.A", "feat.G"], None);
}

#[test]
fn golden_organelle_and_mito() {
    check(&["feat.O_I", "feat.M_defaults"], None);
}

/// --match and --search: which sequences are scanned, and the exit status when none is.
#[test]
fn golden_name_keys() {
    check(
        &["feat.E_match", "feat.E_match_none", "feat.E_search"],
        None,
    );
}

/// Sequences Infernal cannot read: its error messages and Perl's `$!` in tRNAscan-SE's.
#[test]
fn golden_infernal_errors() {
    check(&["gaps.E", "gaps.O_mid", "emptyname.E"], None);
}

/// Threads change nothing in the output (cases without a -l log, which shows the cmsearch
/// command lines with their --cpu).
#[test]
fn golden_threads() {
    check(&["feat.B", "feat.G"], Some("4"));
}

/// Empty records: -E reads them and finds nothing; -O and -M on records without empty ones.
#[test]
fn golden_empty_records() {
    check(
        &["headeronly.E", "multi_nz.O_mid", "multi_nz.M_mammal"],
        None,
    );
}

/// Runs the port in a fresh dir holding copies of `inputs` (from tests/data), killing it after
/// `secs` seconds; returns the dir and the exit status (None if it had to be killed).
fn run_port(name: &str, inputs: &[&str], args: &[&str], secs: u64) -> (PathBuf, Option<i32>) {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("regress-{name}"));
    let _ = std::fs::remove_dir_all(&base);
    let (run, tmp) = (base.join("run"), base.join("tmp"));
    std::fs::create_dir_all(&run).unwrap();
    std::fs::create_dir_all(&tmp).unwrap();
    for i in inputs {
        std::fs::copy(manifest.join("tests/data").join(i), run.join(i)).unwrap();
    }
    let mut child = Command::new(env!("CARGO_BIN_EXE_mmhm-trnascan"))
        .args(args)
        .current_dir(&run)
        .env("TMPDIR", &tmp)
        .env("LC_ALL", "C")
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
        .expect("run mmhm-trnascan");
    let t0 = std::time::Instant::now();
    loop {
        if let Some(s) = child.try_wait().unwrap() {
            return (run, s.code());
        }
        if t0.elapsed().as_secs() > secs {
            let _ = child.kill();
            let _ = child.wait();
            return (run, None);
        }
        std::thread::sleep(std::time::Duration::from_millis(50));
    }
}

/// Corpus notes TS-01: with no first pass (-O, -M; also --max) tRNAscan-SE loops for ever on
/// an empty FASTA record (Sequence.pm:376-378). The port leaves the record out of the second
/// pass, as a first pass that finds nothing does: the outputs are those of the same records
/// without the empty ones (multi_nz is syn_multi without its 4 empty records).
#[test]
fn ts01_empty_record_without_first_pass_finishes() {
    let Some(inst) = install() else { return };
    let conf = inst.join("tRNAscan-SE.conf");
    let conf = conf.to_str().unwrap();
    let outs = ["out.txt", "ss.txt", "out.bed", "out.gff", "out.fa"];
    for (case, mode) in [
        ("multi_nz.O_mid", &["-O", "-I", "--mid"][..]),
        ("multi_nz.M_mammal", &["-M", "mammal"][..]),
    ] {
        let mut args = vec!["-c", conf, "--thread", "1"];
        args.extend_from_slice(mode);
        args.extend_from_slice(&[
            "-o",
            "out.txt",
            "-f",
            "ss.txt",
            "-m",
            "stats.txt",
            "-b",
            "out.bed",
            "-j",
            "out.gff",
            "-a",
            "out.fa",
            "syn_multi.fa",
        ]);
        let (run, code) = run_port(case, &["syn_multi.fa"], &args, 300);
        assert_eq!(code, Some(0), "{case} on syn_multi.fa");
        let gold = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/golden")
            .join(case);
        for f in outs {
            let (g, w) = (
                std::fs::read(run.join(f)).unwrap(),
                std::fs::read(gold.join(f)).unwrap(),
            );
            assert!(g == w, "{case}: {}", first_diff(f, &w, &g));
        }
        let stats = String::from_utf8(std::fs::read(run.join("stats.txt")).unwrap()).unwrap();
        assert!(
            stats.contains("Sequences read:           49\n"),
            "{case}: the 4 empty records are read"
        );
        assert!(
            stats.contains("Bases scanned by Infernal:  4676\n"),
            "{case}: and not scanned"
        );
    }
    for mode in [&["-O"][..], &["-M", "vert"][..], &["-B", "--max"][..]] {
        let mut args = vec!["-c", conf, "--thread", "1"];
        args.extend_from_slice(mode);
        args.extend_from_slice(&["-o", "out.txt", "syn_headeronly.fa"]);
        let (run, code) = run_port("headeronly", &["syn_headeronly.fa"], &args, 120);
        assert_eq!(code, Some(0), "{mode:?} on a header-only FASTA");
        assert_eq!(std::fs::read(run.join("out.txt")).unwrap(), b"", "{mode:?}");
    }
}

/// tRNAscan-SE's cleanup runs `rm -f PREFIX.pid` whether or not -Y wrote it (tRNAscan-SE:607),
/// deleting any file of that name; the port removes it only when it wrote it.
#[test]
fn pid_file_cleanup_leaves_other_files() {
    let Some(inst) = install() else { return };
    let conf = inst.join("tRNAscan-SE.conf");
    let conf = conf.to_str().unwrap();
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join("regress-pidfile");
    let _ = std::fs::remove_dir_all(&base);
    std::fs::create_dir_all(base.join("tmp")).unwrap();
    std::fs::copy(
        manifest.join("tests/data/syn_multi_nz.fa"),
        base.join("syn_multi_nz.fa"),
    )
    .unwrap();
    std::fs::write(base.join("keep.pid"), b"not tRNAscan-SE's\n").unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_mmhm-trnascan"))
        .args([
            "-c",
            conf,
            "--thread",
            "1",
            "-B",
            "-q",
            "-p",
            "keep",
            "-o",
            "out.txt",
            "syn_multi_nz.fa",
        ])
        .current_dir(&base)
        .env("TMPDIR", base.join("tmp"))
        .stdin(Stdio::null())
        .output()
        .unwrap();
    assert_eq!(
        o.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    assert_eq!(
        std::fs::read(base.join("keep.pid")).unwrap(),
        b"not tRNAscan-SE's\n"
    );
    // with -Y the run writes PREFIX.pid and removes it at the end, as tRNAscan-SE does
    std::fs::remove_file(base.join("keep.pid")).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_mmhm-trnascan"))
        .args([
            "-c",
            conf,
            "--thread",
            "1",
            "-B",
            "-q",
            "-Q",
            "-Y",
            "-p",
            "keep",
            "-o",
            "out.txt",
            "syn_multi_nz.fa",
        ])
        .current_dir(&base)
        .env("TMPDIR", base.join("tmp"))
        .stdin(Stdio::null())
        .output()
        .unwrap();
    assert_eq!(
        o.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(!base.join("keep.pid").exists());
}
