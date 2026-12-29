//! Whole runs against tRNAscan-SE 2.0.12 (on Infernal 1.1.5): every output file, stdout,
//! stderr and the exit status, byte for byte. tests/data/golden/CASE holds tRNAscan-SE's own
//! run of each case (trnascan/dev/make_golden.py), with the installation directory written
//! {INSTALL} and the temporary directory {TMP}.
//!
//! The models are read from an installation of tRNAscan-SE 2.0.12, as the port always reads
//! them: set MMHM_TRNASCAN_INSTALL to its directory (the one with tRNAscan-SE.conf). Without
//! it these tests pass without running (CI has no installation).
//!
//! Normalised on both sides, as in trnascan/dev/native/compare_native.py: N1 host names,
//! N2 dates, N3 CPU times and scan speeds, N4 process ids in temporary file names, N5 the
//! user name of the -l log.

use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use regex::bytes::Regex;

fn norm(b: &[u8]) -> Vec<u8> {
    let rules: [(&str, &[u8]); 9] = [
        (r"scan results \(on host [^)\n]*\)", b"scan results (on host H)"),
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
        v = Regex::new(&format!("(?-u){pat}")).unwrap().replace_all(&v, rep).into_owned();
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
            let s = |l: Option<&&[u8]>| l.map_or("<end of file>".into(), |l| String::from_utf8_lossy(l).into_owned());
            return format!("{name} line {}:\n  tRNAscan-SE: {}\n  port:        {}", i + 1, s(x), s(y));
        }
    }
    format!("{name}: differs")
}

/// Runs CASE and returns its differences from tRNAscan-SE's run (empty when identical).
fn run_case(install: &Path, case: &str, threads: Option<&str>) -> Vec<String> {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let gold = manifest.join("tests/data/golden").join(case);
    let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("golden-{case}-{}", threads.unwrap_or("1")));
    let _ = std::fs::remove_dir_all(&base);
    let (run, tmp) = (base.join("run"), base.join("tmp"));
    std::fs::create_dir_all(&run).unwrap();
    std::fs::create_dir_all(&tmp).unwrap();
    let args_text = std::fs::read_to_string(gold.join("args")).unwrap();
    let inst = install.to_str().expect("installation path is UTF-8");
    let mut args: Vec<String> = args_text.split_whitespace().map(|a| a.replace("{INSTALL}", inst)).collect();
    if let Some(n) = threads {
        let i = args.iter().position(|a| a == "--thread").expect("case has --thread");
        args[i + 1] = n.to_string();
    }
    let mut inputs = Vec::new();
    for a in &args {
        if a.ends_with(".fa") && !a.starts_with('-') && manifest.join("tests/data").join(a).is_file() {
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
    let fix = |b: &[u8]| norm(&replace(&replace(b, &tmp_b, b"{TMP}"), inst.as_bytes(), b"{INSTALL}"));
    let mut got: Vec<(String, Vec<u8>)> = vec![
        ("exit".into(), format!("{}\n", o.status.code().unwrap_or(-1)).into_bytes()),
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
            assert!(d.join("tRNAscan-SE.conf").is_file(), "no tRNAscan-SE.conf in MMHM_TRNASCAN_INSTALL={}", d.display());
            Some(d)
        }
        None => {
            eprintln!("golden tests not run: set MMHM_TRNASCAN_INSTALL to a tRNAscan-SE 2.0.12 installation");
            None
        }
    }
}

fn check(cases: &[&str], threads: Option<&str>) {
    let Some(inst) = install() else { return };
    let diffs: Vec<String> = cases.iter().flat_map(|c| run_case(&inst, c, threads)).collect();
    assert!(diffs.is_empty(), "{} difference(s):\n{}", diffs.len(), diffs.join("\n"));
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
