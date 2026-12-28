//! `mmhm hmmbuild` against HMMER 3.4's hmmbuild, from goldens that `dev/ref/hmmbuild_golden.sh`
//! makes with HMMER itself: `tests/data/ref/hmmbuild.txt.gz` has, per case
//! (`== NAME FILE OPTS`), hmmbuild's exit status, the model file without its DATE lines, the -o
//! summary without lines 2-3 (HMMER's version and copyright; mmhm names itself there) and its CPU
//! time line, and what hmmbuild wrote to stderr (without blank lines and `Error: `). Each case
//! runs here as the script ran it, in a copy of `tests/data/build`:
//! `mmhm hmmbuild --cpu 1 OPTS -o out model.hmm FILE`. Models and summaries must be byte for
//! byte the same; an error must have the same message (mmhm puts `mmhm: error: ` before each
//! line) and a failing status (HMMER's codes are Easel's; mmhm's is 1).
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

struct Case {
    name: String,
    file: String,
    opts: Vec<String>,
    status: i32,
    model: String,
    out: String,
    err: String,
}

fn goldens() -> Vec<Case> {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/ref/hmmbuild.txt.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(p).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let mut cases: Vec<Case> = Vec::new();
    // 0 model, 1 out, 2 err
    let mut part = 0;
    for line in text.lines() {
        if let Some(h) = line.strip_prefix("== ") {
            let mut t = h.split_whitespace().map(String::from);
            cases.push(Case {
                name: t.next().unwrap(),
                file: t.next().unwrap(),
                opts: t.collect(),
                status: 0,
                model: String::new(),
                out: String::new(),
                err: String::new(),
            });
            part = 0;
            continue;
        }
        let c = cases.last_mut().unwrap();
        if let Some(s) = line.strip_prefix("=- status ") {
            c.status = s.parse().unwrap();
            continue;
        }
        match line {
            "=- out" => part = 1,
            "=- err" => part = 2,
            _ => {
                let s = match part {
                    0 => &mut c.model,
                    1 => &mut c.out,
                    _ => &mut c.err,
                };
                s.push_str(line);
                s.push('\n');
            }
        }
    }
    cases
}

/// A copy of `tests/data/build` (and globins4.sto gzipped) for one run.
fn workdir(name: &str) -> PathBuf {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/build");
    let w = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("hmmbuild_ref")
        .join(name);
    let _ = std::fs::remove_dir_all(&w);
    std::fs::create_dir_all(&w).unwrap();
    for e in std::fs::read_dir(&data).unwrap() {
        let e = e.unwrap();
        std::fs::copy(e.path(), w.join(e.file_name())).unwrap();
    }
    let sto = std::fs::read(data.join("globins4.sto")).unwrap();
    let mut gz = flate2::write::GzEncoder::new(
        std::fs::File::create(w.join("globins4.sto.gz")).unwrap(),
        flate2::Compression::default(),
    );
    gz.write_all(&sto).unwrap();
    gz.finish().unwrap();
    w
}

struct Run {
    ok: bool,
    model: String,
    out: String,
    err: String,
}

fn run(w: &Path, args: &[String], stdin: Option<&[u8]>) -> Run {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_mmhm"));
    cmd.current_dir(w)
        .arg("hmmbuild")
        .args(args)
        .env("MM_NO_PROVENANCE", "1")
        .env("MM_LOG", "quiet")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut child = cmd.spawn().unwrap();
    {
        let mut i = child.stdin.take().unwrap();
        if let Some(s) = stdin {
            i.write_all(s).unwrap();
        }
    }
    let o = child.wait_with_output().unwrap();
    let read = |f: &str| std::fs::read_to_string(w.join(f)).unwrap_or_default();
    let model: String = read("model.hmm")
        .lines()
        .filter(|l| !l.starts_with("DATE  "))
        .map(|l| format!("{l}\n"))
        .collect();
    let out: String = read("out")
        .lines()
        .enumerate()
        .filter(|(i, l)| !(1..=2).contains(i) && !l.starts_with("# CPU time:"))
        .map(|(_, l)| format!("{l}\n"))
        .collect();
    let err: String = String::from_utf8_lossy(&o.stderr)
        .lines()
        .filter_map(|l| l.strip_prefix("mmhm: error: "))
        .filter(|l| !l.is_empty())
        .map(|l| format!("{l}\n"))
        .collect();
    Run {
        ok: o.status.success(),
        model,
        out,
        err,
    }
}

fn args(c: &Case, cpu: Option<&str>) -> Vec<String> {
    let mut a: Vec<String> = Vec::new();
    if !c.opts.iter().any(|o| o == "--cpu") {
        a.extend(["--cpu".into(), cpu.unwrap_or("1").into()]);
    }
    a.extend(c.opts.iter().cloned());
    a.extend(["-o", "out", "model.hmm"].map(String::from));
    a.push(c.file.clone());
    a
}

fn check(c: &Case, r: &Run, what: &str) -> Vec<String> {
    let mut bad = Vec::new();
    if r.ok != (c.status == 0) {
        bad.push(format!(
            "{what}: status: HMMER {}, mmhm ok={}",
            c.status, r.ok
        ));
    }
    if r.model != c.model {
        bad.push(format!(
            "{what}: model differs\n{}",
            first_diff(&c.model, &r.model)
        ));
    }
    if r.out != c.out {
        bad.push(format!(
            "{what}: summary differs\n{}",
            first_diff(&c.out, &r.out)
        ));
    }
    if r.err != c.err {
        bad.push(format!(
            "{what}: error differs\nHMMER:\n{}mmhm:\n{}",
            c.err, r.err
        ));
    }
    bad
}

fn first_diff(a: &str, b: &str) -> String {
    let (la, lb): (Vec<&str>, Vec<&str>) = (a.lines().collect(), b.lines().collect());
    for i in 0..la.len().max(lb.len()) {
        let (x, y) = (la.get(i), lb.get(i));
        if x != y {
            return format!("  line {}:\n  HMMER {:?}\n  mmhm  {:?}", i + 1, x, y);
        }
    }
    String::new()
}

#[test]
fn hmmbuild_matches_hmmer() {
    let cases = goldens();
    assert!(cases.len() >= 49, "{} cases", cases.len());
    let mut bad = Vec::new();
    for c in &cases {
        let w = workdir(&c.name);
        bad.extend(check(c, &run(&w, &args(c, None), None), &c.name));
        let _ = std::fs::remove_dir_all(&w);
    }
    assert!(
        bad.is_empty(),
        "{} of {} cases differ:\n{}",
        bad.len(),
        cases.len(),
        bad.join("\n")
    );
}

/// Threads change nothing: the multi-alignment file and a single alignment at 3 and 8 threads
/// give the 1-thread goldens (apart from the summary's thread line).
#[test]
fn threads_change_nothing() {
    let cases = goldens();
    let mut bad = Vec::new();
    for name in ["minifam", "anysym", "long_dna", "err_unnamed2"] {
        let c = cases.iter().find(|c| c.name == name).unwrap();
        for cpu in ["3", "8"] {
            let w = workdir(&format!("{name}_cpu{cpu}"));
            let mut r = run(&w, &args(c, Some(cpu)), None);
            r.out = r.out.replace(
                &format!("# number of worker threads:         {cpu}\n"),
                "# number of worker threads:         1\n",
            );
            bad.extend(check(c, &r, &format!("{name} --cpu {cpu}")));
            let _ = std::fs::remove_dir_all(&w);
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// An alignment on stdin (`-` with --informat) gives the model the file gives.
#[test]
fn reads_stdin() {
    let cases = goldens();
    let c = cases.iter().find(|c| c.name == "anysym_n").unwrap();
    let w = workdir("stdin");
    let afa = std::fs::read(w.join("anysym.afa")).unwrap();
    let a: Vec<String> = [
        "--cpu",
        "1",
        "--informat",
        "afa",
        "-n",
        "MyModel",
        "--amino",
        "-o",
        "out",
        "model.hmm",
        "-",
    ]
    .map(String::from)
    .to_vec();
    let r = run(&w, &a, Some(&afa));
    assert!(r.ok, "{}", r.err);
    assert_eq!(r.model, c.model);
    // without a name, an alignment on stdin has none
    let a: Vec<String> = [
        "--cpu",
        "1",
        "--informat",
        "afa",
        "-o",
        "out",
        "model.hmm",
        "-",
    ]
    .map(String::from)
    .to_vec();
    let r = run(&w, &a, Some(&afa));
    assert!(!r.ok);
    assert_eq!(
        r.err,
        "Failed to set model name: msa has no name, no msa filename, and no -n\n"
    );
    let _ = std::fs::remove_dir_all(&w);
}

/// Without -o the summary goes to stdout; options HMMER doesn't support in mmhm are refused.
#[test]
fn summary_to_stdout_and_refusals() {
    let cases = goldens();
    let c = cases.iter().find(|c| c.name == "globins4").unwrap();
    let w = workdir("stdout");
    let o = Command::new(env!("CARGO_BIN_EXE_mmhm"))
        .current_dir(&w)
        .args(["hmmbuild", "--cpu", "1", "model.hmm", "globins4.sto"])
        .env("MM_LOG", "quiet")
        .output()
        .unwrap();
    assert!(o.status.success());
    let text = String::from_utf8(o.stdout).unwrap();
    let body: String = text
        .lines()
        .enumerate()
        .filter(|(i, l)| !(1..=2).contains(i) && !l.starts_with("# CPU time:"))
        .map(|(_, l)| format!("{l}\n"))
        .collect();
    assert_eq!(
        body,
        c.out
            .replace("# output directed to file:          out\n", "")
    );
    for opt in ["--wgsc", "--wblosum", "--eclust", "--singlemx", "--eentexp"] {
        let o = Command::new(env!("CARGO_BIN_EXE_mmhm"))
            .current_dir(&w)
            .args(["hmmbuild", opt, "model.hmm", "globins4.sto"])
            .env("MM_LOG", "quiet")
            .output()
            .unwrap();
        assert!(!o.status.success(), "{opt}");
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(
            err.contains(&format!("hmmbuild option {opt} is not supported by mmhm")),
            "{opt}: {err}"
        );
    }
    let _ = std::fs::remove_dir_all(&w);
}
