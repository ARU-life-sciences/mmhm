//! `mmhm hmmfetch` against HMMER 3.4's hmmfetch, from the golden `dev/ref/hmmfetch_golden.sh`
//! makes with HMMER itself (`tests/data/ref/hmmfetch.txt.gz`). Each case runs its steps in order
//! in a fresh copy of `tests/data/models/*.hmm` and `tests/data/fetch/*`, as the script ran
//! them. Per step the exit status must agree (zero or not), stdout must be the same bytes (long
//! texts and SSI indexes are kept as POSIX `cksum`s), stderr the same messages (mmhm puts
//! `mmhm: error: ` before each line), and the step must create or change the same files with the
//! same bytes: the models fetched and the SSI indexes, which must be HMMER's to the byte.
//!
//! Two differences are allowed: HMMER prints its usage on stdout after a command-line error
//! (mmhm does not), and when `--index` fails while reading the models HMMER leaves an empty
//! `.ssi` file behind (mmhm writes nothing). Steps marked `!` are option errors that clap
//! reports in its own words: only their status is compared.
use std::collections::BTreeMap;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

struct Step {
    stdin: Option<String>,
    status_only: bool,
    args: Vec<String>,
    status: i32,
    stdout: String,
    stderr: String,
    files: BTreeMap<String, String>,
}

struct Case {
    name: String,
    steps: Vec<Step>,
}

fn goldens() -> Vec<Case> {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/ref/hmmfetch.txt.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(p).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let mut cases: Vec<Case> = Vec::new();
    // where the next text line goes: 0 stdout, 1 stderr, 2 the last file
    let mut part = 0;
    let mut file = String::new();
    for line in text.lines() {
        if let Some(n) = line.strip_prefix("== ") {
            cases.push(Case {
                name: n.to_string(),
                steps: Vec::new(),
            });
            continue;
        }
        let c = cases.last_mut().unwrap();
        if let Some(a) = line.strip_prefix("=> ") {
            let mut a = a;
            let mut stdin = None;
            if let Some(r) = a.strip_prefix('<') {
                let (f, rest) = r.split_once(' ').unwrap();
                stdin = Some(f.to_string());
                a = rest;
            }
            let status_only = a.starts_with('!');
            let a = a.trim_start_matches('!');
            c.steps.push(Step {
                stdin,
                status_only,
                args: a.split_whitespace().map(String::from).collect(),
                status: 0,
                stdout: String::new(),
                stderr: String::new(),
                files: BTreeMap::new(),
            });
            continue;
        }
        let s = c.steps.last_mut().unwrap();
        if let Some(st) = line.strip_prefix("=- status ") {
            s.status = st.parse().unwrap();
        } else if line == "=- stdout" {
            part = 0;
        } else if line == "=- stderr" {
            part = 1;
        } else if let Some(f) = line.strip_prefix("=- file ") {
            file = f.to_string();
            s.files.insert(file.clone(), String::new());
            part = 2;
        } else {
            let t = match part {
                0 => &mut s.stdout,
                1 => &mut s.stderr,
                _ => s.files.get_mut(&file).unwrap(),
            };
            t.push_str(line);
            t.push('\n');
        }
    }
    cases
}

/// POSIX `cksum`: CRC-32 (polynomial 0x04C11DB7, MSB first) over the bytes and then the length.
fn cksum(data: &[u8]) -> String {
    fn feed(crc: &mut u32, b: u8) {
        *crc ^= (b as u32) << 24;
        for _ in 0..8 {
            *crc = if *crc & 0x8000_0000 != 0 {
                (*crc << 1) ^ 0x04C1_1DB7
            } else {
                *crc << 1
            };
        }
    }
    let mut crc = 0u32;
    for &b in data {
        feed(&mut crc, b);
    }
    let mut n = data.len();
    while n > 0 {
        feed(&mut crc, (n & 0xff) as u8);
        n >>= 8;
    }
    format!("{} {}", !crc, data.len())
}

/// A text as the golden keeps it.
fn shown(name: &str, data: &[u8]) -> String {
    if name.ends_with(".ssi") || data.len() > 2000 {
        format!("=~ cksum {}\n", cksum(data))
    } else {
        let mut t = String::from_utf8_lossy(data).into_owned();
        if !t.is_empty() && !t.ends_with('\n') {
            t.push_str("\n=- nonl\n");
        }
        t
    }
}

/// A fresh folder holding the fixtures.
fn workdir(name: &str) -> PathBuf {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let w = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("hmmfetch")
        .join(name);
    let _ = std::fs::remove_dir_all(&w);
    std::fs::create_dir_all(&w).unwrap();
    for d in ["models", "fetch"] {
        for e in std::fs::read_dir(data.join(d)).unwrap() {
            let e = e.unwrap();
            if e.file_type().unwrap().is_file()
                && (d == "fetch" || e.path().extension().is_some_and(|x| x == "hmm"))
            {
                std::fs::copy(e.path(), w.join(e.file_name())).unwrap();
            }
        }
    }
    w
}

fn snapshot(w: &Path) -> BTreeMap<String, Vec<u8>> {
    std::fs::read_dir(w)
        .unwrap()
        .map(|e| {
            let e = e.unwrap();
            (
                e.file_name().to_string_lossy().into_owned(),
                std::fs::read(e.path()).unwrap(),
            )
        })
        .collect()
}

/// Runs one step; the differences from the golden.
fn run_step(w: &Path, s: &Step) -> Vec<String> {
    let before = snapshot(w);
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_mmhm"));
    cmd.current_dir(w)
        .arg("hmmfetch")
        .args(&s.args)
        .env("MM_NO_PROVENANCE", "1")
        .env("MM_LOG", "quiet")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut child = cmd.spawn().unwrap();
    // stdin from a thread: hmmfetch writes models while it reads
    let mut i = child.stdin.take().unwrap();
    let input = s.stdin.as_ref().map(|f| std::fs::read(w.join(f)).unwrap());
    let feeder = std::thread::spawn(move || {
        if let Some(b) = input {
            let _ = i.write_all(&b);
        }
    });
    let o = child.wait_with_output().unwrap();
    feeder.join().unwrap();
    let after = snapshot(w);
    let mut d = Vec::new();
    if o.status.success() != (s.status == 0) {
        d.push(format!(
            "status: HMMER {}, mmhm {:?}",
            s.status,
            o.status.code()
        ));
    }
    if s.status_only {
        return d;
    }
    // HMMER's usage text after a command-line error is not mmhm's
    if !s.stdout.starts_with("Usage: hmmfetch") {
        let out = shown("", &o.stdout);
        if out != s.stdout {
            d.push(format!("stdout differs\nHMMER:\n{}mmhm:\n{out}", s.stdout));
        }
    }
    let err: String = String::from_utf8_lossy(&o.stderr)
        .lines()
        .filter_map(|l| l.strip_prefix("mmhm: error: "))
        .filter(|l| !l.is_empty())
        .map(|l| format!("{l}\n"))
        .collect();
    if err != s.stderr {
        d.push(format!("stderr differs\nHMMER:\n{}mmhm:\n{err}", s.stderr));
    }
    let mut made: BTreeMap<String, String> = BTreeMap::new();
    for (f, data) in &after {
        if before.get(f) != Some(data) {
            made.insert(f.clone(), shown(f, data));
        }
    }
    let mut want = s.files.clone();
    // a failed --index: HMMER leaves the empty index it opened at the start
    want.retain(|f, t| !(s.status != 0 && f.ends_with(".ssi") && t == "=~ cksum 4294967295 0\n"));
    if made != want {
        d.push(format!("files differ\nHMMER: {want:?}\nmmhm:  {made:?}"));
    }
    d
}

#[test]
fn hmmfetch_matches_hmmer() {
    let cases = goldens();
    assert!(cases.len() >= 13, "{} cases", cases.len());
    let mut bad = Vec::new();
    let mut n = 0;
    for c in &cases {
        let w = workdir(&c.name);
        for s in &c.steps {
            n += 1;
            for e in run_step(&w, s) {
                bad.push(format!("{} `{}`: {e}", c.name, s.args.join(" ")));
            }
        }
        std::fs::remove_dir_all(&w).unwrap();
    }
    assert!(n >= 85, "{n} steps");
    assert!(
        bad.is_empty(),
        "{} differences in {n} steps:\n{}",
        bad.len(),
        bad.join("\n")
    );
}

/// Models in a gzip file are read too (HMMER pipes a `.gz` through gzip), without an index.
#[test]
fn reads_gzip() {
    let w = workdir("gzip");
    let text = std::fs::read(w.join("mixed_protein.hmm")).unwrap();
    let mut gz = flate2::write::GzEncoder::new(
        std::fs::File::create(w.join("mixed_protein.hmm.gz")).unwrap(),
        flate2::Compression::default(),
    );
    gz.write_all(&text).unwrap();
    gz.finish().unwrap();
    let fetch = |file: &str, key: &str| {
        let o = Command::new(env!("CARGO_BIN_EXE_mmhm"))
            .current_dir(&w)
            .args(["hmmfetch", file, key])
            .env("MM_LOG", "quiet")
            .output()
            .unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        o.stdout
    };
    for k in ["fn3", "PF00069.17", "XYPPX"] {
        assert_eq!(
            fetch("mixed_protein.hmm.gz", k),
            fetch("mixed_protein.hmm", k),
            "{k}"
        );
    }
    std::fs::remove_dir_all(&w).unwrap();
}
