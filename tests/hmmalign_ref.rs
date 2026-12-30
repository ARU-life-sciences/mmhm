//! `mmhm hmmalign` against HMMER 3.4's hmmalign, from goldens that `dev/ref/hmmalign_golden.sh`
//! makes with HMMER itself: `tests/data/ref/hmmalign.txt` has, per case (`== HMM SEQS OPTS`),
//! the alignment hmmalign writes on stdout. The models and sequences are set up here as the
//! script sets them up: the models of `tests/data/models`, `tests/data/align/made1_mm.hmm`, and
//! three models taken out of the multi-model files (`m1.hmm`, `m6.hmm`, `m315.hmm`); the
//! sequences of `tests/data/align` and `tests/data/seqs/7LESS_DROME.fa`.
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

/// Model `n` (1-based) of a multi-model file.
fn nth_model(text: &str, n: usize) -> String {
    let mut out = String::new();
    let mut c = 1;
    for line in text.split_inclusive('\n') {
        if c == n {
            out.push_str(line);
        }
        if line.starts_with("//") {
            c += 1;
        }
    }
    out
}

/// A directory set up as the golden script's.
fn workdir(name: &str) -> PathBuf {
    let d = data();
    let w = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("hmmalign_ref")
        .join(name);
    let _ = std::fs::remove_dir_all(&w);
    std::fs::create_dir_all(&w).unwrap();
    for m in ["globins4", "fn3", "Pkinase", "RRM_1.3e", "MADE1"] {
        let f = format!("{m}.hmm");
        std::fs::copy(d.join("models").join(&f), w.join(&f)).unwrap();
    }
    for e in std::fs::read_dir(d.join("align")).unwrap() {
        let p = e.unwrap().path();
        std::fs::copy(&p, w.join(p.file_name().unwrap())).unwrap();
    }
    std::fs::copy(d.join("seqs/7LESS_DROME.fa"), w.join("7LESS_DROME.fa")).unwrap();
    let prot = std::fs::read_to_string(d.join("models/mixed_protein.hmm")).unwrap();
    let dna = std::fs::read_to_string(d.join("models/mixed_dna.hmm")).unwrap();
    std::fs::write(w.join("m1.hmm"), nth_model(&prot, 7)).unwrap();
    std::fs::write(w.join("m6.hmm"), nth_model(&dna, 4)).unwrap();
    std::fs::write(w.join("m315.hmm"), nth_model(&dna, 5)).unwrap();
    w
}

fn mmhm(dir: &Path, args: &[&str], stdin: Option<&[u8]>) -> Output {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmhm"));
    c.current_dir(dir)
        .env("MM_LOG", "quiet")
        .env_remove("MM_NO_PROVENANCE")
        .arg("hmmalign")
        .args(args)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    match stdin {
        Some(input) => {
            c.stdin(Stdio::piped());
            let mut child = c.spawn().unwrap();
            // a run that refuses its arguments exits without reading stdin, and the write may
            // then meet a closed pipe (timing-dependent; seen once on CI): that is not an error
            match child.stdin.take().unwrap().write_all(input) {
                Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe => {}
                r => r.unwrap(),
            }
            child.wait_with_output().unwrap()
        }
        None => c.stdin(Stdio::null()).output().unwrap(),
    }
}

/// The golden cases: (`HMM SEQS OPTS`, HMMER's output).
fn cases() -> Vec<(String, String)> {
    let text = std::fs::read_to_string(data().join("ref/hmmalign.txt")).unwrap();
    let mut out: Vec<(String, String)> = Vec::new();
    for line in text.split_inclusive('\n') {
        if let Some(c) = line.strip_prefix("== ") {
            out.push((c.trim_end().to_string(), String::new()));
        } else {
            out.last_mut().unwrap().1.push_str(line);
        }
    }
    out
}

fn case_args(c: &str) -> Vec<&str> {
    let t: Vec<&str> = c.split_whitespace().collect();
    let mut args: Vec<&str> = t[2..].to_vec();
    args.push(t[0]);
    args.push(t[1]);
    args
}

#[test]
fn goldens_byte_identical() {
    let w = workdir("goldens");
    let cases = cases();
    assert!(cases.len() >= 35);
    let mut bad = Vec::new();
    for (c, want) in &cases {
        for cpu in ["1", "3"] {
            let mut args = case_args(c);
            args.extend(["--cpu", cpu]);
            let o = mmhm(&w, &args, None);
            assert!(
                o.status.success(),
                "{c}: {}",
                String::from_utf8_lossy(&o.stderr)
            );
            if o.stdout != want.as_bytes() {
                bad.push(format!("{c} (--cpu {cpu})"));
            }
        }
    }
    assert!(bad.is_empty(), "differ from HMMER: {bad:#?}");
}

#[test]
fn stdin_inputs_and_output_file() {
    let w = workdir("stdin");
    let cases = cases();
    let want = &cases
        .iter()
        .find(|(c, _)| c == "globins4.hmm globins8.fa")
        .unwrap()
        .1;
    let seqs = std::fs::read(w.join("globins8.fa")).unwrap();
    let hmm = std::fs::read(w.join("globins4.hmm")).unwrap();
    let o = mmhm(&w, &["globins4.hmm", "-"], Some(&seqs));
    assert!(o.status.success());
    assert_eq!(String::from_utf8_lossy(&o.stdout), *want);
    let o = mmhm(&w, &["-", "globins8.fa"], Some(&hmm));
    assert!(o.status.success());
    assert_eq!(String::from_utf8_lossy(&o.stdout), *want);

    // gzip and CRLF line ends: HMMER reads both and aligns the same (checked by hand)
    let mut z = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    z.write_all(&seqs).unwrap();
    std::fs::write(w.join("g8.fa.gz"), z.finish().unwrap()).unwrap();
    let crlf = String::from_utf8(seqs.clone())
        .unwrap()
        .replace('\n', "\r\n");
    std::fs::write(w.join("crlf.fa"), crlf).unwrap();
    for f in ["g8.fa.gz", "crlf.fa"] {
        let o = mmhm(&w, &["globins4.hmm", f], None);
        assert!(o.status.success(), "{f}");
        assert_eq!(String::from_utf8_lossy(&o.stdout), *want, "{f}");
    }

    // -v says how many sequences took the generic route (fn3_tandem.fa's three tandem copies)
    let o = Command::new(env!("CARGO_BIN_EXE_mmhm"))
        .current_dir(&w)
        .env_remove("MM_LOG")
        .args(["hmmalign", "-v", "fn3.hmm", "fn3_tandem.fa"])
        .output()
        .unwrap();
    assert!(o.status.success());
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(e.contains("3 sequences by the generic route"), "{e}");

    // -o FILE: the provenance line follows the Stockholm header (a comment to Stockholm readers)
    let o = mmhm(&w, &["-o", "out.sto", "globins4.hmm", "globins8.fa"], None);
    assert!(o.status.success());
    assert!(o.stdout.is_empty());
    let got = std::fs::read_to_string(w.join("out.sto")).unwrap();
    let mut lines = got.split_inclusive('\n');
    assert_eq!(lines.next(), Some("# STOCKHOLM 1.0\n"));
    assert!(lines.next().unwrap().starts_with("#mm {\"tool\":\"mmhm\""));
    let rest: String = lines.collect();
    assert_eq!(format!("# STOCKHOLM 1.0\n{rest}"), *want);
    let o = mmhm(
        &w,
        &[
            "--no-provenance",
            "-o",
            "out2.sto",
            "globins4.hmm",
            "globins8.fa",
        ],
        None,
    );
    assert!(o.status.success());
    assert_eq!(std::fs::read_to_string(w.join("out2.sto")).unwrap(), *want);
    // formats without comments never get it
    let o = mmhm(
        &w,
        &[
            "--outformat",
            "afa",
            "-o",
            "out.afa",
            "globins4.hmm",
            "globins8.fa",
        ],
        None,
    );
    assert!(o.status.success());
    assert!(
        std::fs::read_to_string(w.join("out.afa"))
            .unwrap()
            .starts_with('>')
    );
    // --informat fasta, any case, is what is read anyway
    let o = mmhm(
        &w,
        &["--informat", "FASTA", "globins4.hmm", "globins8.fa"],
        None,
    );
    assert!(o.status.success());
    assert_eq!(String::from_utf8_lossy(&o.stdout), *want);
    // the last of --amino/--dna/--rna counts, as HMMER's toggles
    let o = mmhm(
        &w,
        &["--dna", "--amino", "globins4.hmm", "globins8.fa"],
        None,
    );
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
}

fn fails(w: &Path, args: &[&str], stdin: Option<&[u8]>, msg: &str) {
    let o = mmhm(w, args, stdin);
    assert!(!o.status.success(), "{args:?} should fail");
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(e.contains(msg), "{args:?}: {e:?} lacks {msg:?}");
}

#[test]
fn refusals_and_errors() {
    let w = workdir("errors");
    let two = [
        std::fs::read(w.join("globins4.hmm")).unwrap(),
        std::fs::read(w.join("fn3.hmm")).unwrap(),
    ]
    .concat();
    std::fs::write(w.join("two.hmm"), two).unwrap();
    std::fs::write(w.join("empty.fa"), "").unwrap();
    std::fs::write(w.join("blank.fa"), "\n\n").unwrap();
    std::fs::write(w.join("gap.fa"), ">g\nVLS-DAEW\n").unwrap();
    std::fs::write(w.join("stops.fa"), ">s\n*****\n").unwrap();
    // a probability below FLT_MIN (field 90): HMMER computes with it as a subnormal float
    let tiny = std::fs::read_to_string(w.join("MADE1.hmm"))
        .unwrap()
        .replacen("0.03960  3.94183  3.94183", "0.03960 90.00000  3.94183", 1);
    std::fs::write(w.join("tiny.hmm"), tiny).unwrap();

    let seqs = std::fs::read(w.join("globins8.fa")).unwrap();
    fails(&w, &["-", "-"], Some(&seqs), "may be '-'");
    fails(
        &w,
        &["two.hmm", "globins8.fa"],
        None,
        "does not contain just one HMM",
    );
    fails(&w, &["empty.fa", "globins8.fa"], None, "No HMM data found");
    fails(
        &w,
        &["globins4.hmm", "empty.fa"],
        None,
        "empty or misformatted",
    );
    // HMMER aborts here (a zero-size allocation); mmhm says what is wrong
    fails(
        &w,
        &["globins4.hmm", "blank.fa"],
        None,
        "empty or misformatted",
    );
    fails(&w, &["globins4.hmm", "gap.fa"], None, "illegal character");
    // HMMER aborts with this message (an uncaught exception in fwdback.c)
    fails(
        &w,
        &["globins4.hmm", "stops.fa"],
        None,
        "forward score underflow (is 0.0)",
    );
    fails(
        &w,
        &["--amino", "MADE1.hmm", "made1_emit.fa"],
        None,
        "not in the expected amino alphabet",
    );
    fails(
        &w,
        &["--rna", "MADE1.hmm", "made1_emit.fa"],
        None,
        "not in the expected RNA alphabet",
    );
    fails(
        &w,
        &["--outformat", "nexus", "globins4.hmm", "globins8.fa"],
        None,
        "nexus is not a recognized output MSA file format",
    );
    fails(
        &w,
        &["--informat", "nonsense", "globins4.hmm", "globins8.fa"],
        None,
        "nonsense is not a recognized input sequence file format",
    );
    fails(
        &w,
        &["--informat", "genbank", "globins4.hmm", "globins8.fa"],
        None,
        "reads FASTA sequence files only",
    );
    fails(
        &w,
        &["--mapali", "x.sto", "globins4.hmm", "globins8.fa"],
        None,
        "--mapali is not offered",
    );
    fails(
        &w,
        &["tiny.hmm", "made1_emit.fa"],
        None,
        "probability field 90.00000",
    );
}
