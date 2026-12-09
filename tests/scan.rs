//! hmmscan against HMMER 3.4's golden tables (`tests/data/scan_cases.tsv`, made by
//! `tests/data/regen_scan.sh`): through the library at several thread counts and in blocks of
//! queries, and through the binary at `--cpu 0, 1, 3, 8`; and hmmscan's errors. Byte for byte
//! apart from the three trailer lines that vary between HMMER runs too.

use std::path::{Path, PathBuf};
use std::process::Command;

use mmhm::pipeline::scan::{ScanDb, Scanned};
use mmhm::pipeline::{Cutoff, Options, Thresh};
use mmhm::seqfile::{Seq, read_fasta};
use mmhm::tblout::{self, Query};

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

/// The table without the trailer lines that vary between runs.
fn stable(text: &str) -> Vec<String> {
    text.lines()
        .filter(|l| {
            !(l.starts_with("# Option settings:")
                || l.starts_with("# Current dir:")
                || l.starts_with("# Date:"))
        })
        .map(String::from)
        .collect()
}

struct Case {
    name: String,
    fails: bool,
    args: Vec<String>,
}

fn cases() -> Vec<Case> {
    let text = std::fs::read_to_string(data().join("scan_cases.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            Case {
                name: c[0].to_string(),
                fails: c[1] == "fail",
                args: c[2].split_whitespace().map(String::from).collect(),
            }
        })
        .collect()
}

/// hmmscan's options as the cases use them; returns (options, database, queries).
fn parse(args: &[String]) -> (Options, String, String) {
    let mut o = Options::default();
    let mut pos = Vec::new();
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut val = || it.next().unwrap().parse::<f64>().unwrap();
        match a.as_str() {
            "-E" => o.rep = Thresh::E(val()),
            "-T" => o.rep = Thresh::T(val()),
            "--domE" => o.domrep = Thresh::E(val()),
            "--domT" => o.domrep = Thresh::T(val()),
            "--incE" => o.inc = Thresh::E(val()),
            "--incT" => o.inc = Thresh::T(val()),
            "--incdomE" => o.incdom = Thresh::E(val()),
            "--incdomT" => o.incdom = Thresh::T(val()),
            "-Z" => o.z = Some(val()),
            "--domZ" => o.dom_z = Some(val()),
            "--max" => o.max = true,
            "--nobias" => o.nobias = true,
            "--nonull2" => o.nonull2 = true,
            "--cut_ga" => o.cutoff = Some(Cutoff::Ga),
            "--cut_tc" => o.cutoff = Some(Cutoff::Tc),
            "--cut_nc" => o.cutoff = Some(Cutoff::Nc),
            _ if a.starts_with('-') => panic!("option {a} not handled"),
            _ => pos.push(a.clone()),
        }
    }
    assert_eq!(pos.len(), 2);
    (o, pos[0].clone(), pos[1].clone())
}

/// The tables of `res` (results of the first queries of `seqs`), as hmmscan writes them; the
/// trailer only if the run ended well.
fn tables(seqs: &[Seq], res: &Scanned, db: &str, qf: &str) -> (String, String) {
    let (mut tbl, mut dom) = (Vec::new(), Vec::new());
    for (i, (sq, r)) in seqs.iter().zip(&res.results).enumerate() {
        let q = Query {
            name: &sq.name,
            acc: None,
        };
        tblout::targets(&mut tbl, &q, r, i == 0).unwrap();
        tblout::domains(&mut dom, &q, r, i == 0).unwrap();
    }
    if res.err.is_none() {
        for o in [&mut tbl, &mut dom] {
            tblout::tail_scan(o, "hmmscan", qf, db, "-", "-", "-").unwrap();
        }
    }
    (
        String::from_utf8(tbl).unwrap(),
        String::from_utf8(dom).unwrap(),
    )
}

fn golden(name: &str, ext: &str) -> String {
    std::fs::read_to_string(data().join("golden").join(format!("{name}.{ext}"))).unwrap()
}

/// The first line that differs, if any.
fn first_diff(got: &str, want: &str) -> Option<String> {
    let (g, w) = (stable(got), stable(want));
    (0..g.len().max(w.len()))
        .find(|&i| g.get(i) != w.get(i))
        .map(|i| {
            format!(
                "line {}:\n  mmhm:  {:?}\n  HMMER: {:?}",
                i + 1,
                g.get(i).map_or("<missing>", |s| s.as_str()),
                w.get(i).map_or("<missing>", |s| s.as_str())
            )
        })
}

/// Runs `f` on a rayon pool of `n` threads.
fn on_pool<T: Send>(n: usize, f: impl FnOnce() -> T + Send) -> T {
    rayon::ThreadPoolBuilder::new()
        .num_threads(n)
        .build()
        .unwrap()
        .install(f)
}

/// Scans `seqs` in blocks of `block` queries, as the binary streams them, up to the first
/// failure.
fn scan_blocks(db: &mut ScanDb, seqs: &[Seq], block: usize) -> Scanned {
    let mut all = Scanned {
        results: Vec::new(),
        err: None,
    };
    for part in seqs.chunks(block) {
        let s = db.scan(part);
        all.results.extend(s.results);
        if s.err.is_some() {
            all.err = s.err;
            break;
        }
    }
    all
}

#[test]
fn hmmscan_tables_match_hmmer() {
    let mut fails = Vec::new();
    let (mut nrun, mut nlines) = (0, 0);
    for c in cases() {
        let (opts, dbf, qf) = parse(&c.args);
        let seqs = read_fasta(data().join(&qf).to_str().unwrap(), mmhm::Alphabet::Amino).unwrap();
        let (want_t, want_d) = (golden(&c.name, "tbl"), golden(&c.name, "domtbl"));
        nlines += stable(&want_t).len() + stable(&want_d).len();
        // threads x query blocks (the whole file, or a few at a time)
        for (nt, block) in [
            (1, usize::MAX),
            (3, usize::MAX),
            (8, usize::MAX),
            (4, 3),
            (2, 1),
        ] {
            let res = on_pool(nt, || {
                let mut db = ScanDb::read(data().join(&dbf).to_str().unwrap(), &opts).unwrap();
                scan_blocks(&mut db, &seqs, block)
            });
            assert_eq!(
                res.err.is_some(),
                c.fails,
                "{}: failure expected or not",
                c.name
            );
            let (t, d) = tables(&seqs, &res, &dbf, &qf);
            for (ext, got, want) in [("tbl", &t, &want_t), ("domtbl", &d, &want_d)] {
                if let Some(e) = first_diff(got, want) {
                    fails.push(format!(
                        "{}.{ext} ({nt} threads, blocks of {block}) {e}",
                        c.name
                    ));
                }
            }
            nrun += 1;
        }
    }
    assert!(nrun >= 19 * 5, "only {nrun} runs");
    assert!(
        fails.is_empty(),
        "{} tables differ:\n{}",
        fails.len(),
        fails.join("\n")
    );
    eprintln!("{nrun} runs, {nlines} golden lines identical in each");
}

#[test]
fn hmmscan_cli_matches_golden_at_any_thread_count() {
    let out = Path::new(env!("CARGO_TARGET_TMPDIR")).join("cli_scan_golden");
    let _ = std::fs::remove_dir_all(&out);
    std::fs::create_dir_all(&out).unwrap();
    let mut n = 0;
    for c in cases() {
        for cpu in ["0", "1", "3", "8"] {
            let (t, d) = (
                out.join(format!("{}.{cpu}.tbl", c.name)),
                out.join(format!("{}.{cpu}.domtbl", c.name)),
            );
            let r = Command::new(env!("CARGO_BIN_EXE_mmhm"))
                .current_dir(data())
                .env("MM_NO_PROVENANCE", "1")
                .arg("hmmscan")
                .args(["--cpu", cpu, "-o", "/dev/null", "--tblout"])
                .arg(&t)
                .arg("--domtblout")
                .arg(&d)
                .args(&c.args)
                .output()
                .unwrap();
            let err = String::from_utf8_lossy(&r.stderr);
            assert_eq!(
                !r.status.success(),
                c.fails,
                "{} --cpu {cpu}: {err}",
                c.name
            );
            if c.fails {
                assert!(
                    err.contains("GA bit thresholds unavailable on model globins4"),
                    "{}: {err}",
                    c.name
                );
            }
            for (got, ext) in [(&t, "tbl"), (&d, "domtbl")] {
                let want = golden(&c.name, ext);
                let got = std::fs::read_to_string(got).unwrap();
                assert_eq!(stable(&got), stable(&want), "{}.{ext} --cpu {cpu}", c.name);
                if !c.fails {
                    assert!(got.lines().any(|l| l.starts_with("# Option settings: ")));
                    assert!(got.ends_with("# [ok]\n"));
                }
            }
            n += 1;
        }
    }
    assert!(n >= 19 * 4, "{n} runs");
    let _ = std::fs::remove_dir_all(&out);
}

fn run(dir: &Path, args: &[&str]) -> (bool, String, String) {
    let r = Command::new(env!("CARGO_BIN_EXE_mmhm"))
        .current_dir(dir)
        .env("MM_NO_PROVENANCE", "1")
        .arg("hmmscan")
        .args(args)
        .output()
        .unwrap();
    (
        r.status.success(),
        String::from_utf8_lossy(&r.stdout).into_owned(),
        String::from_utf8_lossy(&r.stderr).into_owned(),
    )
}

#[test]
fn hmmscan_errors() {
    let d = data();
    let tmp = Path::new(env!("CARGO_TARGET_TMPDIR")).join("scan_errors");
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).unwrap();
    let db = d.join("models/mixed_protein.hmm");
    let db = db.to_str().unwrap();
    let q = d.join("seqs/globins45.fa");
    let q = q.to_str().unwrap();

    // HMMER's options that write what mmhm doesn't
    for a in [["-A", "x.sto"], ["--pfamtblout", "x.tbl"]] {
        let (ok, _, err) = run(&tmp, &[a[0], a[1], db, q]);
        assert!(!ok && err.contains("not supported"), "{a:?}: {err}");
    }
    let (ok, _, err) = run(&tmp, &["--qformat", "embl", db, q]);
    assert!(!ok && err.contains("only fasta"), "{err}");
    let (ok, _, err) = run(&tmp, &["--cut_ga", "-E", "1", db, q]);
    assert!(!ok && err.contains("cannot be used with"), "{err}");

    // a database of two alphabets (hmmpress refuses it): the reader's error, before any output
    let mixed = tmp.join("two_alphabets.hmm");
    let mut text = std::fs::read(d.join("models/fn3.hmm")).unwrap();
    text.extend(std::fs::read(d.join("models/MADE1.hmm")).unwrap());
    std::fs::write(&mixed, text).unwrap();
    let (ok, _, err) = run(&tmp, &["--tblout", "mixed.tbl", mixed.to_str().unwrap(), q]);
    assert!(!ok && err.contains("alphabet type mismatch"), "{err}");
    assert!(!tmp.join("mixed.tbl").exists());

    // no models; a missing file
    let empty = tmp.join("empty.hmm");
    std::fs::write(&empty, "").unwrap();
    let (ok, _, err) = run(&tmp, &[empty.to_str().unwrap(), q]);
    assert!(!ok && err.contains("no models"), "{err}");
    let (ok, _, _) = run(&tmp, &["no_such.hmm", q]);
    assert!(!ok);

    // no queries: only the trailers
    let none = tmp.join("none.fa");
    std::fs::write(&none, "").unwrap();
    let (ok, _, err) = run(&tmp, &["--tblout", "none.tbl", db, none.to_str().unwrap()]);
    assert!(ok, "{err}");
    let t = std::fs::read_to_string(tmp.join("none.tbl")).unwrap();
    assert!(t.starts_with("#\n# Program:         hmmscan\n"), "{t}");
    assert!(t.contains("# Pipeline mode:   SCAN\n"));

    // a query over 100K residues stops the run, as in HMMER's pipeline
    let long = tmp.join("long.fa");
    std::fs::write(
        &long,
        format!(
            ">short\nACDEFGHIKLMNPQRSTVWY\n>long\n{}\n",
            "A".repeat(100_001)
        ),
    )
    .unwrap();
    let (ok, _, err) = run(&tmp, &["--tblout", "long.tbl", db, long.to_str().unwrap()]);
    assert!(
        !ok && err.contains("Target sequence length > 100K"),
        "{err}"
    );

    // a broken query: the ones before it are written, then the error
    let broken = tmp.join("broken.fa");
    let mut text = std::fs::read_to_string(d.join("seqs/globins45.fa")).unwrap();
    text.push_str(">bad\nACDE1FG\n");
    std::fs::write(&broken, text).unwrap();
    let (ok, _, err) = run(
        &tmp,
        &["--tblout", "broken.tbl", db, broken.to_str().unwrap()],
    );
    assert!(!ok, "{err}");
    let t = std::fs::read_to_string(tmp.join("broken.tbl")).unwrap();
    let want = std::fs::read_to_string(d.join("golden/s02_mixed_globins.tbl")).unwrap();
    let rows = |s: &str| s.lines().filter(|l| !l.starts_with('#')).count();
    assert_eq!(rows(&t), rows(&want), "{err}");
    let _ = std::fs::remove_dir_all(&tmp);
}

#[test]
fn hmmscan_summary_counts_models() {
    let d = data();
    let (ok, out, err) = run(
        &d,
        &[
            "--cpu",
            "3",
            "models/mixed_protein.hmm",
            "seqs/7LESS_DROME.fa",
        ],
    );
    assert!(ok, "{err}");
    // 8 models of 149 + 86 + 260 + 71 + 143 + 20 + 1 + 5 nodes
    assert!(
        out.starts_with("7LESS_DROME\tL=2554\tmodels=8\tnodes=735\t"),
        "{out}"
    );
}
