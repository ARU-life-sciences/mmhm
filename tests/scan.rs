//! hmmscan against HMMER 3.4's golden tables (`tests/data/scan_cases.tsv`, made by
//! `tests/data/regen_scan.sh`): through the library at several thread counts and in blocks of
//! queries, and through the binary at `--cpu 0, 1, 3, 8`; and hmmscan's errors. Byte for byte
//! apart from the three trailer lines that vary between HMMER runs too.

use std::path::{Path, PathBuf};
use std::process::Command;

use mmhm::pipeline::scan::{ScanDb, Scanned, Streaming};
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

/// A folder laid out as tests/data for the cases' databases (copied, each pressed) and queries
/// (a link), so that a scan run there names them as the goldens do.
fn pressed_copy(name: &str) -> PathBuf {
    let w = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&w);
    std::fs::create_dir_all(&w).unwrap();
    std::os::unix::fs::symlink(data().join("seqs"), w.join("seqs")).unwrap();
    for c in cases() {
        let (_, dbf, _) = parse(&c.args);
        let to = w.join(&dbf);
        if !to.exists() {
            std::fs::create_dir_all(to.parent().unwrap()).unwrap();
            std::fs::copy(data().join(&dbf), &to).unwrap();
            mmhm::press::press(to.to_str().unwrap(), false).unwrap();
        }
    }
    w
}

/// Runs the binary's hmmscan in `dir` on case `c`, quiet (so stderr holds only warnings and
/// errors); returns (status ok, tbl, domtbl, stderr).
fn cli_scan(dir: &Path, c: &Case, cpu: &str, extra: &[&str]) -> (bool, String, String, String) {
    cli_scan_env(dir, c, cpu, extra, "auto")
}

/// [`cli_scan`] with `MMHM_SCAN_STREAM` set to `stream`.
fn cli_scan_env(
    dir: &Path,
    c: &Case,
    cpu: &str,
    extra: &[&str],
    stream: &str,
) -> (bool, String, String, String) {
    let (t, d) = (
        dir.join(format!("{}.{cpu}.tbl", c.name)),
        dir.join(format!("{}.{cpu}.domtbl", c.name)),
    );
    let r = Command::new(env!("CARGO_BIN_EXE_mmhm"))
        .current_dir(dir)
        .env("MMHM_SCAN_STREAM", stream)
        .env("MM_NO_PROVENANCE", "1")
        .env("MM_LOG", "quiet")
        .arg("hmmscan")
        .args(["--cpu", cpu, "-o", "/dev/null", "--tblout"])
        .arg(&t)
        .arg("--domtblout")
        .arg(&d)
        .args(extra)
        .args(&c.args)
        .output()
        .unwrap();
    (
        r.status.success(),
        std::fs::read_to_string(&t).unwrap(),
        std::fs::read_to_string(&d).unwrap(),
        String::from_utf8_lossy(&r.stderr).into_owned(),
    )
}

#[test]
fn hmmscan_from_the_cache_matches_hmmer() {
    let w = pressed_copy("scan_cached_golden");
    let (mut nlib, mut ncli) = (0, 0);
    for c in cases() {
        let (opts, dbf, qf) = parse(&c.args);
        let seqs = read_fasta(data().join(&qf).to_str().unwrap(), mmhm::Alphabet::Amino).unwrap();
        let (want_t, want_d) = (golden(&c.name, "tbl"), golden(&c.name, "domtbl"));
        for (nt, block) in [(1, usize::MAX), (3, usize::MAX), (8, 2)] {
            let res = on_pool(nt, || {
                let (mut db, from) =
                    ScanDb::open(w.join(&dbf).to_str().unwrap(), &opts, true).unwrap();
                assert_eq!(from, mmhm::press::LoadedFrom::Cache, "{}", c.name);
                scan_blocks(&mut db, &seqs, block)
            });
            assert_eq!(res.err.is_some(), c.fails, "{}", c.name);
            let (t, d) = tables(&seqs, &res, &dbf, &qf);
            assert_eq!(first_diff(&t, &want_t), None, "{}.tbl {nt} threads", c.name);
            assert_eq!(
                first_diff(&d, &want_d),
                None,
                "{}.domtbl {nt} threads",
                c.name
            );
            nlib += 1;
        }
        for cpu in ["0", "3", "8"] {
            let (ok, t, d, err) = cli_scan(&w, &c, cpu, &[]);
            assert_eq!(!ok, c.fails, "{} --cpu {cpu}: {err}", c.name);
            assert!(!err.contains("warning"), "{}: {err}", c.name);
            assert_eq!(stable(&t), stable(&want_t), "{}.tbl --cpu {cpu}", c.name);
            assert_eq!(stable(&d), stable(&want_d), "{}.domtbl --cpu {cpu}", c.name);
            ncli += 1;
        }
    }
    eprintln!("{nlib} library and {ncli} binary runs from the cache identical");
}

fn flip_byte(p: &Path, at: u64) {
    use std::io::{Read, Seek, SeekFrom, Write};
    let mut f = std::fs::OpenOptions::new()
        .read(true)
        .write(true)
        .open(p)
        .unwrap();
    let mut b = [0u8];
    f.seek(SeekFrom::Start(at)).unwrap();
    f.read_exact(&mut b).unwrap();
    f.seek(SeekFrom::Start(at)).unwrap();
    f.write_all(&[b[0] ^ 0x01]).unwrap();
}

fn append(p: &Path, b: &[u8]) {
    use std::io::Write;
    let mut f = std::fs::OpenOptions::new().append(true).open(p).unwrap();
    f.write_all(b).unwrap();
}

/// Every way a cache can be unusable: the binary warns once, parses the text, and writes
/// HMMER's tables; `--no-cache` doesn't look at the cache.
#[test]
fn stale_or_damaged_cache_falls_back_to_the_text() {
    use std::io::{Seek, SeekFrom, Write};
    let c = cases()
        .into_iter()
        .find(|c| c.name == "s11_pfam12")
        .unwrap();
    let (want_t, want_d) = (golden(&c.name, "tbl"), golden(&c.name, "domtbl"));
    let warning = "warning: cache scan/pfam12.hmm.mmhm is out of date or unreadable; \
                   parsing scan/pfam12.hmm; rerun mmhm hmmpress -f";
    // each takes the source and its cache
    type Spoil = fn(&Path, &Path);
    let spoils: [(&str, Spoil); 8] = [
        ("source one byte longer", |src, _| append(src, b"\n")),
        ("source touched", |src, _| {
            let f = std::fs::OpenOptions::new().write(true).open(src).unwrap();
            let t = f.metadata().unwrap().modified().unwrap();
            f.set_modified(t + std::time::Duration::from_secs(1))
                .unwrap();
        }),
        (
            "a byte of the source changed, size and mtime kept",
            |src, _| {
                // the first model's DATE line: "Tue" -> "Tud" (no field the tables show)
                let t = std::fs::metadata(src).unwrap().modified().unwrap();
                let text = std::fs::read(src).unwrap();
                let at = text.windows(9).position(|x| x == b"DATE  Tue").unwrap() + 8;
                let mut f = std::fs::OpenOptions::new().write(true).open(src).unwrap();
                f.seek(SeekFrom::Start(at as u64)).unwrap();
                f.write_all(b"d").unwrap();
                f.set_modified(t).unwrap();
            },
        ),
        ("cache cut short", |_, cache| {
            let n = std::fs::metadata(cache).unwrap().len();
            std::fs::OpenOptions::new()
                .write(true)
                .open(cache)
                .unwrap()
                .set_len(n / 2)
                .unwrap();
        }),
        ("a byte of the cache's header flipped", |_, cache| {
            flip_byte(cache, 50)
        }),
        ("a byte of a model's record flipped", |_, cache| {
            let n = std::fs::metadata(cache).unwrap().len();
            flip_byte(cache, n / 2)
        }),
        ("cache one byte longer", |_, cache| append(cache, b"\0")),
        ("a byte of the index of records flipped", |_, cache| {
            let n = std::fs::metadata(cache).unwrap().len();
            flip_byte(cache, n - 20)
        }),
    ];
    for (what, spoil) in spoils {
        let w = pressed_copy("scan_stale_cache");
        spoil(&w.join("scan/pfam12.hmm"), &w.join("scan/pfam12.hmm.mmhm"));
        let (ok, t, d, err) = cli_scan(&w, &c, "3", &[]);
        assert!(ok, "{what}: {err}");
        assert_eq!(err.matches(warning).count(), 1, "{what}: {err}");
        assert_eq!(err.lines().count(), 1, "{what}: {err}");
        assert_eq!(stable(&t), stable(&want_t), "{what}: tbl");
        assert_eq!(stable(&d), stable(&want_d), "{what}: domtbl");
        let (db, from) = ScanDb::open(
            w.join("scan/pfam12.hmm").to_str().unwrap(),
            &parse(&c.args).0,
            true,
        )
        .unwrap();
        assert_eq!(from, mmhm::press::LoadedFrom::StaleCache, "{what}");
        assert_eq!(db.len(), 12, "{what}");
        // --no-cache: the text, no warning
        let (ok, t, _, err) = cli_scan(&w, &c, "3", &["--no-cache"]);
        assert!(ok && err.is_empty(), "{what} --no-cache: {err}");
        assert_eq!(stable(&t), stable(&want_t), "{what}: --no-cache tbl");
    }
}

/// Regression for the reused load buffers (2026-12-10): models read from a cache decode their
/// byte and word scores into buffers a task reuses from one model to the next (800 nodes,
/// then 149, ..., 1, 5, 500, ...). Each must be configured exactly as from the text: the same
/// names, thresholds, composition and profile, and the same MSV and Viterbi filter scores on
/// residues of every kind.
#[test]
fn cache_load_reusing_buffers_matches_the_text() {
    let w = Path::new(env!("CARGO_TARGET_TMPDIR")).join("scan_scratch_reuse");
    let _ = std::fs::remove_dir_all(&w);
    std::fs::create_dir_all(&w).unwrap();
    let db = w.join("mixed.hmm");
    let parts = [
        "models/te_hat42.hmm",
        "models/mixed_protein.hmm",
        "models/AATase.hmm",
        "scan/pfam12.hmm",
        "models/RRM_1.3e.hmm",
        "models/fn3.hmm",
        "models/te_hat42.hmm",
        "models/globins4.hmm",
    ];
    let text: String = parts
        .iter()
        .map(|f| std::fs::read_to_string(data().join(f)).unwrap())
        .collect();
    std::fs::write(&db, text).unwrap();
    let db = db.to_str().unwrap();
    mmhm::press::press(db, false).unwrap();

    // the scan queries, and random sequences over every residue letter
    let mut seqs: Vec<Vec<u8>> = read_fasta(
        data().join("seqs/scan_query.fa").to_str().unwrap(),
        mmhm::Alphabet::Amino,
    )
    .unwrap()
    .into_iter()
    .map(|s| s.dsq)
    .collect();
    let letters = b"ACDEFGHIKLMNPQRSTVWYBJZOUX";
    let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
    for len in [1, 2, 7, 31, 64, 150, 333, 900] {
        let t: Vec<u8> = (0..len)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                letters[(x % letters.len() as u64) as usize]
            })
            .collect();
        let mut dsq = Vec::new();
        mmhm::Alphabet::Amino.digitize_fasta(&t, &mut dsq).unwrap();
        seqs.push(dsq);
    }

    let mut n = 0;
    for opts in [
        Options::default(),
        Options {
            cutoff: Some(Cutoff::Ga),
            ..Options::default()
        },
    ] {
        let text = ScanDb::read(db, &opts).unwrap();
        for nt in [1, 4] {
            let (cached, from) = on_pool(nt, || ScanDb::open(db, &opts, true).unwrap());
            assert_eq!(from, mmhm::press::LoadedFrom::Cache);
            assert_eq!(cached.len(), text.len());
            for (a, b) in cached.models().iter().zip(text.models()) {
                assert_eq!(
                    a.fingerprint(&seqs),
                    b.fingerprint(&seqs),
                    "{} ({} nodes), {nt} threads",
                    b.name,
                    b.m
                );
                n += 1;
            }
        }
    }
    assert!(n >= 4 * 25, "{n} models compared");
    let _ = std::fs::remove_dir_all(&w);
}

/// Streaming (2026-12-27): a large database's models are read from its cache a batch at a
/// time for each block of queries. Every case through the library with one model to a batch,
/// a few, and the whole database in one, at 1, 3 and 8 threads and in blocks of queries (a
/// failure, and the hits before it, can then come in any batch); and through the binary with
/// `MMHM_SCAN_STREAM=always`. A small cache isn't streamed unless asked.
#[test]
fn hmmscan_streamed_from_the_cache_matches_hmmer() {
    let w = pressed_copy("scan_streamed_golden");
    let (mut nlib, mut ncli) = (0, 0);
    for c in cases() {
        let (opts, dbf, qf) = parse(&c.args);
        let path = w.join(&dbf);
        let path = path.to_str().unwrap();
        let seqs = read_fasta(data().join(&qf).to_str().unwrap(), mmhm::Alphabet::Amino).unwrap();
        let (want_t, want_d) = (golden(&c.name, "tbl"), golden(&c.name, "domtbl"));
        let (db, _) = ScanDb::open_with(path, &opts, true, Streaming::Auto).unwrap();
        assert!(!db.streamed(), "{}: a small cache streamed", c.name);
        for (batch, nt, block) in [
            (1, 1, usize::MAX),
            (1, 3, 2),
            (1, 8, usize::MAX),
            (300_000, 4, 1),
            (32 << 20, 3, usize::MAX),
        ] {
            let res = on_pool(nt, || {
                let (mut db, from) =
                    ScanDb::open_with(path, &opts, true, Streaming::Always(batch)).unwrap();
                assert_eq!(from, mmhm::press::LoadedFrom::Cache, "{}", c.name);
                assert!(db.streamed() && db.models().is_empty(), "{}", c.name);
                scan_blocks(&mut db, &seqs, block)
            });
            assert_eq!(res.err.is_some(), c.fails, "{}", c.name);
            let (t, d) = tables(&seqs, &res, &dbf, &qf);
            let what = format!(
                "{} batches of {batch} bytes, {nt} threads, blocks of {block}",
                c.name
            );
            assert_eq!(first_diff(&t, &want_t), None, "{what}: tbl");
            assert_eq!(first_diff(&d, &want_d), None, "{what}: domtbl");
            nlib += 1;
        }
        for cpu in ["0", "3"] {
            let (ok, t, d, err) = cli_scan_env(&w, &c, cpu, &[], "always");
            assert_eq!(!ok, c.fails, "{} --cpu {cpu}: {err}", c.name);
            assert!(!err.contains("warning"), "{}: {err}", c.name);
            assert_eq!(stable(&t), stable(&want_t), "{}.tbl --cpu {cpu}", c.name);
            assert_eq!(stable(&d), stable(&want_d), "{}.domtbl --cpu {cpu}", c.name);
            ncli += 1;
        }
    }
    assert!(nlib >= 19 * 5 && ncli >= 19 * 2, "{nlib} {ncli}");
    eprintln!("{nlib} library and {ncli} binary runs streamed from the cache identical");
}

/// A streamed cache with a damaged record, or a model without E-value parameters, does what a
/// held one does: the text is parsed, with one warning, before any output; the model fails.
#[test]
fn streamed_cache_damaged_or_unconfigurable() {
    let c = cases()
        .into_iter()
        .find(|c| c.name == "s11_pfam12")
        .unwrap();
    let (want_t, want_d) = (golden(&c.name, "tbl"), golden(&c.name, "domtbl"));
    let w = pressed_copy("scan_streamed_damaged");
    let cache = w.join("scan/pfam12.hmm.mmhm");
    let n = std::fs::metadata(&cache).unwrap().len();
    flip_byte(&cache, n / 2);
    let db = w.join("scan/pfam12.hmm");
    let (db, from) = ScanDb::open_with(
        db.to_str().unwrap(),
        &parse(&c.args).0,
        true,
        Streaming::Always(1),
    )
    .unwrap();
    assert_eq!(from, mmhm::press::LoadedFrom::StaleCache);
    assert!(!db.streamed());
    assert_eq!(db.len(), 12);
    let (ok, t, d, err) = cli_scan_env(&w, &c, "3", &[], "always");
    assert!(ok, "{err}");
    assert_eq!(err.lines().count(), 1, "{err}");
    assert!(err.contains("is out of date or unreadable"), "{err}");
    assert_eq!(stable(&t), stable(&want_t));
    assert_eq!(stable(&d), stable(&want_d));

    // the third model without its STATS lines (pressed as it is): the same error held or
    // streamed, from the cache or the text
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("scan_streamed_nostats");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let text = std::fs::read_to_string(data().join("scan/pfam12.hmm")).unwrap();
    let mut out = String::new();
    let mut nmodel = 0;
    for l in text.split_inclusive('\n') {
        if l.starts_with("HMMER3") {
            nmodel += 1;
        }
        if !(nmodel == 3 && l.starts_with("STATS LOCAL")) {
            out.push_str(l);
        }
    }
    let p = dir.join("nostats.hmm");
    std::fs::write(&p, out).unwrap();
    let p = p.to_str().unwrap();
    let held = ScanDb::read(p, &Options::default())
        .err()
        .unwrap()
        .to_string();
    assert!(held.contains("has no STATS LOCAL lines"), "{held}");
    mmhm::press::press(p, false).unwrap();
    for s in [Streaming::Never, Streaming::Always(1)] {
        let e = ScanDb::open_with(p, &Options::default(), true, s)
            .err()
            .unwrap()
            .to_string();
        assert_eq!(e, held, "{s:?}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
