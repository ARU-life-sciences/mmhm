//! The mmhm binary against HMMER 3.4's golden tables, at several thread counts, and its errors.

use std::path::{Path, PathBuf};
use std::process::Command;

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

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

fn tmpdir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn hmmsearch_cli_matches_golden_at_any_thread_count() {
    let cases = std::fs::read_to_string(data().join("cases.tsv")).unwrap();
    let out = tmpdir("cli_golden");
    let mut n = 0;
    for line in cases
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let c: Vec<&str> = line.split('\t').collect();
        if c[1] != "hmmsearch" {
            continue;
        }
        for cpu in ["0", "1", "3", "8"] {
            let (t, d) = (
                out.join(format!("{}.{cpu}.tbl", c[0])),
                out.join(format!("{}.{cpu}.domtbl", c[0])),
            );
            let r = Command::new(env!("CARGO_BIN_EXE_mmhm"))
                .current_dir(data())
                .env("MM_NO_PROVENANCE", "1")
                .arg("hmmsearch")
                .args(["--cpu", cpu, "-o", "/dev/null", "--tblout"])
                .arg(&t)
                .arg("--domtblout")
                .arg(&d)
                .args(c[2].split_whitespace())
                .output()
                .unwrap();
            assert!(
                r.status.success(),
                "{} --cpu {cpu}: {}",
                c[0],
                String::from_utf8_lossy(&r.stderr)
            );
            for (got, ext) in [(&t, "tbl"), (&d, "domtbl")] {
                let want =
                    std::fs::read_to_string(data().join("golden").join(format!("{}.{ext}", c[0])))
                        .unwrap();
                let got = std::fs::read_to_string(got).unwrap();
                assert_eq!(stable(&got), stable(&want), "{}.{ext} --cpu {cpu}", c[0]);
                // the trailer keeps HMMER's layout
                assert!(got.lines().any(|l| l.starts_with("# Option settings: ")));
                assert!(got.ends_with("# [ok]\n"));
            }
            n += 1;
        }
    }
    assert!(n >= 44, "{n} runs");
    let _ = std::fs::remove_dir_all(&out);
}

#[test]
fn nhmmer_cli_matches_golden_at_any_thread_count() {
    let cases = std::fs::read_to_string(data().join("cases.tsv")).unwrap();
    let out = tmpdir("cli_golden_nhmmer");
    let mut n = 0;
    for line in cases
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let c: Vec<&str> = line.split('\t').collect();
        if c[1] != "nhmmer" {
            continue;
        }
        for cpu in ["0", "1", "3", "8"] {
            let t = out.join(format!("{}.{cpu}.tbl", c[0]));
            let r = Command::new(env!("CARGO_BIN_EXE_mmhm"))
                .current_dir(data())
                .env("MM_NO_PROVENANCE", "1")
                .arg("nhmmer")
                .args(["--cpu", cpu, "-o", "/dev/null", "--tblout"])
                .arg(&t)
                .args(c[2].split_whitespace())
                .output()
                .unwrap();
            assert!(
                r.status.success(),
                "{} --cpu {cpu}: {}",
                c[0],
                String::from_utf8_lossy(&r.stderr)
            );
            let want = std::fs::read_to_string(data().join("golden").join(format!("{}.tbl", c[0])))
                .unwrap();
            let got = std::fs::read_to_string(&t).unwrap();
            assert_eq!(stable(&got), stable(&want), "{}.tbl --cpu {cpu}", c[0]);
            assert!(got.lines().any(|l| l.starts_with("# Option settings: ")));
            assert!(got.ends_with("# [ok]\n"));
            n += 1;
        }
    }
    assert!(n >= 24, "{n} runs");
    let _ = std::fs::remove_dir_all(&out);
}

#[test]
fn nhmmer_errors() {
    let (m, s) = ("models/MADE1.hmm", "seqs/dna_target.fa");
    let (ok, err) = run(&["nhmmer", "--rna", "-o", "/dev/null", m, s]);
    assert!(!ok && err.contains("Error reading hmm"), "{err}");
    let (ok, err) = run(&["nhmmer", "-o", "/dev/null", "models/globins4.hmm", s]);
    assert!(
        !ok && err.contains("Invalid alphabet type in query for nhmmer"),
        "{err}"
    );
    // The target's alphabet is guessed from the first 4000 residues of its first sequence, as
    // nhmmer does without --dna/--rna (an assembly that opens with telomeric repeats has no G
    // there, so HMMER refuses it: ddAilAlti1.1 does). Checked against HMMER 3.4 on 2026-12-08.
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let acgt: String = (0..600).map(|i| b"ACGT"[i * 7 % 4] as char).collect();
    for (name, first, want) in [
        ("g_at4000.fa", "CCCTAAA".repeat(571) + "GGG" + &acgt, None),
        (
            "g_past4000.fa",
            "CCCTAAA".repeat(572) + "GGG" + &acgt,
            Some("Unable to guess"),
        ),
        ("g_short.fa", "ACGTACGT".into(), Some("Unable to guess")),
        ("g_rna.fa", "ACGU".repeat(40), None),
        (
            "g_amino.fa",
            "MKVLAAGIVGLLLAQEPRSTWYHK".repeat(20),
            Some("Invalid alphabet type in target"),
        ),
    ] {
        let path = dir.join(name);
        std::fs::write(&path, format!(">a\n{first}\n>b\n{acgt}\n")).unwrap();
        let path = path.to_str().unwrap();
        let (ok, err) = run(&["nhmmer", "-o", "/dev/null", m, path]);
        match want {
            None => assert!(ok, "{name}: {err}"),
            Some(w) => assert!(!ok && err.contains(w), "{name}: {err}"),
        }
        if name == "g_past4000.fa" {
            let (ok, err) = run(&["nhmmer", "--dna", "-o", "/dev/null", m, path]);
            assert!(ok, "{name} --dna: {err}");
        }
    }
    let (ok, err) = run(&["nhmmer", "--w_length", "3", "-o", "/dev/null", m, s]);
    assert!(!ok && err.contains("Invalid window length"), "{err}");
    let (ok, err) = run(&["nhmmer", "--max", "--F1", "0.1", m, s]);
    assert!(!ok && err.contains("cannot be used"), "{err}");
    let (ok, err) = run(&["nhmmer", "--watson", "--crick", m, s]);
    assert!(!ok && err.contains("cannot be used"), "{err}");
    let (ok, err) = run(&["nhmmer", "--block_length", "1000", m, s]);
    assert!(!ok && err.contains("block_length"), "{err}");
    let (ok, err) = run(&["nhmmer", "--dfamtblout", "x.tbl", m, s]);
    assert!(!ok && err.contains("not supported"), "{err}");
    // as HMMER: MADE1 has no GA line
    let (ok, err) = run(&["nhmmer", "--cut_ga", "-o", "/dev/null", m, s]);
    assert!(
        !ok && err.contains("GA bit thresholds unavailable on model MADE1"),
        "{err}"
    );
}

fn run(args: &[&str]) -> (bool, String) {
    let r = Command::new(env!("CARGO_BIN_EXE_mmhm"))
        .current_dir(data())
        .env("MM_NO_PROVENANCE", "1")
        .args(args)
        .output()
        .unwrap();
    (
        r.status.success(),
        String::from_utf8_lossy(&r.stderr).into_owned(),
    )
}

#[test]
fn hmmsearch_errors() {
    // a model without GA lines
    let (ok, err) = run(&[
        "hmmsearch",
        "--cut_ga",
        "-o",
        "/dev/null",
        "models/globins4.hmm",
        "seqs/globins45.fa",
    ]);
    assert!(
        !ok && err.contains("GA bit thresholds unavailable on model globins4"),
        "{err}"
    );
    let (ok, err) = run(&["hmmsearch", "models/none.hmm", "seqs/globins45.fa"]);
    assert!(!ok && err.contains("none.hmm"), "{err}");
    let (ok, err) = run(&["hmmsearch", "models/globins4.hmm", "seqs/none.fa"]);
    assert!(!ok && err.contains("none.fa"), "{err}");
    let (ok, err) = run(&[
        "hmmsearch",
        "-E",
        "0",
        "models/globins4.hmm",
        "seqs/globins45.fa",
    ]);
    assert!(!ok && err.contains("must be > 0"), "{err}");
    let (ok, err) = run(&[
        "hmmsearch",
        "--max",
        "--F1",
        "0.1",
        "models/globins4.hmm",
        "seqs/globins45.fa",
    ]);
    assert!(!ok && err.contains("cannot be used"), "{err}");
    let (ok, err) = run(&[
        "hmmsearch",
        "-A",
        "x.sto",
        "models/globins4.hmm",
        "seqs/globins45.fa",
    ]);
    assert!(!ok && err.contains("not supported"), "{err}");
}

/// A model file that breaks part way: the queries before the break are searched and written,
/// in order, at every thread count, then the error ends the run.
#[test]
fn hmmsearch_writes_the_models_before_a_broken_one() {
    let out = tmpdir("cli_broken");
    let globins = std::fs::read_to_string(data().join("models/globins4.hmm")).unwrap();
    let made1 = std::fs::read_to_string(data().join("models/MADE1.hmm")).unwrap();
    // 40 copies of the globin model: several reader batches at any --cpu
    let good = globins.repeat(40);
    std::fs::write(out.join("good.hmm"), &good).unwrap();
    let broken = format!("{good}HMMER3/f [3.4 | Aug 2023]\nNAME  cut\nLENG  x\n");
    std::fs::write(out.join("broken.hmm"), &broken).unwrap();
    std::fs::write(out.join("mixed.hmm"), format!("{good}{made1}{globins}")).unwrap();
    let search = |hmm: &str, cpu: &str, tag: &str| {
        let tbl = out.join(format!("{tag}.{cpu}.tbl"));
        let r = Command::new(env!("CARGO_BIN_EXE_mmhm"))
            .current_dir(data())
            .env("MM_NO_PROVENANCE", "1")
            .args(["hmmsearch", "--cpu", cpu, "--tblout"])
            .arg(&tbl)
            .arg(out.join(hmm))
            .arg("seqs/globins45.fa")
            .output()
            .unwrap();
        let tbl = std::fs::read_to_string(&tbl).unwrap_or_default();
        (
            r.status.success(),
            String::from_utf8_lossy(&r.stdout).into_owned(),
            String::from_utf8_lossy(&r.stderr).into_owned(),
            tbl,
        )
    };
    let summary = |s: &str| -> Vec<String> {
        s.lines()
            .filter(|l| l.contains("\tM="))
            .map(String::from)
            .collect()
    };
    let body = |t: &str| -> Vec<String> {
        t.lines()
            .filter(|l| !l.starts_with('#'))
            .map(String::from)
            .collect()
    };
    let (ok, want_out, _, want_tbl) = search("good.hmm", "1", "good");
    assert!(ok);
    assert_eq!(summary(&want_out).len(), 40);
    for cpu in ["0", "1", "2", "3", "8"] {
        for (hmm, msg) in [
            ("broken.hmm", "broken.hmm"),
            ("mixed.hmm", "alphabet type mismatch"),
        ] {
            let (ok, got_out, err, got_tbl) = search(hmm, cpu, hmm);
            assert!(!ok, "{hmm} --cpu {cpu} should fail");
            assert!(err.contains(msg), "{hmm} --cpu {cpu}: {err}");
            assert_eq!(summary(&got_out), summary(&want_out), "{hmm} --cpu {cpu}");
            assert_eq!(body(&got_tbl), body(&want_tbl), "{hmm} --cpu {cpu}");
        }
    }
}

/// nhmmer reads its target as a stream: from stdin (with --dna, as the alphabet guess reads the
/// file) it gives what it gives from the file; a
/// model file that breaks after good models writes those, then fails (as nhmmer); a target
/// with a bad residue part way fails with the line, and writes no query.
#[test]
fn nhmmer_streams_the_target() {
    let out = tmpdir("cli_nh_stream");
    let made1 = std::fs::read_to_string(data().join("models/MADE1.hmm")).unwrap();
    let mixed = std::fs::read_to_string(data().join("models/mixed_dna.hmm")).unwrap();
    let good = format!("{mixed}{made1}");
    std::fs::write(out.join("good.hmm"), &good).unwrap();
    std::fs::write(
        out.join("broken.hmm"),
        format!("{good}HMMER3/f [3.4 | Aug 2023]\nNAME  cut\nLENG  x\n"),
    )
    .unwrap();
    let target = std::fs::read_to_string(data().join("seqs/dna_target.fa")).unwrap();
    std::fs::write(out.join("bad.fa"), format!("{target}>two\nACGT\nAC!GT\n")).unwrap();
    let nh = |hmm: &str, seqfile: &str, cpu: &str, stdin: Option<&str>| {
        let tbl = out.join("t.tbl");
        let _ = std::fs::remove_file(&tbl);
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_mmhm"));
        cmd.current_dir(data())
            .env("MM_NO_PROVENANCE", "1")
            .args(["nhmmer", "--dna", "--cpu", cpu, "--tblout"])
            .arg(&tbl)
            .arg(out.join(hmm))
            .arg(seqfile);
        if let Some(f) = stdin {
            cmd.stdin(std::fs::File::open(data().join(f)).unwrap());
        }
        let r = cmd.output().unwrap();
        (
            r.status.success(),
            String::from_utf8_lossy(&r.stdout).into_owned(),
            String::from_utf8_lossy(&r.stderr).into_owned(),
            stable(&std::fs::read_to_string(&tbl).unwrap_or_default()),
        )
    };
    let (ok, want_out, err, want_tbl) = nh("good.hmm", "seqs/dna_target.fa", "1", None);
    assert!(ok, "{err}");
    let nq = want_out.lines().filter(|l| l.contains("\tM=")).count();
    assert_eq!(nq, 6);
    assert!(want_tbl.iter().filter(|l| !l.starts_with('#')).count() > 5);
    let body = |t: &[String]| -> Vec<String> {
        t.iter().filter(|l| !l.starts_with('#')).cloned().collect()
    };
    for cpu in ["0", "3", "8"] {
        let (ok, o, err, t) = nh("good.hmm", "-", cpu, Some("seqs/dna_target.fa"));
        assert!(ok, "stdin --cpu {cpu}: {err}");
        assert_eq!(o, want_out, "stdin --cpu {cpu}");
        assert_eq!(body(&t), body(&want_tbl), "stdin --cpu {cpu}");
        let (ok, o, err, t) = nh("broken.hmm", "seqs/dna_target.fa", cpu, None);
        assert!(
            !ok && err.contains("broken.hmm"),
            "broken --cpu {cpu}: {err}"
        );
        assert_eq!(o, want_out, "broken --cpu {cpu}");
        assert_eq!(body(&t), body(&want_tbl), "broken --cpu {cpu}");
        let bad = out.join("bad.fa");
        let (ok, o, err, _) = nh("good.hmm", bad.to_str().unwrap(), cpu, None);
        let line = target.lines().count() + 3;
        assert!(
            !ok && err.contains(&format!(
                "line {line}: illegal character '!' in sequence two"
            )),
            "bad target --cpu {cpu}: {err}"
        );
        assert!(o.is_empty(), "bad target --cpu {cpu}: {o}");
    }
}

/// The provenance line (mm-io) is the first line of every output file by default, above
/// HMMER's header; `--no-provenance` and `MM_NO_PROVENANCE=1` leave it out, and the rest of
/// the file is the same either way.
#[test]
fn provenance_line_in_output_files() {
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("provenance");
    std::fs::create_dir_all(&dir).unwrap();
    let f = |n: &str| dir.join(n).to_str().unwrap().to_string();
    let go = |extra: &[&str], env_off: bool, tag: &str| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_mmhm"));
        cmd.current_dir(data()).env_remove("MM_NO_PROVENANCE");
        if env_off {
            cmd.env("MM_NO_PROVENANCE", "1");
        }
        let (o, t, d) = (
            f(&format!("{tag}.out")),
            f(&format!("{tag}.tbl")),
            f(&format!("{tag}.dom")),
        );
        let r = cmd
            .args([
                "hmmsearch",
                "--cpu",
                "1",
                "-o",
                &o,
                "--tblout",
                &t,
                "--domtblout",
                &d,
            ])
            .args(extra)
            .args(["models/globins4.hmm", "seqs/globins45.fa"])
            .output()
            .unwrap();
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
        [o, t, d].map(|p| std::fs::read_to_string(p).unwrap())
    };
    let on = go(&[], false, "on");
    let flag = go(&["--no-provenance"], false, "flag");
    let env = go(&[], true, "env");
    for k in 0..3 {
        let first = on[k].lines().next().unwrap();
        assert!(first.starts_with("#mm {\"tool\":\"mmhm\""), "{first}");
        assert!(!flag[k].starts_with("#mm "));
        assert!(!env[k].starts_with("#mm "));
        // apart from the record, and the trailer's option and date lines, nothing changes
        let strip = |s: &str| -> Vec<String> {
            s.lines()
                .filter(|l| {
                    !l.starts_with("#mm ")
                        && !l.starts_with("# Option settings:")
                        && !l.starts_with("# Date:")
                })
                .map(String::from)
                .collect()
        };
        assert_eq!(strip(&on[k]), strip(&env[k]));
        assert_eq!(strip(&flag[k]), strip(&env[k]));
    }
    // nhmmer's table too
    let t = f("nh.tbl");
    let r = Command::new(env!("CARGO_BIN_EXE_mmhm"))
        .current_dir(data())
        .env_remove("MM_NO_PROVENANCE")
        .args(["nhmmer", "--cpu", "1", "-o", "/dev/null", "--tblout", &t])
        .args(["models/MADE1.hmm", "seqs/dna_target.fa"])
        .output()
        .unwrap();
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    assert!(
        std::fs::read_to_string(&t)
            .unwrap()
            .starts_with("#mm {\"tool\":\"mmhm\"")
    );
}

#[test]
fn nhmmscan_cli_matches_golden_at_any_thread_count() {
    let cases = std::fs::read_to_string(data().join("cases.tsv")).unwrap();
    let out = tmpdir("cli_golden_nhmmscan");
    let mut n = 0;
    for line in cases
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let c: Vec<&str> = line.split('\t').collect();
        if c[1] != "nhmmscan" {
            continue;
        }
        for cpu in ["0", "1", "3", "8"] {
            let t = out.join(format!("{}.{cpu}.tbl", c[0]));
            let r = Command::new(env!("CARGO_BIN_EXE_mmhm"))
                .current_dir(data())
                .env("MM_NO_PROVENANCE", "1")
                .arg("nhmmscan")
                .args(["--cpu", cpu, "-o", "/dev/null", "--tblout"])
                .arg(&t)
                .args(c[2].split_whitespace())
                .output()
                .unwrap();
            assert!(
                r.status.success(),
                "{} --cpu {cpu}: {}",
                c[0],
                String::from_utf8_lossy(&r.stderr)
            );
            let want = std::fs::read_to_string(data().join("golden").join(format!("{}.tbl", c[0])))
                .unwrap();
            let got = std::fs::read_to_string(&t).unwrap();
            assert_eq!(stable(&got), stable(&want), "{}.tbl --cpu {cpu}", c[0]);
            assert!(got.lines().any(|l| l.starts_with("# Option settings: ")));
            assert!(got.ends_with("# [ok]\n"));
            n += 1;
        }
    }
    assert!(n >= 56, "{n} runs");
    let _ = std::fs::remove_dir_all(&out);
}

#[test]
fn nhmmscan_errors() {
    let (m, s) = ("models/mixed_dna.hmm", "seqs/scan_query.fa");
    // nhmmscan checks --w_length and --w_beta, then never uses them
    let (ok, err) = run(&["nhmmscan", "--w_length", "3", "-o", "/dev/null", m, s]);
    assert!(!ok && err.contains("Invalid window length value"), "{err}");
    let (ok, err) = run(&["nhmmscan", "--w_beta", "2", "-o", "/dev/null", m, s]);
    assert!(
        !ok && err.contains("Invalid window-length beta value"),
        "{err}"
    );
    let (ok, err) = run(&["nhmmscan", "--max", "--F1", "0.1", m, s]);
    assert!(!ok && err.contains("cannot be used"), "{err}");
    let (ok, err) = run(&["nhmmscan", "--watson", "--crick", m, s]);
    assert!(!ok && err.contains("cannot be used"), "{err}");
    for opt in ["--dfamtblout", "--aliscoresout", "-A"] {
        let (ok, err) = run(&["nhmmscan", opt, "x.out", m, s]);
        assert!(!ok && err.contains("not supported"), "{opt}: {err}");
    }
    let (ok, err) = run(&["nhmmscan", "--qformat", "embl", m, s]);
    assert!(!ok && err.contains("only fasta"), "{err}");
    let (ok, err) = run(&["nhmmscan", "-o", "/dev/null", "models/globins4.hmm", s]);
    assert!(!ok && err.contains("Expect DNA or RNA"), "{err}");
    // A model asked for cutoffs it lacks fails once one of its windows passes SSV, as nhmmscan
    // fails (it reads the cutoffs then): scan_cut.hmm has TC on MADE1 only, and 3box is the
    // first to pass SSV without one. Checked against HMMER 3.4 on 2026-12-09.
    let (ok, err) = run(&[
        "nhmmscan",
        "--cut_tc",
        "-o",
        "/dev/null",
        "models/scan/scan_cut.hmm",
        s,
    ]);
    assert!(
        !ok && err.contains("TC bit thresholds unavailable on model 3box"),
        "{err}"
    );
    // a model without MAXL (HMMER 3.0)
    let dir = tmpdir("nhmmscan_nomaxl");
    let text = std::fs::read_to_string(data().join("models/MADE1.hmm")).unwrap();
    let old: String = text
        .lines()
        .filter(|l| !l.starts_with("MAXL"))
        .map(|l| format!("{l}\n"))
        .collect();
    let p = dir.join("old.hmm");
    std::fs::write(&p, old).unwrap();
    let (ok, err) = run(&["nhmmscan", "-o", "/dev/null", p.to_str().unwrap(), s]);
    assert!(!ok && err.contains("No MAXL field in model(s)"), "{err}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Queries from stdin give the table the file gives (the trailer names the file as given).
#[test]
fn nhmmscan_reads_queries_from_stdin() {
    use std::io::Write;
    let out = tmpdir("nhmmscan_stdin");
    let t = out.join("stdin.tbl");
    let mut child = Command::new(env!("CARGO_BIN_EXE_mmhm"))
        .current_dir(data())
        .env("MM_NO_PROVENANCE", "1")
        .args(["nhmmscan", "--cpu", "3", "-o", "/dev/null", "--tblout"])
        .arg(&t)
        .args(["models/mixed_dna.hmm", "-"])
        .stdin(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    let fa = std::fs::read(data().join("seqs/scan_query.fa")).unwrap();
    child.stdin.take().unwrap().write_all(&fa).unwrap();
    assert!(child.wait().unwrap().success());
    let got = std::fs::read_to_string(&t).unwrap();
    let want = std::fs::read_to_string(data().join("golden/ns01_scan_dna.tbl")).unwrap();
    let rows = |s: &str| -> Vec<String> {
        s.lines()
            .filter(|l| !l.starts_with('#'))
            .map(String::from)
            .collect()
    };
    assert_eq!(rows(&got), rows(&want));
    assert!(got.contains("# Query file:      -\n"));
    let _ = std::fs::remove_dir_all(&out);
}

/// nhmmscan's cases from their databases' caches (`mmhm hmmpress`), in a folder laid out as
/// tests/data (each database copied and pressed there, `seqs/` a link, so the trailers name the
/// same paths): the goldens at `--cpu 0` and 3 with no warning; then with each cache out of date
/// (its source's mtime moved), one warning per run and still the goldens; `--no-cache` silent.
#[test]
fn nhmmscan_from_the_cache_matches_golden() {
    let w = tmpdir("nhmmscan_cache");
    std::os::unix::fs::symlink(data().join("seqs"), w.join("seqs")).unwrap();
    let cases: Vec<(String, Vec<String>)> = std::fs::read_to_string(data().join("cases.tsv"))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|c| c[1] == "nhmmscan")
        .map(|c| {
            (
                c[0].to_string(),
                c[2].split_whitespace().map(String::from).collect(),
            )
        })
        .collect();
    let mut dbs: Vec<String> = cases
        .iter()
        .map(|(_, a)| a.iter().find(|x| x.ends_with(".hmm")).unwrap().clone())
        .collect();
    dbs.sort();
    dbs.dedup();
    for db in &dbs {
        let to = w.join(db);
        std::fs::create_dir_all(to.parent().unwrap()).unwrap();
        std::fs::copy(data().join(db), &to).unwrap();
        let r = Command::new(env!("CARGO_BIN_EXE_mmhm"))
            .current_dir(&w)
            .args(["hmmpress", db])
            .output()
            .unwrap();
        assert!(
            r.status.success(),
            "{db}: {}",
            String::from_utf8_lossy(&r.stderr)
        );
        assert!(w.join(format!("{db}.mmhm")).exists(), "{db}");
    }
    let scan = |name: &str, args: &[String], cpu: &str, extra: &[&str]| {
        let t = w.join(format!("{name}.{cpu}.tbl"));
        // quiet: warnings only, so a fresh cache leaves stderr empty
        let r = Command::new(env!("CARGO_BIN_EXE_mmhm"))
            .current_dir(&w)
            .env("MM_NO_PROVENANCE", "1")
            .env("MM_LOG", "quiet")
            .arg("nhmmscan")
            .args(["--cpu", cpu, "-o", "/dev/null", "--tblout"])
            .arg(&t)
            .args(extra)
            .args(args)
            .output()
            .unwrap();
        assert!(
            r.status.success(),
            "{name}: {}",
            String::from_utf8_lossy(&r.stderr)
        );
        let want =
            std::fs::read_to_string(data().join("golden").join(format!("{name}.tbl"))).unwrap();
        let got = std::fs::read_to_string(&t).unwrap();
        assert_eq!(
            stable(&got),
            stable(&want),
            "{name}.tbl --cpu {cpu} {extra:?}"
        );
        String::from_utf8_lossy(&r.stderr).into_owned()
    };
    let mut n = 0;
    for (name, args) in &cases {
        for cpu in ["0", "3"] {
            assert_eq!(
                scan(name, args, cpu, &[]),
                "",
                "{name}: a fresh cache, no warning"
            );
            n += 1;
        }
    }
    // every cache out of date: the source's mtime moved (its size and bytes kept)
    for db in &dbs {
        let f = std::fs::File::options()
            .write(true)
            .open(w.join(db))
            .unwrap();
        let t = f.metadata().unwrap().modified().unwrap();
        f.set_modified(t - std::time::Duration::from_secs(3600))
            .unwrap();
    }
    for (name, args) in &cases {
        let db = args.iter().find(|x| x.ends_with(".hmm")).unwrap();
        let err = scan(name, args, "3", &[]);
        assert_eq!(
            err,
            format!(
                "mmhm: warning: cache {db}.mmhm is out of date or unreadable; parsing {db}; rerun mmhm hmmpress -f\n"
            ),
            "{name}"
        );
        assert_eq!(
            scan(name, args, "3", &["--no-cache"]),
            "",
            "{name} --no-cache"
        );
        n += 2;
    }
    assert!(n >= 56, "{n} runs");
    let _ = std::fs::remove_dir_all(&w);
}
