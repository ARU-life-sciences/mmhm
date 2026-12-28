//! Covariance models against Infernal 1.1.5, from goldens that `dev/ref/cm_golden.sh` makes with
//! Infernal itself:
//! - `cm_config.tsv`: the `cmref config` dump of each fixture in `tests/data/cm`, in each mode,
//!   as length and weighted byte sum. To find a difference, compare `target/cmref config MODE
//!   FILE` with `cargo run --example cmdump -- config MODE FILE` (`-v` on both: full arrays).
//! - `cm_scan.tsv`: the same for `cmref scan` (FastCYKScan, FastIInsideScan: every hit with its
//!   score's bits) of tRNA5 over `targets.fa` and its reverse complement, in five modes.
//! - `cmsearch.txt`: cmsearch's `--tblout` (trailer removed) for targets and sets of options,
//!   against `mmhm cmsearch`; `boundary.fa.gz` has a hit across the end of the first window.
//! - `cmsearch_report.txt`: cmsearch's text report, hit alignments included, glocal and local,
//!   `--nohmm` and `--max`, against `mmhm cmsearch` (lines 2-4 and the CPU time removed).
//!
//! The cases without `--notrunc` look for hits truncated at the ends of the targets too:
//! `trunc.fa` and `trunc_long.fa.gz` (`dev/ref/make_trunc_targets.py`) have tRNAs cut at the 5'
//! end, the 3' end or both, on both strands, in sequences shorter and longer than maxW and in
//! the last window of a long one; `trunc_emit_tRNA5.fa` and `trunc_emit_snR75.fa` are the
//! farm differential's truncation targets for those two models (`CASES=trunc
//! dev/ref/cm_report_diff.sh`), which catch mutants of the truncated passes that `trunc.fa`
//! doesn't. The `--anytrunc` cases add pass 5 (hits truncated anywhere); `inner_tRNA.fa` is
//! three of `CASES=anytrunc`'s targets for tRNA.c, pieces of emissions inside random flanks.
//!
//! Local searches of `snR75.c.cm` (no base pairs) use its filter HMM alone, Infernal's HMM-only
//! pipeline, as `--hmmonly` does for any model (`--nohmmonly` turns it off).

use std::path::Path;

use mmhm::Alphabet;
use mmhm::cm::scan::{Bands, ScanOpts};
use mmhm::cm::{Mode, config::configure, read_cms};
use mmhm::seqfile::read_fasta;

#[path = "../dev/cmdump_fmt.rs"]
mod fmt;

fn wsum(b: &[u8]) -> u64 {
    b.iter().enumerate().fold(0u64, |h, (i, &x)| {
        h.wrapping_add((x as u64).wrapping_mul(2 * i as u64 + 1))
    })
}

#[test]
fn configured_models_match_infernal() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let want = std::fs::read_to_string(data.join("ref/cm_config.tsv")).unwrap();
    let mut n = 0;
    for line in want.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (file, opts, len, hash) = (f[0], f[1], f[2].parse::<usize>().unwrap(), f[3]);
        let mode = if opts.contains("-g") {
            Mode::Glocal
        } else {
            Mode::Local
        };
        let betas = if opts.contains("--max") {
            None
        } else {
            Some((1e-7, 1e-15))
        };
        let mut dump = String::new();
        for cm in read_cms(data.join("cm").join(file)).unwrap() {
            dump.push_str(&fmt::config(&configure(&cm, mode, betas).unwrap(), false));
        }
        assert_eq!(dump.len(), len, "{file} {opts}: dump length");
        assert_eq!(
            format!("{:016x}", wsum(dump.as_bytes())),
            hash,
            "{file} {opts}: dump differs"
        );
        n += 1;
    }
    assert_eq!(n, 12);
}

#[test]
fn scans_match_infernal() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let want = std::fs::read_to_string(data.join("ref/cm_scan.tsv")).unwrap();
    let cm = read_cms(data.join("cm/tRNA5.c.cm")).unwrap().remove(0);
    let seqs = read_fasta(data.join("cm/targets.fa").to_str().unwrap(), Alphabet::Rna).unwrap();
    let mut n = 0;
    for line in want.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (opts, len, hash) = (f[0], f[1].parse::<usize>().unwrap(), f[2]);
        let words: Vec<&str> = opts.split(' ').collect();
        let mode = if words.contains(&"-g") {
            Mode::Glocal
        } else {
            Mode::Local
        };
        let bands = match words
            .iter()
            .position(|&w| w == "--qdb")
            .map(|i| words[i + 1])
        {
            Some("1") => Bands::Tight,
            Some("2") => Bands::Loose,
            _ => Bands::None,
        };
        let o = ScanOpts {
            bands,
            cutoff: -50.0,
            null3: words.contains(&"--null3"),
        };
        let c = configure(&cm, mode, Some((1e-7, 1e-15))).unwrap();
        let dump = fmt::scan(&c, &seqs, words.contains(&"--inside"), &o);
        assert_eq!(dump.len(), len, "{opts}: scan dump length");
        assert_eq!(
            format!("{:016x}", wsum(dump.as_bytes())),
            hash,
            "{opts}: scan dump differs (compare target/cmref scan with the cmdump example)"
        );
        n += 1;
    }
    assert_eq!(n, 5);
}

/// The table without Infernal's trailer (the run's options, directory and date).
fn body(t: &str) -> String {
    t.lines()
        .filter(|l| !l.starts_with("# ") && *l != "#" && !l.starts_with("#mm "))
        .map(|l| format!("{l}\n"))
        .collect()
}

#[test]
fn cmsearch_tables_match_infernal() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let want = std::fs::read_to_string(data.join("ref/cmsearch.txt")).unwrap();
    let tmp = Path::new(env!("CARGO_TARGET_TMPDIR")).join("cmsearch_tables");
    std::fs::create_dir_all(&tmp).unwrap();
    let mut n = 0;
    for case in want.split("== ").skip(1) {
        let (head, table) = case.split_once('\n').unwrap();
        let (mut target, mut opts) = head.split_once(' ').unwrap();
        // a case may start with its model
        let mut model = "tRNA5.c.cm";
        if target.ends_with(".cm") {
            model = target;
            (target, opts) = opts.split_once(' ').unwrap();
        }
        let tbl = tmp.join(format!("{n}.tbl"));
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_mmhm"))
            .arg("cmsearch")
            .args(opts.split(' '))
            .arg("--tblout")
            .arg(&tbl)
            .arg(data.join("cm").join(model))
            .arg(data.join("cm").join(target))
            .env("MM_NO_PROVENANCE", "1")
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{opts}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let got = body(&std::fs::read_to_string(&tbl).unwrap());
        assert_eq!(got, table, "cmsearch {opts} on {target}: table differs");
        n += 1;
    }
    assert_eq!(n, 20);
}

/// The text report without what Infernal and mmhm write differently on purpose: lines 2-4
/// (version, copyright and licence; mmhm names itself there) and the CPU time line.
fn report_body(t: &str) -> String {
    t.lines()
        .enumerate()
        .filter(|(i, l)| !(1..=3).contains(i) && !l.starts_with("# CPU time:"))
        .map(|(_, l)| format!("{l}\n"))
        .collect()
}

#[test]
fn cmsearch_reports_match_infernal() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let want = std::fs::read_to_string(data.join("ref/cmsearch_report.txt")).unwrap();
    let mut n = 0;
    for case in want.split("== ").skip(1) {
        let (head, report) = case.split_once('\n').unwrap();
        let (mut target, mut opts) = head.split_once(' ').unwrap();
        // a case may start with its model
        let mut model = "tRNA5.c.cm";
        if target.ends_with(".cm") {
            model = target;
            (target, opts) = opts.split_once(' ').unwrap();
        }
        // as the golden was made: in tests/data/cm, with these arguments, so the header names
        // the same files
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_mmhm"))
            .current_dir(data.join("cm"))
            .arg("cmsearch")
            .args(["--cpu", "1"])
            .args(opts.split(' '))
            .args([model, target])
            .env("MM_NO_PROVENANCE", "1")
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{opts}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let got = report_body(&String::from_utf8(out.stdout).unwrap());
        if got != report {
            let line = got
                .lines()
                .zip(report.lines())
                .position(|(a, b)| a != b)
                .unwrap_or(got.lines().count().min(report.lines().count()));
            panic!(
                "cmsearch {opts} on {target}: report differs from line {} of the case:\n  mmhm:     {:?}\n  Infernal: {:?}",
                line + 1,
                got.lines().nth(line),
                report.lines().nth(line)
            );
        }
        n += 1;
    }
    assert_eq!(n, 39);
}

#[test]
fn cmsearch_refuses_what_it_does_not_offer_and_empty_targets() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cm");
    let empty = Path::new(env!("CARGO_TARGET_TMPDIR")).join("cmsearch_empty.fa");
    std::fs::write(&empty, "").unwrap();
    for (opts, msg) in [
        ("-g --anytrunc", "cannot be used with"),
        ("--max --F6 0.01", "cannot be used with"),
        ("--Fmid 0.1 --notrunc", "--mid"),
        // Infernal's incompatible options of --hmmonly and the HMM-only pipeline's
        ("-g --hmmonly", "cannot be used with"),
        ("--hmmonly --anytrunc", "cannot be used with"),
        ("--hmmonly --mid", "cannot be used with"),
        ("--hmmonly --nohmmonly", "cannot be used with"),
        ("--hmmmax --hmmF1 0.1", "cannot be used with"),
        ("--nohmmonly --hmmnonull2", "cannot be used with"),
        ("--nohmm --textw 100", "100 is not in 120.."),
        ("-g --max --notrunc", "is empty or misformatted"),
    ] {
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_mmhm"))
            .arg("cmsearch")
            .args(opts.split(' '))
            .arg(data.join("tRNA5.c.cm"))
            .arg(if msg.contains("empty") {
                empty.clone()
            } else {
                data.join("targets.fa")
            })
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && err.contains(msg), "{opts}: {err}");
    }
}

/// A model without base pairs is searched locally with its filter HMM alone, which needs no
/// E-value parameters of the CM (Infernal checks them only for the CM's searches): without its
/// ECM lines, snR75 finds the same hits locally, and `-g` (the CM) is refused.
#[test]
fn hmm_only_search_needs_no_cm_calibration() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cm");
    let tmp = Path::new(env!("CARGO_TARGET_TMPDIR")).join("cmsearch_nocal");
    std::fs::create_dir_all(&tmp).unwrap();
    let cm = std::fs::read_to_string(data.join("snR75.c.cm")).unwrap();
    let nocal: String = cm
        .lines()
        .filter(|l| !l.starts_with("ECM"))
        .map(|l| format!("{l}\n"))
        .collect();
    assert!(nocal.len() < cm.len());
    std::fs::write(tmp.join("nocal.cm"), nocal).unwrap();
    let run = |model: &Path, opts: &[&str], tbl: &str| {
        std::process::Command::new(env!("CARGO_BIN_EXE_mmhm"))
            .arg("cmsearch")
            .args(opts)
            .args(["-E", "1000", "--tblout"])
            .arg(tmp.join(tbl))
            .arg(model)
            .arg(data.join("trunc_emit_snR75.fa"))
            .env("MM_NO_PROVENANCE", "1")
            .output()
            .unwrap()
    };
    assert!(
        run(&data.join("snR75.c.cm"), &[], "cal.tbl")
            .status
            .success()
    );
    assert!(
        run(&tmp.join("nocal.cm"), &[], "nocal.tbl")
            .status
            .success()
    );
    let table = |f: &str| body(&std::fs::read_to_string(tmp.join(f)).unwrap());
    assert_eq!(table("nocal.tbl"), table("cal.tbl"));
    assert!(table("nocal.tbl").contains(" hmm "));
    let out = run(&tmp.join("nocal.cm"), &["-g"], "g.tbl");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && err.contains("no E-value parameters"),
        "{err}"
    );
}

#[test]
fn old_and_foreign_formats_are_refused() {
    use mmhm::cm::CmReader;
    let one_oh = "INFERNAL-1 [1.0]\nNAME x\n";
    let e = CmReader::new(one_oh.as_bytes())
        .read()
        .unwrap_err()
        .to_string();
    assert!(e.contains("only Infernal 1.1 (INFERNAL1/a)"), "{e}");
    let cove = "### cove V2\n72 \tnodes\n";
    let e = CmReader::new(cove.as_bytes())
        .read()
        .unwrap_err()
        .to_string();
    assert!(e.contains("not an Infernal 1.1 CM file"), "{e}");
    assert!(CmReader::new(&b""[..]).read().unwrap().is_none());
}
