//! `mmhm cmscan` against Infernal 1.1.5's cmscan, from goldens that `dev/ref/cmscan_golden.sh`
//! makes with Infernal itself: `tests/data/ref/cmscan.txt` has, per case (`== DB QUERY OPTS`),
//! the text report without lines 2-4 (Infernal's version, copyright and licence; mmhm names
//! itself there) and the CPU time lines, then `=- tblout` and the --tblout without its comment
//! lines (the column header lines are kept). Cases with `-o /dev/null` check the table alone.
//!
//! The databases are made here as the script makes them, from `tests/data/cm`: `trio.cm` (tRNA5,
//! tRNA and snR75, which has no base pairs) and `duo.cm` (tRNA5 and tRNA); the cases on
//! `trunc.fa` and `trunc_long.fa.gz` find hits truncated at the ends of the queries, and with
//! `--anytrunc` anywhere. Local searches of `trio.cm` search snR75 with its filter HMM alone
//! (Infernal's HMM-only pipeline, which `--hmmonly` uses for every model), here also on
//! `trunc_emit_snR75.fa` (emissions of snR75). The cases on
//! tRNAscan-SE 2's models (TRNAinf-euk-iso and TRNAinf-mito-mammal, 1.2 MB each, not committed)
//! run when `TRNASCAN_MODELS` names their folder, or `MMHM_TRNASCAN_INSTALL` a tRNAscan-SE
//! 2.0.12 installation (as for the mmhm-trnascan tests), and are skipped otherwise.
use std::path::{Path, PathBuf};
use std::process::Command;

/// tRNAscan-SE 2's model folder: `TRNASCAN_MODELS`, else `lib/models` of the installation in
/// `MMHM_TRNASCAN_INSTALL`; `None` when neither is set.
fn trnascan_models() -> Option<PathBuf> {
    if let Some(m) = std::env::var_os("TRNASCAN_MODELS") {
        return Some(m.into());
    }
    std::env::var_os("MMHM_TRNASCAN_INSTALL").map(|i| Path::new(&i).join("lib/models"))
}

const TRNASCAN_DBS: [&str; 2] = ["TRNAinf-euk-iso", "TRNAinf-mito-mammal"];

/// A directory set up as the golden script's: the databases, the clan file and the queries;
/// and whether tRNAscan-SE's databases are there.
fn workdir(name: &str) -> (PathBuf, bool) {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cm");
    let w = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("cmscan_ref")
        .join(name);
    let _ = std::fs::remove_dir_all(&w);
    std::fs::create_dir_all(&w).unwrap();
    let read = |f: &str| std::fs::read(data.join(f)).unwrap();
    let cat = |fs: &[&str]| fs.iter().flat_map(|f| read(f)).collect::<Vec<u8>>();
    std::fs::write(
        w.join("trio.cm"),
        cat(&["tRNA5.c.cm", "tRNA.c.cm", "snR75.c.cm"]),
    )
    .unwrap();
    std::fs::write(w.join("duo.cm"), cat(&["tRNA5.c.cm", "tRNA.c.cm"])).unwrap();
    for f in [
        "trio.clanin",
        "hb_targets.fa",
        "tandem.fa",
        "longdesc.fa",
        "boundary.fa.gz",
        "trnascan.fa",
        "mito_q22.fa",
        "trunc.fa",
        "trunc_long.fa.gz",
        "trunc_emit_snR75.fa",
        "snr_q3.fa",
        "met_q1.fa",
    ] {
        std::fs::copy(data.join(f), w.join(f)).unwrap();
    }
    let models = trnascan_models().filter(|m| TRNASCAN_DBS.iter().all(|db| m.join(db).is_file()));
    if let Some(m) = &models {
        for db in TRNASCAN_DBS {
            std::os::unix::fs::symlink(m.join(db), w.join(db)).unwrap();
        }
    }
    (w, models.is_some())
}

/// The text report without what Infernal and mmhm write differently on purpose: lines 2-4
/// (version, copyright and licence; mmhm names itself there) and the CPU time lines.
fn report_body(t: &str) -> String {
    t.lines()
        .enumerate()
        .filter(|(i, l)| !(1..=3).contains(i) && !l.starts_with("# CPU time:"))
        .map(|(_, l)| format!("{l}\n"))
        .collect()
}

/// The table without its comment lines (Infernal's trailer: options, directory and date).
fn body(t: &str) -> String {
    t.lines()
        .filter(|l| !l.starts_with("# ") && *l != "#" && !l.starts_with("#mm "))
        .map(|l| format!("{l}\n"))
        .collect()
}

struct Case<'a> {
    db: &'a str,
    query: &'a str,
    opts: &'a str,
    report: &'a str,
    table: &'a str,
}

fn cases(want: &str) -> Vec<Case<'_>> {
    want.split("== ")
        .skip(1)
        .map(|case| {
            let (head, rest) = case.split_once('\n').unwrap();
            let (report, table) = rest.split_once("=- tblout\n").unwrap();
            let mut w = head.splitn(3, ' ');
            Case {
                db: w.next().unwrap(),
                query: w.next().unwrap(),
                opts: w.next().unwrap(),
                report,
                table,
            }
        })
        .collect()
}

/// Runs `mmhm cmscan --cpu CPU OPTS --tblout tbl DB QUERY` in `dir`: (report, table).
fn run(dir: &Path, cpu: &str, c: &Case) -> (String, String) {
    let _ = std::fs::remove_file(dir.join("tbl"));
    let out = Command::new(env!("CARGO_BIN_EXE_mmhm"))
        .current_dir(dir)
        .arg("cmscan")
        .args(["--cpu", cpu])
        .args(c.opts.split(' '))
        .args(["--tblout", "tbl", c.db, c.query])
        .env("MM_NO_PROVENANCE", "1")
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "cmscan {} on {} {}: {}",
        c.opts,
        c.db,
        c.query,
        String::from_utf8_lossy(&out.stderr)
    );
    let report = report_body(&String::from_utf8(out.stdout).unwrap());
    let table = body(&std::fs::read_to_string(dir.join("tbl")).unwrap());
    (report, table)
}

/// Panics at the first line where `got` and `want` differ.
fn same(what: &str, got: &str, want: &str) {
    if got != want {
        let line = got
            .lines()
            .zip(want.lines())
            .position(|(a, b)| a != b)
            .unwrap_or(got.lines().count().min(want.lines().count()));
        panic!(
            "{what} differs from line {} of the case:\n  mmhm:     {:?}\n  Infernal: {:?}",
            line + 1,
            got.lines().nth(line),
            want.lines().nth(line)
        );
    }
}

#[test]
fn cmscan_matches_infernal() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let want = std::fs::read_to_string(data.join("ref/cmscan.txt")).unwrap();
    let (dir, have_trnainf) = workdir("golden");
    let (mut n, mut skipped) = (0, 0);
    for c in cases(&want) {
        if TRNASCAN_DBS.contains(&c.db) && !have_trnainf {
            skipped += 1;
            continue;
        }
        let (report, table) = run(&dir, "1", &c);
        let what = format!("cmscan {} on {} {}", c.opts, c.db, c.query);
        same(&format!("{what}: report"), &report, c.report);
        same(&format!("{what}: table"), &table, c.table);
        n += 1;
    }
    if skipped > 0 {
        eprintln!("skipped {skipped} cases on tRNAscan-SE's models (not found)");
    }
    assert_eq!(n + skipped, 32);
}

/// The same results on several threads: the cases with the most hits and overlaps, and those
/// with truncated hits, with `--cpu 3` (the header's thread count apart).
#[test]
fn cmscan_output_does_not_depend_on_threads() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let want = std::fs::read_to_string(data.join("ref/cmscan.txt")).unwrap();
    let (dir, have_trnainf) = workdir("threads");
    let threads = |t: &str| -> String {
        t.lines()
            .filter(|l| !l.starts_with("# number of worker threads:"))
            .map(|l| format!("{l}\n"))
            .collect()
    };
    let mut n = 0;
    for c in cases(&want) {
        let pick = c.opts.starts_with("-g --notrunc --fmt 2")
            || c.opts.contains("--oclan")
            || c.query.starts_with("trunc")
            || (TRNASCAN_DBS.contains(&c.db) && have_trnainf);
        if !pick {
            continue;
        }
        let (report, table) = run(&dir, "3", &c);
        let what = format!("cmscan --cpu 3 {} on {} {}", c.opts, c.db, c.query);
        same(
            &format!("{what}: report"),
            &threads(&report),
            &threads(c.report),
        );
        same(&format!("{what}: table"), &table, c.table);
        n += 1;
    }
    assert!(n >= 2);
}

/// The header's thread count is Infernal's: `--cpu` defaults to 4, and `--cpu 4` is not
/// marked as given (Easel compares it with the default); without `--cpu` it is 4 (or the CPUs
/// online, if fewer), whatever mmhm runs on.
#[test]
fn cmscan_header_counts_threads_as_infernal() {
    let (dir, _) = workdir("header");
    let line = |cpu: Option<&str>| -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_mmhm"))
            .current_dir(&dir)
            .arg("cmscan")
            .args(cpu.map(|c| vec!["--cpu", c]).unwrap_or_default())
            .args(["--notrunc", "--noali", "duo.cm", "longdesc.fa"])
            .env("MM_NO_PROVENANCE", "1")
            .output()
            .unwrap();
        assert!(out.status.success());
        let text = String::from_utf8(out.stdout).unwrap();
        let l = text
            .lines()
            .find(|l| l.starts_with("# number of worker threads:"))
            .unwrap();
        l.split(':').nth(1).unwrap().trim().to_string()
    };
    let online = line(None);
    assert!(["1", "2", "3", "4"].contains(&online.as_str()), "{online}");
    assert_eq!(line(Some("4")), online);
    assert_eq!(line(Some("1")), "1 [--cpu]");
    assert_eq!(line(Some("0")), "0 [--cpu]");
}

/// A bad record after good ones: as cmscan, which reads one query at a time, the queries before
/// it are reported (text and table, without the table's trailer or the report's `[ok]`), then
/// the run fails.
#[test]
fn cmscan_reports_the_queries_before_a_bad_record() {
    let (dir, _) = workdir("badtail");
    let good = std::fs::read_to_string(dir.join("trnascan.fa")).unwrap();
    let two: String = good
        .split_inclusive('\n')
        .scan(0, |n, l| {
            *n += l.starts_with('>') as usize;
            Some((*n, l))
        })
        .take_while(|&(n, _)| n <= 2)
        .map(|(_, l)| l)
        .collect();
    std::fs::write(
        dir.join("badtail.fa"),
        format!("{two}>bad\nACGU%ACGU\n>after\nACGU\n"),
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mmhm"))
        .current_dir(&dir)
        .args(["cmscan", "--notrunc", "--noali", "--tblout", "t", "duo.cm"])
        .arg("badtail.fa")
        .env("MM_NO_PROVENANCE", "1")
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && err.contains("illegal character"),
        "{err}"
    );
    let text = String::from_utf8(out.stdout).unwrap();
    let queries: Vec<&str> = text.lines().filter(|l| l.starts_with("Query:")).collect();
    assert_eq!(queries.len(), 2, "{text}");
    assert!(queries[1].contains("CELF22B7.t000002"));
    assert!(!text.contains("[ok]"));
    let tbl = std::fs::read_to_string(dir.join("t")).unwrap();
    assert!(tbl.contains("CELF22B7.t000002") && !tbl.contains("# Program:"));
}

#[test]
fn cmscan_refuses_what_it_does_not_offer_and_bad_input() {
    let (dir, _) = workdir("refusals");
    std::fs::write(dir.join("empty.fa"), "").unwrap();
    std::fs::write(dir.join("empty.clanin"), "\n").unwrap();
    std::fs::write(dir.join("unknown.clanin"), "CL1 tRNA5 nosuch\n").unwrap();
    std::fs::write(dir.join("twice.clanin"), "CL1 tRNA5\nCL2 tRNA5 tRNA\n").unwrap();
    for (db, query, opts, msg) in [
        // Infernal's incompatible options of --hmmonly and --anytrunc
        (
            "duo.cm",
            "hb_targets.fa",
            "-g --anytrunc",
            "cannot be used with",
        ),
        (
            "duo.cm",
            "hb_targets.fa",
            "-g --hmmonly",
            "cannot be used with",
        ),
        (
            "duo.cm",
            "hb_targets.fa",
            "--hmmonly --rfam",
            "cannot be used with",
        ),
        (
            "duo.cm",
            "hb_targets.fa",
            "--hmmmax --hmmnobias",
            "cannot be used with",
        ),
        (
            "duo.cm",
            "hb_targets.fa",
            "--notrunc --fmt 1 --tblout t --clanin trio.clanin",
            "with --clanin, the additional option of --fmt <n> is required with <n> == 2",
        ),
        (
            "duo.cm",
            "hb_targets.fa",
            "--notrunc --fmt 3 --tblout t --oskip",
            "with --oskip, the additional option",
        ),
        ("duo.cm", "hb_targets.fa", "--notrunc --oclan", "--fmt"),
        ("duo.cm", "hb_targets.fa", "--notrunc --fmt 2", "--tblout"),
        (
            "duo.cm",
            "hb_targets.fa",
            "--notrunc --fmt 2 --tblout t --clanin empty.clanin",
            "no clans present",
        ),
        (
            "duo.cm",
            "hb_targets.fa",
            "--notrunc --fmt 2 --tblout t --clanin unknown.clanin",
            "unable to find model nosuch",
        ),
        (
            "duo.cm",
            "hb_targets.fa",
            "--notrunc --fmt 2 --tblout t --clanin twice.clanin",
            "model tRNA5 listed twice",
        ),
        (
            "duo.cm",
            "empty.fa",
            "--notrunc",
            "is empty or misformatted",
        ),
        ("nosuch.cm", "hb_targets.fa", "--notrunc", "nosuch.cm"),
    ] {
        let out = Command::new(env!("CARGO_BIN_EXE_mmhm"))
            .current_dir(&dir)
            .arg("cmscan")
            .args(opts.split(' '))
            .args([db, query])
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains(msg),
            "{opts} {db} {query}: {err}"
        );
    }
}
