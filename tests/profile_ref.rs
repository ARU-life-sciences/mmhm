//! Profile configuration, striped profiles, the null model and per-target scores against HMMER
//! 3.4's own values for the fixtures (`tests/data/ref/*.tsv`, written by `dev/ref/regen.sh` with
//! `dev/ref/p7ref.c` linked against the reference build).
//!
//! Off glibc these tests are ignored: HMMER's values here are internal (log-probabilities, scores,
//! posterior sums) and were recorded with glibc, and another C library (macOS's) rounds some
//! `exp`/`log` results differently, for HMMER and mmhm alike. The output tables are still
//! compared with HMMER's on every platform (tests/golden.rs, tests/cli.rs, tests/scan.rs).

use std::path::{Path, PathBuf};

use mmhm::HmmReader;

#[path = "../dev/p7dump_fmt.rs"]
mod fmt;

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

fn lines(s: &str) -> Vec<&str> {
    s.lines().collect()
}

#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_env = "gnu")),
    ignore = "HMMER's values were recorded with glibc; another libm rounds some exp/log results differently"
)]
fn profiles_match_hmmer() {
    let mut models: Vec<_> = std::fs::read_dir(data().join("models"))
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "hmm"))
        .collect();
    models.sort(); // the shell glob's order in regen.sh
    let mut got = Vec::new();
    for path in &models {
        for hmm in HmmReader::open(path).unwrap().read_all().unwrap() {
            fmt::dump_profile(&mut got, &hmm).unwrap();
        }
    }
    let got = String::from_utf8(got).unwrap();
    let want = std::fs::read_to_string(data().join("ref/profile_dump.tsv")).unwrap();
    let (g, w) = (lines(&got), lines(&want));
    assert_eq!(g.len(), w.len(), "line count");
    for (i, (a, b)) in g.iter().zip(&w).enumerate() {
        assert_eq!(a, b, "line {} differs from HMMER", i + 1);
    }
}

/// Run `dump` over every model x sequence pair in `dev/ref/score_pairs.txt`.
/// A dump function of `dev/p7dump_fmt.rs`: models x sequences -> TSV.
type DumpFn = fn(&mut Vec<u8>, &[mmhm::Hmm], &[(String, Vec<u8>)]) -> std::io::Result<()>;

fn dump_pairs(dump: DumpFn) -> String {
    let pairs = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("dev/ref/score_pairs.txt"),
    )
    .unwrap();
    let mut got = Vec::new();
    for pair in pairs.lines() {
        let (m, s) = pair.split_once(' ').unwrap();
        let hmms = HmmReader::open(data().join("models").join(m))
            .unwrap()
            .read_all()
            .unwrap();
        let seqs = fmt::read_fasta(
            data().join("seqs").join(s).to_str().unwrap(),
            hmms[0].alphabet,
        );
        dump(&mut got, &hmms, &seqs).unwrap();
    }
    String::from_utf8(got).unwrap()
}

#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_env = "gnu")),
    ignore = "HMMER's values were recorded with glibc; another libm rounds some exp/log results differently"
)]
fn scores_match_hmmer() {
    let got = dump_pairs(fmt::dump_scores);
    let want = std::fs::read_to_string(data().join("ref/scores.tsv")).unwrap();
    let (g, w) = (lines(&got), lines(&want));
    assert_eq!(g.len(), w.len(), "line count");
    for (i, (a, b)) in g.iter().zip(&w).enumerate() {
        assert_eq!(a, b, "line {} differs from HMMER", i + 1);
    }
}

/// Domain definition: regions, stochastic traceback clustering (seed 42), envelopes, optimal
/// accuracy alignments and null2.
#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_env = "gnu")),
    ignore = "HMMER's values were recorded with glibc; another libm rounds some exp/log results differently"
)]
fn domains_match_hmmer() {
    let got = dump_pairs(fmt::dump_domains);
    let want = std::fs::read_to_string(data().join("ref/domains.tsv")).unwrap();
    let (g, w) = (lines(&got), lines(&want));
    assert_eq!(g.len(), w.len(), "line count");
    for (i, (a, b)) in g.iter().zip(&w).enumerate() {
        assert_eq!(a, b, "line {} differs from HMMER", i + 1);
    }
    // the fixtures reach the clustered (multi-domain) path
    let clustered: usize = w
        .iter()
        .filter_map(|l| l.split('\t').nth(6)?.parse::<usize>().ok())
        .sum();
    assert!(
        clustered > 50,
        "only {clustered} clustered regions in the fixtures"
    );
}
