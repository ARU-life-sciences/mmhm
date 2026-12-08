//! Profile configuration, striped profiles, the null model and per-target scores against HMMER
//! 3.4's own values for the fixtures (`tests/data/ref/*.tsv`, written by `dev/ref/regen.sh` with
//! `dev/ref/p7ref.c` linked against the reference build).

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

#[test]
fn scores_match_hmmer() {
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
        fmt::dump_scores(&mut got, &hmms, &seqs).unwrap();
    }
    let got = String::from_utf8(got).unwrap();
    let want = std::fs::read_to_string(data().join("ref/scores.tsv")).unwrap();
    let (g, w) = (lines(&got), lines(&want));
    assert_eq!(g.len(), w.len(), "line count");
    // mmhm prints the columns it implements so far; HMMER's file has them all
    for (i, (a, b)) in g.iter().zip(&w).enumerate() {
        let n = a.split('\t').count();
        let b: Vec<_> = b.split('\t').take(n).collect();
        assert_eq!(*a, b.join("\t"), "line {} differs from HMMER", i + 1);
    }
}
