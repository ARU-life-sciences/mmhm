//! nhmmer's pipeline, stage by stage, against HMMER 3.4's own values for the fixtures
//! (`tests/data/ref/longtarget.tsv`, written by `dev/ref/regen.sh` with `p7ref longtarget`):
//! every block of both strands, its SSV, merged, MSV, bias and Viterbi windows, Forward
//! scores, domains and hits, the Forward emissions it leaves, and the final hit list.

use std::path::{Path, PathBuf};

use mmhm::HmmReader;

#[path = "../dev/p7dump_fmt.rs"]
mod fmt;

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

#[test]
fn longtarget_stages_match_hmmer() {
    let pairs = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("dev/ref/longtarget_pairs.txt"),
    )
    .unwrap();
    let mut got = Vec::new();
    for pair in pairs.lines() {
        let (m, s) = pair.split_once(' ').unwrap();
        let hmms = HmmReader::open(data().join("models").join(m))
            .unwrap()
            .read_all()
            .unwrap();
        let path = data().join("seqs").join(s);
        fmt::dump_longtarget(&mut got, &hmms, path.to_str().unwrap()).unwrap();
    }
    let got = String::from_utf8(got).unwrap();
    let want = std::fs::read_to_string(data().join("ref/longtarget.tsv")).unwrap();
    let (g, w): (Vec<_>, Vec<_>) = (got.lines().collect(), want.lines().collect());
    for (i, (a, b)) in g.iter().zip(&w).enumerate() {
        assert_eq!(a, b, "line {} differs from HMMER", i + 1);
    }
    assert_eq!(g.len(), w.len(), "line count");
    let finals = w.iter().filter(|l| l.starts_with("final\t")).count();
    assert!(
        w.len() > 4000 && finals > 20,
        "{} lines, {finals} hits",
        w.len()
    );
}
