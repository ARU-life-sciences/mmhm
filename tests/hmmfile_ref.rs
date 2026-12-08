//! The model reader against HMMER 3.4: every fixture model must parse to exactly the values
//! pyhmmer (HMMER's own reader) gives, recorded in tests/data/ref/hmm_dump.tsv by
//! `dev/hmm_dump.py`. Floats are compared by bit pattern.

#[path = "../dev/hmm_dump_fmt.rs"]
mod fmt;

use std::path::Path;

const FILES: &[&str] = &[
    "globins4.hmm",
    "fn3.hmm",
    "Pkinase.hmm",
    "MADE1.hmm",
    "mixed_protein.hmm",
    "mixed_dna.hmm",
    "RRM_1.3e.hmm",
];

#[test]
fn fixtures_parse_bit_identically_to_hmmer() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let want = std::fs::read_to_string(data.join("ref/hmm_dump.tsv")).unwrap();
    let mut got = Vec::new();
    for f in FILES {
        for h in mmhm::HmmReader::open(data.join("models").join(f)).unwrap() {
            got.push(fmt::dump_line(&h.unwrap()));
        }
    }
    let want: Vec<&str> = want.lines().collect();
    assert_eq!(got.len(), want.len(), "number of models");
    for (g, w) in got.iter().zip(&want) {
        assert_eq!(g, w, "model {}", w.split('\t').next().unwrap());
    }
}

#[test]
fn format_versions_and_maxl() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/models");
    let h = mmhm::HmmReader::open(data.join("RRM_1.3e.hmm"))
        .unwrap()
        .read()
        .unwrap()
        .unwrap();
    assert_eq!(h.format, mmhm::hmm::Format::V3e);
    assert_eq!(h.max_length, None); // 3/e has no MAXL
    let dna = mmhm::HmmReader::open(data.join("mixed_dna.hmm"))
        .unwrap()
        .read_all()
        .unwrap();
    let maxl: Vec<_> = dna
        .iter()
        .map(|h| (h.name.as_str(), h.max_length))
        .collect();
    assert_eq!(
        maxl,
        [
            ("MADE1", Some(426)),
            ("3box", Some(75)),
            ("PSE", Some(72)),
            ("ecori", Some(64)),
            ("2OG-FeII_Oxy_3", Some(460))
        ]
    );
}
