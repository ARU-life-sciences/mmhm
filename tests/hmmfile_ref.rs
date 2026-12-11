//! The model reader against HMMER 3.4: every fixture model must parse to exactly the values
//! pyhmmer (HMMER's own reader) gives, recorded in tests/data/ref/hmm_dump.tsv by
//! `dev/hmm_dump.py`. Floats are compared by bit pattern.
//!
//! The probabilities (columns 13-16: composition, match and insert emissions, transitions) are
//! `expf(-x)` of the file's values, from the C library as HMMER calls it. The reference was
//! recorded with glibc; another C library (macOS's) rounds some of them differently, for HMMER
//! and mmhm alike, so off glibc those columns are left out and every other field is compared.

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
        let path = data.join("models").join(f);
        let all = mmhm::HmmReader::open(&path).unwrap().read_all().unwrap();
        let one_by_one: Vec<_> = mmhm::HmmReader::open(&path)
            .unwrap()
            .collect::<mmhm::Result<_>>()
            .unwrap();
        assert_eq!(all, one_by_one, "{f}: read_all and the iterator differ");
        got.extend(all.iter().map(fmt::dump_line));
    }
    let want: Vec<&str> = want.lines().collect();
    assert_eq!(got.len(), want.len(), "number of models");
    let glibc = cfg!(all(target_os = "linux", target_env = "gnu"));
    let libm_cols = 12..=15;
    for (g, w) in got.iter().zip(&want) {
        if glibc {
            assert_eq!(g, w, "model {}", w.split('\t').next().unwrap());
            continue;
        }
        let keep = |l: &str| -> Vec<String> {
            let c: Vec<&str> = l.split('\t').collect();
            assert_eq!(c.len(), 20, "columns");
            let mut c: Vec<String> = c.into_iter().map(String::from).collect();
            for i in libm_cols.clone() {
                c[i] = "*".into();
            }
            c
        };
        assert_eq!(keep(g), keep(w), "model {}", w.split('\t').next().unwrap());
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
