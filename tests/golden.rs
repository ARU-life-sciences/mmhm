//! The golden tables: hmmsearch's `--tblout` and `--domtblout` for every case in
//! `tests/data/cases.tsv`, byte for byte, apart from the three trailer lines that vary
//! between HMMER runs too (`# Option settings`, `# Current dir`, `# Date`).

use std::path::{Path, PathBuf};

use mmhm::HmmReader;
use mmhm::pipeline::search::search;
use mmhm::pipeline::{Cutoff, Options, Thresh};
use mmhm::seqfile::read_fasta;
use mmhm::tblout::{self, Query};

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

/// hmmsearch's options as the cases use them; returns (options, model path, target path).
fn parse(args: &[&str]) -> (Options, String, String) {
    let mut o = Options::default();
    let mut pos = Vec::new();
    let mut it = args.iter();
    while let Some(&a) = it.next() {
        let mut val = || it.next().unwrap().parse::<f64>().unwrap();
        match a {
            "-E" => o.rep = Thresh::E(val()),
            "-T" => o.rep = Thresh::T(val()),
            "--domE" => o.domrep = Thresh::E(val()),
            "--domT" => o.domrep = Thresh::T(val()),
            "-Z" => o.z = Some(val()),
            "--domZ" => o.dom_z = Some(val()),
            "--max" => o.max = true,
            "--cut_ga" => o.cutoff = Some(Cutoff::Ga),
            "--cut_tc" => o.cutoff = Some(Cutoff::Tc),
            "--cut_nc" => o.cutoff = Some(Cutoff::Nc),
            _ if a.starts_with('-') => panic!("option {a} not handled"),
            _ => pos.push(a.to_string()),
        }
    }
    assert_eq!(pos.len(), 2);
    (o, pos[0].clone(), pos[1].clone())
}

/// The table without the trailer lines that vary between runs.
fn stable(text: &str) -> Vec<&str> {
    text.lines()
        .filter(|l| {
            !(l.starts_with("# Option settings:")
                || l.starts_with("# Current dir:")
                || l.starts_with("# Date:"))
        })
        .collect()
}

fn compare(name: &str, which: &str, got: &str, n: &mut usize) -> Option<String> {
    let path = data().join("golden").join(format!("{name}.{which}"));
    let want = std::fs::read_to_string(&path).unwrap();
    let (g, w) = (stable(got), stable(&want));
    *n += w.len();
    for i in 0..g.len().max(w.len()) {
        let (a, b) = (g.get(i).copied(), w.get(i).copied());
        if a != b {
            return Some(format!(
                "{name}.{which} line {}:\n  mmhm:  {:?}\n  HMMER: {:?}",
                i + 1,
                a.unwrap_or("<missing>"),
                b.unwrap_or("<missing>")
            ));
        }
    }
    None
}

#[test]
fn hmmsearch_tables_match_hmmer() {
    let cases = std::fs::read_to_string(data().join("cases.tsv")).unwrap();
    let mut fails = Vec::new();
    let (mut ncases, mut nlines) = (0, 0);
    for line in cases
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let c: Vec<&str> = line.split('\t').collect();
        if c[1] != "hmmsearch" {
            continue;
        }
        let args: Vec<&str> = c[2].split_whitespace().collect();
        let (opts, qfile, tfile) = parse(&args);
        let hmms = HmmReader::open(data().join(&qfile))
            .unwrap()
            .read_all()
            .unwrap();
        let seqs = read_fasta(data().join(&tfile).to_str().unwrap(), hmms[0].alphabet).unwrap();
        let (mut tbl, mut dom) = (Vec::new(), Vec::new());
        for (i, hmm) in hmms.iter().enumerate() {
            let res = search(hmm, &seqs, &opts).unwrap();
            let q = Query {
                name: &hmm.name,
                acc: hmm.acc.as_deref(),
            };
            tblout::targets(&mut tbl, &q, &res, i == 0).unwrap();
            tblout::domains(&mut dom, &q, &res, i == 0).unwrap();
        }
        for o in [&mut tbl, &mut dom] {
            tblout::tail(o, "hmmsearch", &qfile, &tfile, "-", "-", "-").unwrap();
        }
        ncases += 1;
        for (which, out) in [("tbl", &tbl), ("domtbl", &dom)] {
            if let Some(e) = compare(c[0], which, std::str::from_utf8(out).unwrap(), &mut nlines) {
                fails.push(e);
            }
        }
    }
    assert!(ncases >= 11, "only {ncases} hmmsearch cases");
    assert!(
        fails.is_empty(),
        "{} of {} tables differ:\n{}",
        fails.len(),
        2 * ncases,
        fails.join("\n")
    );
    eprintln!(
        "{ncases} cases, {} tables, {nlines} lines identical",
        2 * ncases
    );
}
