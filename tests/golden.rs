//! The golden tables: hmmsearch's `--tblout` and `--domtblout`, and nhmmer's `--tblout`, for
//! every case in `tests/data/cases.tsv`, byte for byte, apart from the three trailer lines
//! that vary between HMMER runs too (`# Option settings`, `# Current dir`, `# Date`).

use std::path::{Path, PathBuf};

use mmhm::HmmReader;
use mmhm::pipeline::longtarget::{LongOptions, Strands, nhmmer};
use mmhm::pipeline::nhmmscan::{ScanDb, Sched, nhmmscan};
use mmhm::pipeline::search::{search, search_serial};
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

/// hmmsearch keeps a finished query's workspace on the thread for the next one (matrices,
/// domain definition, length table). A query run after others on the same thread, among them
/// a larger model with `--max`, a different target set and the threads' split of a few
/// models, gives the tables it gives on a fresh thread, byte for byte.
#[test]
fn hmmsearch_workspace_reuse_leaves_no_trace() {
    let read = |m: &str, s: &str| {
        let hmms = HmmReader::open(data().join(m)).unwrap().read_all().unwrap();
        let seqs = read_fasta(data().join(s).to_str().unwrap(), hmms[0].alphabet).unwrap();
        (hmms, seqs)
    };
    let tables = |hmms: &[mmhm::Hmm], seqs: &[mmhm::seqfile::Seq], opts: &Options| {
        let (mut tbl, mut dom) = (Vec::new(), Vec::new());
        for (i, hmm) in hmms.iter().enumerate() {
            let res = search_serial(hmm, seqs, opts).unwrap();
            let q = Query {
                name: &hmm.name,
                acc: hmm.acc.as_deref(),
            };
            tblout::targets(&mut tbl, &q, &res, i == 0).unwrap();
            tblout::domains(&mut dom, &q, &res, i == 0).unwrap();
        }
        (tbl, dom)
    };
    let (globins, g45) = read("models/globins4.hmm", "seqs/globins45.fa");
    let (te, sub) = read("models/te_hat42.hmm", "seqs/te_subnormal.fa");
    let (pk, less) = read("models/Pkinase.hmm", "seqs/7LESS_DROME.fa");
    let max = Options {
        max: true,
        ..Options::default()
    };
    let opts = Options::default();
    let fresh = std::thread::spawn({
        let (globins, g45, opts) = (globins.clone(), g45.clone(), opts.clone());
        move || tables(&globins, &g45, &opts)
    })
    .join()
    .unwrap();
    let after = std::thread::spawn(move || {
        tables(&te, &sub, &max);
        tables(&pk, &less, &opts);
        let _ = search(&te[0], &sub, &max).unwrap();
        tables(&globins, &g45, &opts)
    })
    .join()
    .unwrap();
    assert!(fresh.0.len() > 1000, "too few hits to tell");
    assert_eq!(
        String::from_utf8_lossy(&fresh.0),
        String::from_utf8_lossy(&after.0)
    );
    assert_eq!(
        String::from_utf8_lossy(&fresh.1),
        String::from_utf8_lossy(&after.1)
    );
}

/// nhmmer's options as the cases use them; returns (options, model path, target path).
fn parse_nhmmer(args: &[&str]) -> (LongOptions, String, String) {
    let mut o = LongOptions::default();
    let mut pos = Vec::new();
    let mut it = args.iter();
    while let Some(&a) = it.next() {
        let mut val = || it.next().unwrap().parse::<f64>().unwrap();
        match a {
            "-E" => o.rep = Thresh::E(val()),
            "-T" => o.rep = Thresh::T(val()),
            "--incE" => o.inc = Thresh::E(val()),
            "-Z" => o.z = Some(val()),
            "--max" => o.max = true,
            "--nobias" => o.nobias = true,
            "--nonull2" => o.nonull2 = true,
            "--watson" => o.strands = Strands::Top,
            "--crick" => o.strands = Strands::Bottom,
            "--w_length" => o.w_length = Some(val() as usize),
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

/// nhmmer's `--tblout` for every nhmmer case, on 1, 3 and 8 threads: the hits must not depend
/// on how the blocks are shared out.
#[test]
fn nhmmer_tables_match_hmmer() {
    let cases = std::fs::read_to_string(data().join("cases.tsv")).unwrap();
    let mut fails = Vec::new();
    let (mut ncases, mut nlines) = (0, 0);
    for line in cases
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let c: Vec<&str> = line.split('\t').collect();
        if c[1] != "nhmmer" {
            continue;
        }
        let args: Vec<&str> = c[2].split_whitespace().collect();
        let (opts, qfile, tfile) = parse_nhmmer(&args);
        let hmms = HmmReader::open(data().join(&qfile))
            .unwrap()
            .read_all()
            .unwrap();
        let seqs = read_fasta(data().join(&tfile).to_str().unwrap(), hmms[0].alphabet).unwrap();
        for nt in [1, 3, 8] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(nt)
                .build()
                .unwrap();
            let mut tbl = Vec::new();
            for (i, hmm) in hmms.iter().enumerate() {
                let res = pool.install(|| nhmmer(hmm, &seqs, &opts)).unwrap();
                let q = Query {
                    name: &hmm.name,
                    acc: hmm.acc.as_deref(),
                };
                tblout::targets_long(&mut tbl, &q, &res, i == 0).unwrap();
            }
            tblout::tail(&mut tbl, "nhmmer", &qfile, &tfile, "-", "-", "-").unwrap();
            let got = std::str::from_utf8(&tbl).unwrap();
            if let Some(e) = compare(c[0], "tbl", got, &mut nlines) {
                fails.push(format!("{nt} threads: {e}"));
            }
        }
        ncases += 1;
    }
    assert!(ncases >= 6, "only {ncases} nhmmer cases");
    assert!(
        fails.is_empty(),
        "{} of {} runs differ:\n{}",
        fails.len(),
        3 * ncases,
        fails.join("\n")
    );
    eprintln!("{ncases} cases x 3 thread counts, {nlines} lines identical");
}

/// nhmmscan's options as the cases use them (nhmmer's, plus what nhmmscan accepts and
/// ignores); returns (options, database path, query path).
fn parse_nhmmscan(args: &[&str]) -> (LongOptions, String, String) {
    let mut o = LongOptions::default();
    let mut pos = Vec::new();
    let mut it = args.iter();
    while let Some(&a) = it.next() {
        let mut val = || it.next().unwrap().parse::<f64>().unwrap();
        match a {
            "-E" => o.rep = Thresh::E(val()),
            "-T" => o.rep = Thresh::T(val()),
            "--incE" => o.inc = Thresh::E(val()),
            "--incT" => o.inc = Thresh::T(val()),
            "-Z" => o.z = Some(val()),
            "--max" => o.max = true,
            "--nobias" => o.nobias = true,
            "--nonull2" => o.nonull2 = true,
            "--F1" => o.f1 = Some(val()),
            "--F2" => o.f2 = Some(val()),
            "--F3" => o.f3 = Some(val()),
            "--watson" => o.strands = Strands::Top,
            "--crick" => o.strands = Strands::Bottom,
            "--w_length" => o.w_length = Some(val() as usize),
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

/// nhmmscan's `--tblout` for every nhmmscan case, on 1, 3 and 8 threads: the hits must not
/// depend on how the (sequence, model) pairs and their windows are shared out.
#[test]
fn nhmmscan_tables_match_hmmer() {
    let cases = std::fs::read_to_string(data().join("cases.tsv")).unwrap();
    let mut fails = Vec::new();
    let (mut ncases, mut nlines) = (0, 0);
    for line in cases
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let c: Vec<&str> = line.split('\t').collect();
        if c[1] != "nhmmscan" {
            continue;
        }
        let args: Vec<&str> = c[2].split_whitespace().collect();
        let (opts, dbfile, qfile) = parse_nhmmscan(&args);
        let hmms = HmmReader::open(data().join(&dbfile))
            .unwrap()
            .read_all()
            .unwrap();
        let seqs = read_fasta(data().join(&qfile).to_str().unwrap(), hmms[0].alphabet).unwrap();
        for nt in [1, 3, 8] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(nt)
                .build()
                .unwrap();
            let results = pool
                .install(|| ScanDb::new(&hmms, &opts).map(|db| db.search(&seqs)))
                .unwrap();
            let mut tbl = Vec::new();
            for (i, (sq, res)) in seqs.iter().zip(results).enumerate() {
                let q = Query {
                    name: &sq.name,
                    acc: None,
                };
                tblout::targets_scan(&mut tbl, &q, &res.unwrap(), i == 0).unwrap();
            }
            tblout::tail_scan(&mut tbl, "nhmmscan", &qfile, &dbfile, "-", "-", "-").unwrap();
            let got = std::str::from_utf8(&tbl).unwrap();
            if let Some(e) = compare(c[0], "tbl", got, &mut nlines) {
                fails.push(format!("{nt} threads: {e}"));
            }
        }
        ncases += 1;
    }
    assert!(ncases >= 14, "only {ncases} nhmmscan cases");
    assert!(
        fails.is_empty(),
        "{} of {} runs differ:\n{}",
        fails.len(),
        3 * ncases,
        fails.join("\n")
    );
    eprintln!("{ncases} cases x 3 thread counts, {nlines} lines identical");
}

/// Every way of scheduling the windows gives the same hits and counts as scoring each call
/// whole, in order (HMMER's order): the windows of a call after its first rescored envelope
/// and the calls past the fixed point batched (the default), or one at a time
/// (`MMHM_NOPAIR`'s path), and batched with no memory budget, so that 8 threads take turns
/// with one set of domain definition's matrices. Through the library, generous thresholds,
/// null2 on and off, both databases, a strand alone; at -E 1e4 that is 1634 hits, many past
/// an envelope rescored in the same call.
#[test]
fn nhmmscan_schedules_match_whole_calls() {
    let mut total = 0;
    for (db, max, nonull2, strands) in [
        ("models/mixed_dna.hmm", true, false, Strands::Both),
        ("models/mixed_dna.hmm", false, false, Strands::Both),
        ("models/mixed_dna.hmm", false, true, Strands::Both),
        ("models/mixed_dna.hmm", false, false, Strands::Bottom),
        ("models/scan/scan_rna.hmm", true, false, Strands::Both),
    ] {
        let hmms = HmmReader::open(data().join(db))
            .unwrap()
            .read_all()
            .unwrap();
        let seqs = read_fasta(
            data().join("seqs/scan_query.fa").to_str().unwrap(),
            hmms[0].alphabet,
        )
        .unwrap();
        let o = LongOptions {
            max,
            nonull2,
            strands,
            rep: Thresh::E(1e4),
            ..LongOptions::default()
        };
        let sdb = ScanDb::new(&hmms, &o).unwrap();
        let run = |s: Sched| -> Vec<_> {
            sdb.search_with(&seqs, s)
                .into_iter()
                .map(|r| r.unwrap())
                .collect()
        };
        let want = run(Sched::WholeCalls);
        let lib = nhmmscan(&hmms, &seqs, &o).unwrap();
        // no memory budget: every window that needs domain definition's matrices waits for
        // the one set, so the threads take turns with it
        let mut tight = ScanDb::new(&hmms, &o).unwrap();
        tight.mem_sets = Some(0.0);
        let tight: Vec<_> = rayon::ThreadPoolBuilder::new()
            .num_threads(8)
            .build()
            .unwrap()
            .install(|| tight.search_with(&seqs, Sched::Batched))
            .into_iter()
            .map(|r| r.unwrap())
            .collect();
        for (sched, got) in [
            ("batched", run(Sched::Batched)),
            ("one by one", run(Sched::OneByOne)),
            ("nhmmscan()", lib),
            ("batched, no memory budget, 8 threads", tight),
        ] {
            let what = format!("{db} max={max} nonull2={nonull2} {strands:?} {sched}");
            assert_eq!(want.len(), got.len(), "{what}");
            for (x, y) in want.iter().zip(&got) {
                assert_eq!(x.counts, y.counts, "{what}");
                assert_eq!(x.dup, y.dup, "{what}");
                assert_eq!(x.hits.len(), y.hits.len(), "{what}");
                for (h, k) in x.hits.iter().zip(&y.hits) {
                    let key = |h: &mmhm::tophits::Hit| {
                        (
                            h.name.clone(),
                            h.dcl[0].ienv,
                            h.dcl[0].jenv,
                            h.dcl[0].iali,
                            h.dcl[0].jali,
                            h.score.to_bits(),
                            h.lnp.to_bits(),
                        )
                    };
                    assert_eq!(key(h), key(k), "{what}");
                }
            }
        }
        total += want.iter().map(|r| r.hits.len()).sum::<usize>();
    }
    assert!(total > 1500, "{total} hits");
}
