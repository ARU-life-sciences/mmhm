//! Compressed sequence input: gzip (one member and several), BGZF and zstd give the same tables
//! as the plain file for all four programs, and a damaged or unsupported file is an error that
//! names it. HMMER reads `.gz` files through `gzip -dc`; mmhm recognises each format from its
//! first bytes. Checked by hand against HMMER 3.4 on the same `.gz` files (all four programs,
//! identical tables); HMMER exits 0 on a truncated `.gz` with what it read, mmhm refuses it.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

fn tmpdir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn gzip(text: &[u8]) -> Vec<u8> {
    let mut z = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    z.write_all(text).unwrap();
    z.finish().unwrap()
}

/// Two gzip members, split mid-record, as `cat a.gz b.gz` makes.
fn gzip_members(text: &[u8]) -> Vec<u8> {
    let mid = text.len() / 2;
    let mut v = gzip(&text[..mid]);
    v.extend(gzip(&text[mid..]));
    v
}

fn bgzf(text: &[u8], path: &Path) {
    let f = std::fs::File::create(path).unwrap();
    let mut w = mmft::io::bgzf::ParWriter::new(Box::new(f), 2, 6);
    w.write_all(text).unwrap();
    w.finish().unwrap();
}

/// The fixture's records, then `extra` random-DNA records of 1 Mb each (seeded), so that the
/// compressed file spans several of mmft's parallel-decoding chunks and BGZF blocks.
fn target_text(fixture: &str, extra: usize) -> Vec<u8> {
    let mut t = std::fs::read(data().join("seqs").join(fixture)).unwrap();
    let mut x: u64 = 0x9e3779b97f4a7c15;
    for r in 0..extra {
        t.extend(format!(">random{r} seeded filler\n").as_bytes());
        for i in 0..1_000_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            t.push(b"ACGT"[(x >> 62) as usize]);
            if i % 60 == 59 {
                t.push(b'\n');
            }
        }
        t.push(b'\n');
    }
    t
}

/// Writes `text` plain and in every compressed form; returns (label, path) pairs, plain first.
fn variants(dir: &Path, stem: &str, text: &[u8]) -> Vec<(&'static str, PathBuf)> {
    let p = |ext: &str| dir.join(format!("{stem}.{ext}"));
    std::fs::write(p("fa"), text).unwrap();
    std::fs::write(p("fa.gz"), gzip(text)).unwrap();
    std::fs::write(p("members.gz"), gzip_members(text)).unwrap();
    bgzf(text, &p("bgzf.gz"));
    std::fs::write(p("fa.zst"), zstd::encode_all(text, 3).unwrap()).unwrap();
    vec![
        ("plain", p("fa")),
        ("gzip", p("fa.gz")),
        ("gzip members", p("members.gz")),
        ("bgzf", p("bgzf.gz")),
        ("zstd", p("fa.zst")),
    ]
}

/// The tblout of a run, without the trailer lines that name the files or the run.
fn tbl(args: &[&str], seqs: &Path, cpu: &str, out: &Path) -> Vec<String> {
    let r = Command::new(env!("CARGO_BIN_EXE_mmhm"))
        .current_dir(data())
        .env("MM_NO_PROVENANCE", "1")
        .arg(args[0])
        .args(["--cpu", cpu, "-o", "/dev/null", "--tblout"])
        .arg(out)
        .args(&args[1..])
        .arg(seqs)
        .output()
        .unwrap();
    assert!(
        r.status.success(),
        "{args:?} {}: {}",
        seqs.display(),
        String::from_utf8_lossy(&r.stderr)
    );
    std::fs::read_to_string(out)
        .unwrap()
        .lines()
        .filter(|l| {
            ![
                "# Option settings:",
                "# Current dir:",
                "# Date:",
                "# Target file:",
                "# Query file:",
            ]
            .iter()
            .any(|p| l.starts_with(p))
        })
        .map(String::from)
        .collect()
}

/// A case: the subcommand and query, the target in each encoding (name, path), and the rows.
type Case<'a> = (Vec<&'a str>, Vec<(&'a str, PathBuf)>, usize);

#[test]
fn compressed_inputs_give_the_plain_tables() {
    let w = tmpdir("compressed");
    let protein = std::fs::read(data().join("seqs/globins45.fa")).unwrap();
    let cases: Vec<Case> = vec![
        (
            vec!["hmmsearch", "models/globins4.hmm"],
            variants(&w, "prot_hs", &protein),
            40,
        ),
        (
            vec!["hmmscan", "--no-cache", "models/mixed_protein.hmm"],
            variants(&w, "prot", &protein),
            40,
        ),
        (
            vec!["nhmmer", "models/MADE1.hmm"],
            variants(&w, "dna6", &target_text("dna_target.fa", 6)),
            4, // the bigger database pushes one E-value over the threshold
        ),
        (
            vec!["nhmmer", "--dna", "models/MADE1.hmm"],
            variants(&w, "dna0", &target_text("dna_target.fa", 0)),
            5,
        ),
        (
            vec!["nhmmscan", "--no-cache", "models/mixed_dna.hmm"],
            variants(
                &w,
                "query",
                &std::fs::read(data().join("seqs/scan_query.fa")).unwrap(),
            ),
            10,
        ),
    ];
    let mut n = 0;
    for (args, files, min_rows) in &cases {
        for cpu in ["0", "4"] {
            let want = tbl(args, &files[0].1, cpu, &w.join("plain.tbl"));
            let rows = want.iter().filter(|l| !l.starts_with('#')).count();
            assert!(rows >= *min_rows, "{args:?}: {rows} rows");
            for (label, path) in &files[1..] {
                let got = tbl(args, path, cpu, &w.join("got.tbl"));
                assert_eq!(got, want, "{args:?} --cpu {cpu}, {label}");
                n += 1;
            }
        }
    }
    assert_eq!(n, 40);
    let _ = std::fs::remove_dir_all(&w);
}

#[test]
fn damaged_or_unsupported_compression_is_an_error() {
    let w = tmpdir("compressed_bad");
    let text = target_text("dna_target.fa", 1);
    let gz = gzip(&text);
    let cases = [
        ("truncated.fa.gz", gz[..gz.len() / 2].to_vec(), "truncated"),
        (
            "badcrc.fa.gz",
            {
                let mut v = gz.clone();
                let n = v.len();
                v[n - 6] ^= 0xff; // the CRC-32 in the trailer
                v
            },
            "",
        ),
        (
            "x.fa.bz2",
            b"BZh91AY&SY\x00\x00".to_vec(),
            "bzip2 input is not supported",
        ),
        (
            "x.fa.xz",
            b"\xfd7zXZ\x00\x00\x00".to_vec(),
            "xz input is not supported",
        ),
    ];
    for (name, bytes, msg) in &cases {
        let path = w.join(name);
        std::fs::write(&path, bytes).unwrap();
        for args in [
            &["nhmmer", "--dna", "models/MADE1.hmm"][..],
            &["hmmsearch", "models/globins4.hmm"][..],
        ] {
            let r = Command::new(env!("CARGO_BIN_EXE_mmhm"))
                .current_dir(data())
                .args(args)
                .args(["--tblout", "/dev/null", "-o", "/dev/null"])
                .arg(&path)
                .output()
                .unwrap();
            let err = String::from_utf8_lossy(&r.stderr);
            assert!(!r.status.success(), "{name} {args:?} succeeded");
            assert!(
                err.contains(&path.display().to_string()) && err.contains(msg),
                "{name} {args:?}: {err}"
            );
        }
    }
    let _ = std::fs::remove_dir_all(&w);
}
