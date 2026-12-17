//! HMM banded CM search and alignment against Infernal 1.1.5, from `tests/data/ref/cm_hb.tsv`,
//! which `dev/ref/cm_hb_golden.sh` makes with Infernal itself (`dev/ref/cmref_hb.c`): per case
//! the length and weighted byte sum of a `cmref_hb` dump of tRNA5 over `targets.fa` and its
//! reverse complement: the CP9 HMM, HMM bands, HMM banded CYK and Inside scans and HMM banded
//! alignments (parse trees, scores, PP strings, the CYK fallback). To find a difference, compare
//! `target/cmref_hb CMD OPTS ...` with `cargo run --release --example cmdump_hb -- CMD OPTS ...`.

use std::path::Path;

#[path = "../dev/cmdump_hb_fmt.rs"]
mod fmt;

fn wsum(b: &[u8]) -> u64 {
    b.iter().enumerate().fold(0u64, |h, (i, &x)| {
        h.wrapping_add((x as u64).wrapping_mul(2 * i as u64 + 1))
    })
}

/// Checks the golden lines for command `cmd` (cp9, bands, scan, align).
fn check(cmd: &str) {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let want = std::fs::read_to_string(data.join("ref/cm_hb.tsv")).unwrap();
    let c = match cmd {
        "cp9" => 'c',
        "bands" => 'b',
        "scan" => 's',
        _ => 'a',
    };
    let mut n = 0;
    for line in want.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] != cmd {
            continue;
        }
        let (opts, targets) = (f[1], f[2]);
        let (len, hash) = (f[3].parse::<usize>().unwrap(), f[4]);
        let args: Vec<String> = opts.split_whitespace().map(String::from).collect();
        let (glocal, o) = fmt::parse_opts(&args).unwrap();
        let dump = fmt::dump(
            c,
            glocal,
            &o,
            &data.join("cm/tRNA5.c.cm"),
            Some(&data.join("cm").join(targets)),
        )
        .unwrap();
        assert_eq!(dump.len(), len, "{cmd} {opts}: dump length");
        assert_eq!(
            format!("{:016x}", wsum(dump.as_bytes())),
            hash,
            "{cmd} {opts}: dump differs"
        );
        n += 1;
    }
    assert!(n > 0, "no {cmd} goldens");
}

#[test]
fn cp9_hmms_match_infernal() {
    check("cp9");
}

#[test]
fn hmm_bands_match_infernal() {
    check("bands");
}

#[test]
fn hb_scans_match_infernal() {
    check("scan");
}

#[test]
fn hb_alignments_match_infernal() {
    check("align");
}
