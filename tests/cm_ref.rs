//! Configured covariance models against Infernal 1.1.5: the `cmref config` dump of each fixture
//! in `tests/data/cm`, in each mode, is summarised in `tests/data/ref/cm_config.tsv` (made by
//! `dev/ref/cm_config_ref.sh` from Infernal itself). mmhm's dump must give the same length and
//! weighted byte sum. To find a difference, compare `target/cmref config MODE FILE` with
//! `cargo run --example cmdump -- config MODE FILE` (add `-v` to both for full arrays).

use std::path::Path;

use mmhm::cm::{Mode, config::configure, read_cms};

#[path = "../dev/cmdump_fmt.rs"]
mod fmt;

fn wsum(b: &[u8]) -> u64 {
    b.iter().enumerate().fold(0u64, |h, (i, &x)| {
        h.wrapping_add((x as u64).wrapping_mul(2 * i as u64 + 1))
    })
}

#[test]
fn configured_models_match_infernal() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let want = std::fs::read_to_string(data.join("ref/cm_config.tsv")).unwrap();
    let mut n = 0;
    for line in want.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (file, opts, len, hash) = (f[0], f[1], f[2].parse::<usize>().unwrap(), f[3]);
        let mode = if opts.contains("-g") {
            Mode::Glocal
        } else {
            Mode::Local
        };
        let betas = if opts.contains("--max") {
            None
        } else {
            Some((1e-7, 1e-15))
        };
        let mut dump = String::new();
        for cm in read_cms(data.join("cm").join(file)).unwrap() {
            dump.push_str(&fmt::config(&configure(&cm, mode, betas).unwrap(), false));
        }
        assert_eq!(dump.len(), len, "{file} {opts}: dump length");
        assert_eq!(
            format!("{:016x}", wsum(dump.as_bytes())),
            hash,
            "{file} {opts}: dump differs"
        );
        n += 1;
    }
    assert_eq!(n, 4);
}

#[test]
fn old_and_foreign_formats_are_refused() {
    use mmhm::cm::CmReader;
    let one_oh = "INFERNAL-1 [1.0]\nNAME x\n";
    let e = CmReader::new(one_oh.as_bytes())
        .read()
        .unwrap_err()
        .to_string();
    assert!(e.contains("only Infernal 1.1 (INFERNAL1/a)"), "{e}");
    let cove = "### cove V2\n72 \tnodes\n";
    let e = CmReader::new(cove.as_bytes())
        .read()
        .unwrap_err()
        .to_string();
    assert!(e.contains("not an Infernal 1.1 CM file"), "{e}");
    assert!(CmReader::new(&b""[..]).read().unwrap().is_none());
}
