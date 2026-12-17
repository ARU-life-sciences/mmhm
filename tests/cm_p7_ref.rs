//! cmsearch's HMM filter stages (`mmhm::cm::p7filter`) against Infernal 1.1.5: thresholds,
//! SSV windows, filter scores, merged windows, glocal Forward and Backward scores, envelopes and
//! the pipeline's counters, bit for bit. The goldens are Infernal's own dumps
//! (`dev/ref/build_p7ref.sh`, `MM_P7DUMP=... cmsearch_dump --cpu 0 --notrunc [options]`);
//! `tandem.fa` holds tRNAs of `mrum-tRNAs10.fa` back to back, so that envelope definition has to
//! split regions by stochastic traceback.
//!
//! Off glibc the dumps are not compared: they hold values Infernal works out with
//! `logf`/`expf`/`exp` (Forward and bias filter scores, P-values), recorded with glibc, and
//! macOS's libm rounds a few of them one unit in the last place differently (on the Intel runner
//! in the tandem cases, on Apple silicon a Forward score in the targets cases; 2026-12-17). The
//! reports and tables built from them are still compared there (`tests/cm_ref.rs`).

#[path = "../dev/cmp7dump_fmt.rs"]
mod fmt;

const CM: &str = "tests/data/cm/tRNA5.c.cm";

fn args(opts: &str) -> Vec<String> {
    opts.split_whitespace().map(String::from).collect()
}

fn check(golden: &str, seqs: &str, opts: &str) {
    let o = fmt::DumpOpts::parse(&args(opts)).unwrap();
    let got = fmt::dump(CM, seqs, &o).unwrap();
    let want = std::fs::read_to_string(format!("tests/data/ref/{golden}")).unwrap();
    let (g, w): (Vec<&str>, Vec<&str>) = (got.lines().collect(), want.lines().collect());
    for (i, (a, b)) in g.iter().zip(&w).enumerate() {
        assert_eq!(a, b, "{golden}, line {}", i + 1);
    }
    assert_eq!(g.len(), w.len(), "{golden}: line count");
}

#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_env = "gnu")),
    ignore = "Infernal's values were recorded with glibc; another libm rounds some exp/log results differently"
)]
fn targets_default() {
    check("cm_p7_targets.tsv", "tests/data/cm/targets.fa", "");
}

#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_env = "gnu")),
    ignore = "Infernal's values were recorded with glibc; another libm rounds some exp/log results differently"
)]
fn targets_viterbi_tier() {
    check("cm_p7_targets_Z30.tsv", "tests/data/cm/targets.fa", "-Z 30");
}

#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_env = "gnu")),
    ignore = "Infernal's values were recorded with glibc; another libm rounds some exp/log results differently"
)]
fn tandem_default() {
    check("cm_p7_tandem.tsv", "tests/data/cm/tandem.fa", "");
}

#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_env = "gnu")),
    ignore = "Infernal's values were recorded with glibc; another libm rounds some exp/log results differently"
)]
fn tandem_mid() {
    check(
        "cm_p7_tandem_mid.tsv",
        "tests/data/cm/tandem.fa",
        "--mid --Fmid 0.2",
    );
}

/// The MSV and envelope bias filters, off by default, and Viterbi forced on.
#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_env = "gnu")),
    ignore = "Infernal's values were recorded with glibc; another libm rounds some exp/log results differently"
)]
fn tandem_bias_filters() {
    check(
        "cm_p7_tandem_bias.tsv",
        "tests/data/cm/tandem.fa",
        "--doF1b --F1b 0.1 --F2 0.1 --doF5b --F5b 0.001",
    );
}

/// The thresholds of every search space tier, `--FZ`, `--mid`, `--rfam`, `--max`, `--nohmm`
/// and the options for single filters.
#[test]
fn thresholds() {
    let want = std::fs::read_to_string("tests/data/ref/cm_p7_thresholds.tsv").unwrap();
    let mut n = 0;
    for line in want.lines() {
        let (opts, th) = line.split_once('\t').unwrap();
        let o = fmt::DumpOpts::parse(&args(opts)).unwrap();
        let got = fmt::dump(CM, "tests/data/cm/targets.fa", &o).unwrap();
        assert_eq!(got.lines().next().unwrap(), th, "options '{opts}'");
        n += 1;
    }
    assert_eq!(n, 22);
}

#[test]
fn hexa_matches_printf() {
    for (x, s) in [
        (1.0, "0x1p+0"),
        (0.35, "0x1.6666666666666p-2"),
        (-5.282, "-0x1.520c49ba5e354p+2"),
        (0.0, "0x0p+0"),
        (1e-4, "0x1.a36e2eb1c432dp-14"),
        (f64::NAN, "nan"),
        (f64::NEG_INFINITY, "-inf"),
        (5e-324, "0x0.0000000000001p-1022"),
    ] {
        assert_eq!(fmt::hexa(x), s);
    }
}
