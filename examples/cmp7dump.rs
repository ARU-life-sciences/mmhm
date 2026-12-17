//! The Rust twin of Infernal patched by `dev/ref/infernal_dump.patch`: dump cmsearch's HMM
//! filter stages (thresholds, windows, scores, envelopes and counters) for every model and
//! both strands of every sequence, so `cmp` against the C dump checks them bit for bit.
//!
//!     cargo run --release --example cmp7dump -- [-Z MB] [--FZ MB] [--mid [--Fmid P]] [--rfam] \
//!         [--max] [--nohmm] [--F1 P ... --F6 P] [--noF1 ...] MODELS.cm SEQS.fa
//!
//! compared with `MM_P7DUMP=c.tsv cmsearch_dump --cpu 0 --notrunc [the same options] MODELS.cm
//! SEQS.fa`.

use std::io::Write;

#[path = "../dev/cmp7dump_fmt.rs"]
mod fmt;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 {
        return Err("usage: cmp7dump [cmsearch's filter options] MODELS.cm SEQS.fa".into());
    }
    let n = args.len();
    let o = fmt::DumpOpts::parse(&args[..n - 2])?;
    let out = fmt::dump(&args[n - 2], &args[n - 1], &o)?;
    std::io::stdout().lock().write_all(out.as_bytes())?;
    Ok(())
}
