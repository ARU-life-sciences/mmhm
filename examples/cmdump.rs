//! The Rust twin of `dev/ref/cmref.c`: dump mmhm's configured covariance models, or scan
//! sequences with them, in the same format, so `cmp` against the C output checks them bit for
//! bit (the `flags` field of `config` is Infernal's and is printed as `-` here).
//!
//!     cargo run --release --example cmdump -- config [-g] [--max|--nohmm] [-v] MODELS.cm
//!     cargo run --release --example cmdump -- scan [-g] [--max|--nohmm] [--inside] \
//!         [--qdb 0|1|2] [--null3] [-T BITS] MODELS.cm SEQS.fa

use std::io::{self, BufWriter, Write};

use mmhm::alphabet::Alphabet;
use mmhm::cm::scan::{Bands, ScanOpts};
use mmhm::cm::{CmReader, Mode, config::configure};
use mmhm::seqfile::read_fasta;

#[path = "../dev/cmdump_fmt.rs"]
mod fmt;

const USAGE: &str = "usage: cmdump config [-g] [--max|--nohmm] [-v] MODELS.cm\n       \
    cmdump scan [-g] [--max|--nohmm] [--inside] [--qdb 0|1|2] [--null3] [-T BITS] MODELS.cm SEQS.fa";

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 || (args[0] != "config" && args[0] != "scan") {
        return Err(USAGE.into());
    }
    let is_scan = args[0] == "scan";
    let nfiles = if is_scan { 2 } else { 1 };
    if args.len() < 1 + nfiles {
        return Err(USAGE.into());
    }
    let (mut glocal, mut max, mut verbose, mut inside, mut null3) =
        (false, false, false, false, false);
    let (mut bands, mut cutoff) = (Bands::None, 0.0f32);
    let opts = &args[1..args.len() - nfiles];
    let mut i = 0;
    while i < opts.len() {
        match opts[i].as_str() {
            "-g" => glocal = true,
            "--max" => max = true,
            "--nohmm" => max = false,
            "-v" => verbose = true,
            "--inside" => inside = true,
            "--null3" => null3 = true,
            "--qdb" if i + 1 < opts.len() => {
                i += 1;
                bands = match opts[i].as_str() {
                    "0" => Bands::None,
                    "1" => Bands::Tight,
                    "2" => Bands::Loose,
                    b => return Err(format!("--qdb {b}: 0, 1 or 2").into()),
                };
            }
            "-T" if i + 1 < opts.len() => {
                i += 1;
                cutoff = opts[i].parse()?;
            }
            a => return Err(format!("unknown option {a}").into()),
        }
        i += 1;
    }
    let mode = if glocal { Mode::Glocal } else { Mode::Local };
    let betas = if max { None } else { Some((1e-7, 1e-15)) };
    let mut r = CmReader::open(&args[args.len() - nfiles])?;
    let seqs = if is_scan {
        read_fasta(&args[args.len() - 1], Alphabet::Rna)?
    } else {
        Vec::new()
    };
    let mut out = BufWriter::new(io::stdout().lock());
    while let Some(cm) = r.read()? {
        let c = configure(&cm, mode, betas)?;
        if !is_scan {
            out.write_all(fmt::config(&c, verbose).as_bytes())?;
            continue;
        }
        let o = ScanOpts {
            bands,
            cutoff,
            null3,
        };
        out.write_all(fmt::scan(&c, &seqs, inside, &o).as_bytes())?;
    }
    Ok(())
}
