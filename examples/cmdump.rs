//! The Rust twin of `dev/ref/cmref.c`: dump mmhm's configured covariance models in the same
//! format, so `cmp` against the C output checks them bit for bit (the `flags` field is
//! Infernal's and is printed as `-` here).
//!
//!     cargo run --release --example cmdump -- config [-g] [--max|--nohmm] [-v] MODELS.cm

use std::io::{self, BufWriter, Write};

use mmhm::cm::{CmReader, Mode, config::configure};

#[path = "../dev/cmdump_fmt.rs"]
mod fmt;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 || args[0] != "config" {
        return Err("usage: cmdump config [-g] [--max|--nohmm] [-v] MODELS.cm".into());
    }
    let (mut glocal, mut max, mut verbose) = (false, false, false);
    for a in &args[1..args.len() - 1] {
        match a.as_str() {
            "-g" => glocal = true,
            "--max" => max = true,
            "--nohmm" => max = false,
            "-v" => verbose = true,
            _ => return Err(format!("unknown option {a}").into()),
        }
    }
    let mode = if glocal { Mode::Glocal } else { Mode::Local };
    let betas = if max { None } else { Some((1e-7, 1e-15)) };
    let mut r = CmReader::open(&args[args.len() - 1])?;
    let mut out = BufWriter::new(io::stdout().lock());
    while let Some(cm) = r.read()? {
        let c = configure(&cm, mode, betas)?;
        out.write_all(fmt::config(&c, verbose).as_bytes())?;
    }
    Ok(())
}
