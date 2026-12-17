//! The Rust twin of `dev/ref/cmref_hb.c`: mmhm's CP9 HMMs, HMM bands, HMM banded scans and
//! alignments in the same format, so `cmp` against the C output checks them bit for bit.
//!
//!     cargo run --release --example cmdump_hb -- cp9 [-g] MODELS.cm
//!     cargo run --release --example cmdump_hb -- bands|scan|align [-g] [--tau X] [--win N] \
//!         [--inside] [--null3] [-T BITS] MODELS.cm SEQS.fa

use std::io::{self, BufWriter, Write};

use mmhm::alphabet::Alphabet;
use mmhm::cm::cp9::Cp9;
use mmhm::cm::{CmReader, Mode, config::configure};
use mmhm::seqfile::read_fasta;

#[path = "../dev/cmdump_hb_fmt.rs"]
mod fmt;

const USAGE: &str = "usage: cmdump_hb cp9 [-g] MODELS.cm\n       \
    cmdump_hb bands|scan|align [-g] [--tau X] [--win N] [--inside] [--null3] [-T BITS] [--amx MB] MODELS.cm SEQS.fa";

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        return Err(USAGE.into());
    }
    let cmd = match args[0].as_str() {
        "cp9" => 'c',
        "bands" => 'b',
        "scan" => 's',
        "align" => 'a',
        _ => return Err(USAGE.into()),
    };
    let nfiles = if cmd == 'c' { 1 } else { 2 };
    if args.len() < 1 + nfiles {
        return Err(USAGE.into());
    }
    let mut glocal = false;
    let mut o = fmt::Opts {
        tau: 5e-6,
        win: 0,
        inside: false,
        null3: false,
        cutoff: 0.0,
        amx: 0.0,
    };
    let opts = &args[1..args.len() - nfiles];
    let mut i = 0;
    while i < opts.len() {
        match opts[i].as_str() {
            "-g" => glocal = true,
            "--inside" => o.inside = true,
            "--null3" => o.null3 = true,
            "--tau" if i + 1 < opts.len() => {
                i += 1;
                o.tau = opts[i].parse()?;
            }
            "--win" if i + 1 < opts.len() => {
                i += 1;
                o.win = opts[i].parse()?;
            }
            "--amx" if i + 1 < opts.len() => {
                i += 1;
                o.amx = opts[i].parse()?;
            }
            "-T" if i + 1 < opts.len() => {
                i += 1;
                o.cutoff = opts[i].parse()?;
            }
            a => return Err(format!("unknown option {a}").into()),
        }
        i += 1;
    }
    let mode = if glocal { Mode::Glocal } else { Mode::Local };
    let mut r = CmReader::open(&args[args.len() - nfiles])?;
    let seqs = if cmd != 'c' {
        read_fasta(&args[args.len() - 1], Alphabet::Rna)?
    } else {
        Vec::new()
    };
    let mut out = BufWriter::new(io::stdout().lock());
    while let Some(cm) = r.read()? {
        let c = configure(&cm, mode, Some((1e-7, 1e-15)))?;
        let h = Cp9::for_model(&cm, &c);
        let mut s = String::new();
        if cmd == 'c' {
            s = fmt::cp9(&c, &h);
        } else {
            fmt::run(&c, &h, &seqs, cmd, &o, &mut s);
        }
        out.write_all(s.as_bytes())?;
    }
    Ok(())
}
