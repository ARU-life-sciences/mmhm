//! The Rust twin of `dev/ref/cmref_hb.c`: mmhm's CP9 HMMs, HMM bands, HMM banded scans and
//! alignments in the same format, so `cmp` against the C output checks them bit for bit.
//!
//!     cargo run --release --example cmdump_hb -- cp9 [-g] [--pass P] MODELS.cm
//!     cargo run --release --example cmdump_hb -- bands|scan|align [-g] [--tau X] [--win N] \
//!         [--pass P] [--inside] [--null3] [-T BITS] [--amx MB] MODELS.cm SEQS.fa

use std::io::Write;
use std::path::Path;

#[path = "../dev/cmdump_hb_fmt.rs"]
mod fmt;

const USAGE: &str = "usage: cmdump_hb cp9 [-g] [--pass P] MODELS.cm\n       \
    cmdump_hb bands|scan|align [-g] [--tau X] [--win N] [--pass P] [--inside] [--null3] [-T BITS] \
    [--amx MB] MODELS.cm SEQS.fa";

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let cmd = match args.first().map(|s| s.as_str()) {
        Some("cp9") => 'c',
        Some("bands") => 'b',
        Some("scan") => 's',
        Some("align") => 'a',
        _ => return Err(USAGE.into()),
    };
    let nfiles = if cmd == 'c' { 1 } else { 2 };
    if args.len() < 1 + nfiles {
        return Err(USAGE.into());
    }
    let (glocal, o) = fmt::parse_opts(&args[1..args.len() - nfiles])?;
    let cmfile = Path::new(&args[args.len() - nfiles]);
    let seqfile = (cmd != 'c').then(|| Path::new(&args[args.len() - 1]));
    let out = fmt::dump(cmd, glocal, &o, cmfile, seqfile)?;
    std::io::stdout().lock().write_all(out.as_bytes())?;
    Ok(())
}
