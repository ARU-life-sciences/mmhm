//! The Rust twin of `dev/ref/p7ref.c`: dump mmhm's profile, striped profile, null model and
//! per-target scores in the same format, so `cmp` against the C output checks them bit for bit.
//!
//!     cargo run --release --example p7dump -- profile MODELS.hmm
//!     cargo run --release --example p7dump -- scores MODELS.hmm SEQS.fa
//!     cargo run --release --example p7dump -- domains MODELS.hmm SEQS.fa
//!     cargo run --release --example p7dump -- longtarget MODELS.hmm SEQS.fa

use std::io::{self, BufWriter, Write};

use mmhm::HmmReader;

#[path = "../dev/p7dump_fmt.rs"]
mod fmt;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let usage =
        "usage: p7dump profile MODELS.hmm | p7dump scores|domains|longtarget MODELS.hmm SEQS.fa";
    let (mode, models) = match args.as_slice() {
        [m, f] if m == "profile" => (m.as_str(), f),
        [m, f, _] if m == "scores" || m == "domains" || m == "longtarget" => (m.as_str(), f),
        _ => return Err(usage.into()),
    };
    let hmms = HmmReader::open(models)?.read_all()?;
    let out = io::stdout().lock();
    let mut o = BufWriter::new(out);
    if mode == "profile" {
        for hmm in &hmms {
            fmt::dump_profile(&mut o, hmm)?;
        }
    } else if mode == "longtarget" {
        fmt::dump_longtarget(&mut o, &hmms, &args[2])?;
    } else {
        let Some(first) = hmms.first() else {
            return Ok(());
        };
        let seqs = fmt::read_fasta(&args[2], first.alphabet);
        if mode == "scores" {
            fmt::dump_scores(&mut o, &hmms, &seqs)?;
        } else {
            fmt::dump_domains(&mut o, &hmms, &seqs)?;
        }
    }
    o.flush()?;
    Ok(())
}
