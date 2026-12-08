//! Print one line per model as mmhm parses it, in the format of `dev/hmm_dump.py`.
//! usage: cargo run --release --example hmm_dump -- MODELS.hmm [...]

#[path = "../dev/hmm_dump_fmt.rs"]
mod fmt;

use std::io::Write;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    for path in std::env::args().skip(1) {
        for h in mmhm::HmmReader::open(&path)? {
            writeln!(
                out,
                "{}",
                fmt::dump_line(&h.map_err(|e| format!("{path}: {e}"))?)
            )?;
        }
    }
    Ok(())
}
