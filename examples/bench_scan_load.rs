//! Where loading a database for hmmscan goes, stage by stage, on one thread:
//! `cargo run --release --example bench_scan_load -- DB.hmm`. Prints seconds for parsing the
//! text, `Profile::config`, `OProfile::convert`, `Filters::new` and the bytes each result holds.

use std::time::Instant;

use mmhm::dp::Filters;
use mmhm::{Bg, Mode, OProfile, Profile};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args()
        .nth(1)
        .ok_or("usage: bench_scan_load DB.hmm")?;
    let t = Instant::now();
    let mut models = Vec::new();
    for h in mmhm::HmmReader::open(&path)? {
        models.push(h?);
    }
    let parse = t.elapsed().as_secs_f64();
    let hmm_bytes: usize = models
        .iter()
        .map(|h| 4 * (h.mat.len() + h.ins.len() + 7 * h.t.len()))
        .sum();
    let (mut config, mut convert, mut filters, mut om_bytes) = (0.0, 0.0, 0.0, 0usize);
    for h in &models {
        let bg = Bg::new(h.alphabet);
        let t = Instant::now();
        let gm = Profile::config(h, &bg, 100, Mode::Local);
        config += t.elapsed().as_secs_f64();
        let t = Instant::now();
        let om = OProfile::convert(&gm);
        convert += t.elapsed().as_secs_f64();
        let t = Instant::now();
        let f = Filters::new(&om);
        filters += t.elapsed().as_secs_f64();
        om_bytes += om.rbv.len()
            + om.sbv.len()
            + 2 * (om.rwv.len() + om.twv.len())
            + 16 * (om.rf4.len() + om.tf4.len());
        drop(f);
    }
    let nodes: usize = models.iter().map(|h| h.m).sum();
    println!(
        "{path}\tmodels {}\tnodes {nodes}\tparse {parse:.2} s\tconfig {config:.2} s\tconvert {convert:.2} s\tfilters {filters:.2} s\tprobabilities {:.0} MB\tstriped (kept) {:.0} MB",
        models.len(),
        hmm_bytes as f64 / 1e6,
        om_bytes as f64 / 1e6
    );
    Ok(())
}
