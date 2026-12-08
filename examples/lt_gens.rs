//! Per model: nhmmer's window length and how many generations its Forward emissions take to
//! reach a fixed point (see `pipeline::longtarget::Generations`).
//!
//!     cargo run --release --example lt_gens -- MODELS.hmm

use mmhm::HmmReader;
use mmhm::pipeline::longtarget::{LongOptions, LongQuery};

fn main() {
    let path = std::env::args().nth(1).expect("usage: lt_gens MODELS.hmm");
    let o = LongOptions::default();
    for hmm in HmmReader::open(&path).unwrap().read_all().unwrap() {
        let q = LongQuery::new(&hmm, &o).unwrap();
        let g = q.generations();
        println!("{}\t{}\t{}\t{}", hmm.name, hmm.m, q.max_length, g.len());
    }
}
