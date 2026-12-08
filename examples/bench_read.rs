//! Time the model reader: `cargo run --release --example bench_read -- [--all] MODELS.hmm [...]`.
//! Without `--all`, models are read one at a time (the iterator); with it, `read_all` parses
//! batches in parallel on rayon's pool (RAYON_NUM_THREADS). Prints models, nodes and seconds.

use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let all = args.first().is_some_and(|a| a == "--all");
    if all {
        args.remove(0);
    }
    for path in args {
        let t = Instant::now();
        let mut r = mmhm::HmmReader::open(&path)?;
        let (n, nodes) = if all {
            let v = r.read_all()?;
            (v.len(), v.iter().map(|h| h.m).sum::<usize>())
        } else {
            let (mut n, mut nodes) = (0, 0);
            for h in r {
                n += 1;
                nodes += h?.m;
            }
            (n, nodes)
        };
        let mode = if all { "read_all" } else { "serial" };
        println!(
            "{path}\t{mode}\tmodels {n}\tnodes {nodes}\t{:.3} s",
            t.elapsed().as_secs_f64()
        );
    }
    Ok(())
}
