//! Check a pressed database's cache against its text, field by field and bit for bit:
//! `cache_roundtrip DB.hmm` (after `mmhm hmmpress DB.hmm`). Prints the models and striped
//! profiles compared and the seconds; exits 1 at the first difference.

#[path = "../dev/cache_cmp.rs"]
mod cmp;

fn main() {
    let db = std::env::args()
        .nth(1)
        .expect("usage: cache_roundtrip DB.hmm");
    let t = std::time::Instant::now();
    match cmp::round_trip(&db) {
        Ok((n, p)) => println!(
            "IDENTICAL {db}: {n} models, {p} striped profiles ({:.1} s)",
            t.elapsed().as_secs_f64()
        ),
        Err(e) => {
            println!("DIFFER {db}: {e}");
            std::process::exit(1);
        }
    }
}
