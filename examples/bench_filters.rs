//! Time mmhm's MSV and Viterbi filters as `p7ref bench` times HMMER's: every model against every
//! sequence, one thread, profile conversion untimed; a pass is a score above 0 nats.
//!
//!     cargo run --release --example bench_filters -- MODELS.hmm SEQS.fa [--scalar]

#[cfg(x86simd)]
use std::time::Instant;

#[cfg(x86simd)]
use mmhm::HmmReader;
#[cfg(x86simd)]
use mmhm::bg::Bg;
#[cfg(x86simd)]
use mmhm::dp::avx2::{self, Avx2Profile};
#[cfg(x86simd)]
use mmhm::dp::{FilterScore, msv, vit};
#[cfg(x86simd)]
use mmhm::oprofile::OProfile;
#[cfg(x86simd)]
use mmhm::profile::{Mode, Profile};

#[cfg(x86simd)]
#[path = "../dev/p7dump_fmt.rs"]
mod fmt;

#[cfg(x86simd)]
fn pass(r: FilterScore) -> bool {
    r.score().is_some_and(|s| s > 0.0)
}

#[cfg(x86simd)]
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let scalar = args.iter().any(|a| a == "--scalar");
    let files: Vec<&String> = args.iter().filter(|a| !a.starts_with("--")).collect();
    let [models, seqs] = files.as_slice() else {
        return Err("usage: bench_filters MODELS.hmm SEQS.fa [--scalar]".into());
    };
    let hmms = HmmReader::open(models)?.read_all()?;
    let seqs = fmt::read_fasta(seqs, hmms[0].alphabet);
    let use_avx2 = !scalar && avx2::available();
    let (mut t_msv, mut t_vit) = (0.0, 0.0);
    let (mut n_msv, mut n_vit, mut pairs) = (0u64, 0u64, 0u64);
    let mut dp = Vec::new();
    for hmm in &hmms {
        let bg = Bg::new(hmm.alphabet);
        let gm = Profile::config(hmm, &bg, 100, Mode::Local);
        let mut om = OProfile::convert(&gm);
        let p = Avx2Profile::new(&om);
        let t = Instant::now();
        for (_, dsq) in &seqs {
            om.reconfig_length(dsq.len());
            let r = if use_avx2 {
                avx2::msv_filter(&om, &p, dsq, &mut dp)
            } else {
                msv::msv_filter_scalar(&om, dsq)
            };
            n_msv += pass(r) as u64;
        }
        t_msv += t.elapsed().as_secs_f64();
        let t = Instant::now();
        for (_, dsq) in &seqs {
            om.reconfig_length(dsq.len());
            let r = if use_avx2 {
                avx2::vit_filter(&om, &p, dsq, &mut dp)
            } else {
                vit::vit_filter_scalar(&om, dsq)
            };
            n_vit += pass(r) as u64;
        }
        t_vit += t.elapsed().as_secs_f64();
        pairs += seqs.len() as u64;
    }
    let what = if use_avx2 { "mmhm-avx2" } else { "mmhm-scalar" };
    println!(
        "{what}\tpairs {pairs}\tmsv {t_msv:.3} s ({n_msv} pass)\tvit {t_vit:.3} s ({n_vit} pass)"
    );
    Ok(())
}

/// The filters this times are the x86_64 vector ones.
#[cfg(not(x86simd))]
fn main() {
    eprintln!("bench_filters times the AVX2 filters: x86_64 builds only");
}
