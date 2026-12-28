//! Time the Forward/Backward kernels per DP cell, as HMMER's `fwdback_benchmark` does: every model
//! (local multihit, configured for length L) against N random sequences of length L drawn from
//! the background frequencies, or against the sequences of a FASTA file. Reports ns per cell
//! (M x L) for the 4-lane kernels one problem at a time (`forward`, `backward`) and for the
//! batched ones (`forward_batch`, `backward_batch`, 64 problems a batch, paired on AVX2).
//!
//!     cargo run --release --example bench_fwdback -- MODELS.hmm [SEQS.fa] [-L 400] [-N 2000]
//!         [--full] [--seed 42] [--only 4|batch]

use std::time::Instant;

use mmhm::dp::fwdback::{
    BckJob, FMatrix, FwdJob, backward, backward_batch, forward, forward_batch,
};
use mmhm::{Bg, HmmReader, Mode, OProfile, Profile};

#[path = "../dev/p7dump_fmt.rs"]
mod fmt;

/// xorshift64*: the random sequences only need to be the same from run to run.
struct Rng(u64);

impl Rng {
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        (self.0.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn iid(rng: &mut Rng, f: &[f32], l: usize) -> Vec<u8> {
    (0..l)
        .map(|_| {
            let mut u = rng.unit();
            for (x, &p) in f.iter().enumerate() {
                u -= p as f64;
                if u < 0.0 {
                    return x as u8;
                }
            }
            (f.len() - 1) as u8
        })
        .collect()
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (mut l, mut n, mut seed, mut full) = (400usize, 2000usize, 42u64, false);
    let (mut four, mut batch) = (true, true);
    let mut files = Vec::new();
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "-L" => l = it.next().ok_or("-L N")?.parse()?,
            "-N" => n = it.next().ok_or("-N N")?.parse()?,
            "--seed" => seed = it.next().ok_or("--seed S")?.parse()?,
            "--full" => full = true,
            "--only" => match it.next().map(String::as_str) {
                Some("4") => batch = false,
                Some("batch") => four = false,
                _ => return Err("--only 4|batch".into()),
            },
            _ => files.push(a.clone()),
        }
    }
    let Some(models) = files.first() else {
        return Err("usage: bench_fwdback MODELS.hmm [SEQS.fa] [-L 400] [-N 2000] [--full]".into());
    };
    let hmms = HmmReader::open(models)?.read_all()?;
    let mut rng = Rng(seed.max(1));
    let mut t = [0f64; 4];
    let mut cells = 0f64;
    let mut check = 0f64;
    for hmm in &hmms {
        let bg = Bg::new(hmm.alphabet);
        let seqs: Vec<Vec<u8>> = match files.get(1) {
            Some(p) => fmt::read_fasta(p, hmm.alphabet)
                .into_iter()
                .map(|s| s.1)
                .collect(),
            None => (0..n).map(|_| iid(&mut rng, &bg.f, l)).collect(),
        };
        let gm = Profile::config(hmm, &bg, l, Mode::Local);
        let mut om = OProfile::convert(&gm);
        let mut fwd = FMatrix::new();
        let mut bck = FMatrix::new();
        cells += seqs.iter().map(|d| (hmm.m * d.len()) as f64).sum::<f64>();
        for dsq in seqs.iter().filter(|_| four) {
            om.reconfig_length(dsq.len());
            let s = Instant::now();
            let f = forward(&om, dsq, &mut fwd, full);
            t[0] += s.elapsed().as_secs_f64();
            if dsq.is_empty() {
                continue;
            }
            let s = Instant::now();
            let b = backward(&om, dsq, &fwd, &mut bck, full);
            t[1] += s.elapsed().as_secs_f64();
            check += f.unwrap_or(0.0) as f64 + b.unwrap_or(0.0) as f64;
        }
        if !batch {
            continue;
        }
        for chunk in seqs.chunks(64) {
            let xfs: Vec<_> = chunk
                .iter()
                .map(|d| {
                    om.reconfig_length(d.len());
                    om.xf
                })
                .collect();
            let mut fm: Vec<FMatrix> = chunk.iter().map(|_| FMatrix::new()).collect();
            let mut jobs: Vec<FwdJob> = chunk
                .iter()
                .zip(&xfs)
                .zip(fm.iter_mut())
                .map(|((d, xf), mx)| FwdJob {
                    dsq: d,
                    xf: *xf,
                    rf: None,
                    mx,
                    sc: Ok(0.0),
                })
                .collect();
            let s = Instant::now();
            forward_batch(&om, &mut jobs, full);
            t[2] += s.elapsed().as_secs_f64();
            check += jobs.iter().map(|j| j.sc.unwrap_or(0.0) as f64).sum::<f64>();
            drop(jobs);
            let mut bm: Vec<FMatrix> = chunk.iter().map(|_| FMatrix::new()).collect();
            let mut jobs: Vec<BckJob> = chunk
                .iter()
                .zip(&xfs)
                .zip(fm.iter())
                .zip(bm.iter_mut())
                .filter(|(((d, _), _), _)| !d.is_empty())
                .map(|(((d, xf), fwd), bck)| BckJob {
                    dsq: d,
                    xf: *xf,
                    rf: None,
                    fwd,
                    bck,
                    sc: Ok(0.0),
                })
                .collect();
            let s = Instant::now();
            backward_batch(&om, &mut jobs, full);
            t[3] += s.elapsed().as_secs_f64();
            check += jobs.iter().map(|j| j.sc.unwrap_or(0.0) as f64).sum::<f64>();
        }
    }
    let ns = |s: f64| s * 1e9 / cells;
    println!(
        "cells {cells:.3e}\tfwd4 {:.3} ns\tbck4 {:.3} ns\tfwd_batch {:.3} ns\tbck_batch {:.3} ns\tcheck {check:.6e}",
        ns(t[0]),
        ns(t[1]),
        ns(t[2]),
        ns(t[3])
    );
    Ok(())
}
