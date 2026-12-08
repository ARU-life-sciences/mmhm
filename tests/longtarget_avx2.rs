//! nhmmer's AVX2 SSV and Viterbi window scans against the node-order versions (which the
//! `p7ref longtarget` dumps check against HMMER): the DNA fixture models, seeded random targets
//! with mutated copies of the model's consensus on both strands, at nhmmer's thresholds and at
//! lower ones that fire on most rows.
#![cfg(target_arch = "x86_64")]

use std::path::Path;

use mmhm::bg::Bg;
use mmhm::dp::avx2::{self, Avx2Profile};
use mmhm::dp::longtarget::{self as lt, ScoreData};
use mmhm::oprofile::OProfile;
use mmhm::profile::{Mode, Profile};
use mmhm::{Hmm, HmmReader};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        // xorshift64*
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545F4914F6CDD1D)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

fn models() -> Vec<Hmm> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/models");
    ["MADE1.hmm", "mixed_dna.hmm"]
        .iter()
        .flat_map(|f| HmmReader::open(dir.join(f)).unwrap().read_all().unwrap())
        .collect()
}

/// Random DNA with now and then a degenerate code, and copies of the consensus (one in ten
/// residues changed) every few hundred residues.
fn target(rng: &mut Rng, hmm: &Hmm, len: usize) -> Vec<u8> {
    let abc = hmm.alphabet;
    let cons: Vec<u8> = (1..=hmm.m)
        .map(|k| {
            let e = hmm.mat(k);
            (0..e.len()).max_by(|&a, &b| e[a].total_cmp(&e[b])).unwrap() as u8
        })
        .collect();
    let mut v = Vec::with_capacity(len);
    while v.len() < len {
        if rng.below(300) == 0 {
            let rc = rng.below(2) == 1;
            for i in 0..cons.len() {
                let x = if rc {
                    abc.complement(cons[cons.len() - 1 - i]).unwrap()
                } else {
                    cons[i]
                };
                v.push(if rng.below(10) == 0 {
                    rng.below(4) as u8
                } else {
                    x
                });
            }
        } else if rng.below(200) == 0 {
            v.push((abc.k() + 1 + rng.below(10)) as u8);
        } else {
            v.push(rng.below(4) as u8);
        }
    }
    v.truncate(len);
    v
}

#[test]
fn avx2_window_scans_match_node_order() {
    if !avx2::available() {
        eprintln!("no AVX2: skipped");
        return;
    }
    let mut rng = Rng(0x9E3779B97F4A7C15);
    let (mut nssv, mut nvit, mut ncases) = (0, 0, 0);
    for hmm in models() {
        let bg = Bg::new(hmm.alphabet);
        let gm = Profile::config(&hmm, &bg, 100, Mode::Local);
        let om0 = OProfile::convert(&gm);
        let sd = ScoreData::new(&om0);
        let rows = sd.ssv_rows();
        let p = Avx2Profile::new(&om0);
        let (mut sdp, mut vdp) = (Vec::new(), Vec::new());
        for len in [1, 7, 31, 32, 33, 500, 4000, 30_000] {
            let dsq = target(&mut rng, &hmm, len);
            let mut om = om0.clone();
            om.reconfig_msv_length(len.max(1));
            for thresh in [255u8, 200, 160, 130, 110, 90, 60, 1] {
                let (mut a, mut b) = (Vec::new(), Vec::new());
                lt::ssv_longtarget_scalar(&om, &sd, &dsq, thresh, &mut a);
                lt::ssv_longtarget_avx2(&om, &sd, &rows, &dsq, thresh, &mut sdp, &mut b);
                assert_eq!(a, b, "SSV {} len {len} thresh {thresh}", hmm.name);
                nssv += a.len();
                ncases += 1;
            }
            om.reconfig_rest_length(len.max(1));
            for thresh in [i16::MAX, 2000, 0, -2000, -8000, -20000, i16::MIN] {
                let (mut a, mut b) = (Vec::new(), Vec::new());
                lt::vit_longtarget_scalar(&om, &dsq, thresh, &mut a);
                lt::vit_longtarget_avx2(&om, &p, &dsq, thresh, &mut vdp, &mut b);
                assert_eq!(a, b, "Viterbi {} len {len} thresh {thresh}", hmm.name);
                nvit += a.len();
                ncases += 1;
            }
        }
    }
    assert!(
        nssv > 1000 && nvit > 1000,
        "{nssv} SSV, {nvit} Viterbi windows"
    );
    eprintln!("{ncases} scans identical: {nssv} SSV and {nvit} Viterbi windows");
}
