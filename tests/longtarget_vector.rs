//! nhmmer's vector SSV window scans (16 lanes on every architecture; 32 and 64 where the CPU has
//! AVX2 and AVX-512) and its Viterbi scans (8 lanes on every architecture, AVX2 where the CPU
//! has it) against the node-order versions (which the
//! `p7ref longtarget` dumps check against HMMER): the DNA fixture models, seeded random targets
//! with mutated copies of the model's consensus on both strands, at nhmmer's thresholds and at
//! lower ones that fire on most rows.

use std::path::Path;

use mmhm::bg::Bg;
#[cfg(x86simd)]
use mmhm::dp::avx2::{self, Avx2Profile};
use mmhm::dp::longtarget::{self as lt, ScoreData, SsvParams};
use mmhm::dp::ssvlt::{self, SsvRows};
use mmhm::dp::striped16::VitProfile8;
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
fn vector_window_scans_match_node_order() {
    let mut rng = Rng(0x9E3779B97F4A7C15);
    #[cfg_attr(not(x86simd), allow(unused_mut))]
    let (mut nssv, mut nvit, mut ncases) = (0, 0, 0);
    let mut n8 = 0;
    for hmm in models() {
        let bg = Bg::new(hmm.alphabet);
        let gm = Profile::config(&hmm, &bg, 100, Mode::Local);
        let om0 = OProfile::convert(&gm);
        let sd = ScoreData::new(&om0);
        let widths = vector_widths();
        let rows: Vec<SsvRows> = widths.iter().map(|&w| SsvRows::new(&sd, w)).collect();
        #[cfg(x86simd)]
        let p = avx2::available().then(|| Avx2Profile::new(&om0));
        let vp8 = VitProfile8::new(&om0);
        let mut rdp = Vec::new();
        #[cfg(x86simd)]
        let mut vdp = Vec::new();
        let mut sdp = Vec::new();
        for len in [1, 7, 31, 32, 33, 500, 4000, 30_000] {
            let dsq = target(&mut rng, &hmm, len);
            let mut om = om0.clone();
            om.reconfig_msv_length(len.max(1));
            for thresh in [255u8, 200, 160, 130, 110, 90, 60, 1] {
                let mut a = Vec::new();
                lt::ssv_longtarget_scalar(&om, &sd, &dsq, thresh, &mut a);
                let sp = SsvParams::new(&om);
                for r in &rows {
                    let mut b = Vec::new();
                    ssvlt::ssv_scan(&sp, &sd, r, &dsq, thresh, &mut sdp, &mut b);
                    assert_eq!(
                        a, b,
                        "SSV {} {} lanes, len {len} thresh {thresh}",
                        hmm.name, r.lanes
                    );
                }
                nssv += a.len();
                ncases += 1;
            }
            om.reconfig_rest_length(len.max(1));
            for thresh in [i16::MAX, 2000, 0, -2000, -8000, -20000, i16::MIN] {
                let (mut a, mut b) = (Vec::new(), Vec::new());
                lt::vit_longtarget_scalar(&om, &dsq, thresh, &mut a);
                mmhm::dp::striped16::vit_longtarget(&om, &vp8, &dsq, thresh, &mut rdp, &mut b);
                assert_eq!(
                    a, b,
                    "Viterbi 8 lanes {} len {len} thresh {thresh}",
                    hmm.name
                );
                n8 += a.len();
            }
            #[cfg(x86simd)]
            if let Some(p) = &p {
                for thresh in [i16::MAX, 2000, 0, -2000, -8000, -20000, i16::MIN] {
                    let (mut a, mut b) = (Vec::new(), Vec::new());
                    lt::vit_longtarget_scalar(&om, &dsq, thresh, &mut a);
                    lt::vit_longtarget_avx2(&om, p, &dsq, thresh, &mut vdp, &mut b);
                    assert_eq!(a, b, "Viterbi {} len {len} thresh {thresh}", hmm.name);
                    nvit += a.len();
                    ncases += 1;
                }
            }
        }
    }
    let vit = cfg!(x86simd) && vector_widths().contains(&32);
    assert!(
        nssv > 1000 && n8 > 1000 && (nvit > 1000 || !vit),
        "{nssv} SSV, {n8} 8-lane Viterbi, {nvit} AVX2 Viterbi windows"
    );
    eprintln!(
        "{ncases} scans identical: {nssv} SSV, {n8} 8-lane Viterbi and {nvit} AVX2 Viterbi windows"
    );
}

/// The vector widths this build and CPU have: 16 (portable) always, 32 (AVX2) and 64
/// (AVX-512) where available.
fn vector_widths() -> Vec<usize> {
    #[cfg_attr(not(x86simd), allow(unused_mut))]
    let mut w = vec![16];
    #[cfg(x86simd)]
    {
        if avx2::available() {
            w.push(32);
        }
        if ssvlt::avx512_available() {
            w.push(64);
        } else {
            eprintln!("no AVX-512: the 64-lane scans are not tested here");
        }
    }
    w
}

/// Random SSV costs for any model length (every register-resident and in-memory row size of
/// both widths), a consensus that scores well, and targets with mutated copies of it: the
/// striped scans against the node-order one.
#[test]
fn striped_ssv_scans_match_node_order_at_every_size() {
    let mut rng = Rng(0x2545F4914F6CDD1D);
    let widths = vector_widths();
    let kp = 18;
    let (mut nwin, mut ncases) = (0usize, 0usize);
    let mut dp = Vec::new();
    let mut sizes: Vec<usize> = (1..=70).collect();
    sizes.extend([
        95, 96, 97, 127, 128, 129, 191, 255, 256, 257, 300, 319, 320, 321, 383, 640,
    ]);
    sizes.extend([641, 700, 767, 768, 769, 1000, 1535, 1536, 1537, 1600, 2500]);
    for &m in &sizes {
        let cons: Vec<u8> = (0..m).map(|_| rng.below(4) as u8).collect();
        let mut ssv = vec![0u8; (m + 1) * kp];
        for k in 1..=m {
            for x in 0..kp {
                ssv[k * kp + x] = if x == cons[k - 1] as usize {
                    rng.below(6) as u8
                } else if x < 4 {
                    (14 + rng.below(30)) as u8
                } else {
                    (8 + rng.below(12)) as u8
                };
            }
        }
        let sd = ScoreData {
            m,
            kp,
            ssv,
            prefix: vec![0.0; m + 1],
            suffix: vec![0.0; m + 1],
        };
        let rows: Vec<SsvRows> = widths.iter().map(|&w| SsvRows::new(&sd, w)).collect();
        for (base, tjb, tbm, bias) in [(190u8, 3u8, 14u8, 11u8), (190, 0, 4, 9), (100, 70, 40, 20)]
        {
            let p = SsvParams {
                m,
                base,
                tjb,
                tbm,
                bias,
            };
            let len = [5usize, 40, 3000][rng.below(3)];
            let mut dsq = Vec::with_capacity(len);
            while dsq.len() < len {
                if rng.below(40) == 0 {
                    let s = rng.below(m);
                    let e = (s + 10 + rng.below(m)).min(m);
                    for &c in &cons[s..e] {
                        dsq.push(if rng.below(12) == 0 {
                            rng.below(kp) as u8
                        } else {
                            c
                        });
                    }
                } else {
                    dsq.push(if rng.below(50) == 0 {
                        rng.below(kp) as u8
                    } else {
                        rng.below(4) as u8
                    });
                }
            }
            dsq.truncate(len);
            for thresh in [255u8, 220, 200, 180, 160, 140, 128, 127, 100, 60, 1, 0] {
                let mut a = Vec::new();
                lt::ssv_scan_scalar(&p, &sd, &dsq, thresh, &mut a);
                for r in &rows {
                    let mut b = Vec::new();
                    ssvlt::ssv_scan(&p, &sd, r, &dsq, thresh, &mut dp, &mut b);
                    assert_eq!(
                        a, b,
                        "M {m} lanes {} len {len} thresh {thresh} {p:?}",
                        r.lanes
                    );
                }
                nwin += a.len();
                ncases += 1;
            }
        }
    }
    assert!(nwin > 10_000, "{nwin} windows");
    eprintln!(
        "{ncases} striped scans identical ({} widths), {nwin} windows",
        widths.len()
    );
}
