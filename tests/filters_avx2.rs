//! The AVX2 filters against the node-order versions (which `profile_ref.rs` checks against
//! HMMER): every fixture model, seeded random targets of awkward lengths with degenerate and
//! special codes, and consensus-built targets that overflow or need the J state.
#![cfg(target_arch = "x86_64")]

use std::path::Path;

use mmhm::Hmm;
use mmhm::HmmReader;
use mmhm::bg::Bg;
use mmhm::dp::avx2::{self, Avx2Profile};
use mmhm::dp::{FilterScore, msv, vit};
use mmhm::oprofile::OProfile;
use mmhm::profile::{Mode, Profile};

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
    let mut paths: Vec<_> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "hmm"))
        .collect();
    paths.sort();
    paths
        .iter()
        .flat_map(|p| HmmReader::open(p).unwrap().read_all().unwrap())
        .collect()
}

/// A random target: mostly canonical residues, some degenerate codes, rarely `*`, `~` or a gap.
fn random_seq(rng: &mut Rng, hmm: &Hmm, len: usize) -> Vec<u8> {
    let abc = hmm.alphabet;
    let (k, kp) = (abc.k(), abc.kp());
    (0..len)
        .map(|_| match rng.below(100) {
            0..=89 => rng.below(k) as u8,
            90..=97 => (k + 1 + rng.below(kp - k - 3)) as u8,
            98 => (kp - 2 + rng.below(2)) as u8,
            _ => k as u8,
        })
        .collect()
}

/// The model's consensus (most probable residue at each node).
fn consensus(hmm: &Hmm) -> Vec<u8> {
    (1..=hmm.m)
        .map(|k| {
            let p = hmm.mat(k);
            (0..p.len()).max_by(|&a, &b| p[a].total_cmp(&p[b])).unwrap() as u8
        })
        .collect()
}

#[test]
fn avx2_filters_match_node_order() {
    if !avx2::available() {
        eprintln!("no AVX2 here: skipped");
        return;
    }
    let mut rng = Rng(0x9E3779B97F4A7C15);
    let mut dp = Vec::new();
    let mut seen = std::collections::BTreeMap::<String, usize>::new();
    let mut n = 0;
    for hmm in models() {
        let bg = Bg::new(hmm.alphabet);
        let gm = Profile::config(&hmm, &bg, 100, Mode::Local);
        let mut om = OProfile::convert(&gm);
        let p = Avx2Profile::new(&om);
        let mut targets: Vec<Vec<u8>> = Vec::new();
        let q = p.qb;
        let mut lens = vec![1, 2, 3, 5, 15, 16, 17, 31, 32, 33, 64, 100, 255, 777, 2000];
        lens.extend([q - 1, q, q + 1, 2 * q - 1, 2 * q, 2 * q + 1, 14, 13, 28, 29]);
        for len in lens.into_iter().filter(|&l| l > 0) {
            targets.push(random_seq(&mut rng, &hmm, len));
        }
        let cons = consensus(&hmm);
        targets.push(cons.clone());
        targets.push([cons.as_slice(), &cons].concat());
        let mut flanked = random_seq(&mut rng, &hmm, 50);
        flanked.extend(&cons[..cons.len() / 2]);
        flanked.extend(random_seq(&mut rng, &hmm, 300));
        flanked.extend(&cons[cons.len() / 3..]);
        targets.push(flanked);
        targets.push(
            cons.iter()
                .copied()
                .cycle()
                .take(5 * cons.len() + 7)
                .collect(),
        );

        for dsq in &targets {
            om.reconfig_length(dsq.len());
            let ctx = format!("{} L={}", hmm.name, dsq.len());
            let a = avx2::ssv_filter(&om, &p, dsq);
            assert_eq!(a, msv::ssv_filter_scalar(&om, dsq), "SSV {ctx}");
            let b = avx2::msv_filter(&om, &p, dsq, &mut dp);
            assert_eq!(b, msv::msv_filter_scalar(&om, dsq), "MSV {ctx}");
            let c = avx2::vit_filter(&om, &p, dsq, &mut dp);
            assert_eq!(c, vit::vit_filter_scalar(&om, dsq), "Viterbi {ctx}");
            let tag = |r: FilterScore| format!("{}", r.status());
            *seen.entry(format!("ssv{}", tag(a))).or_default() += 1;
            *seen.entry(format!("msv{}", tag(b))).or_default() += 1;
            *seen.entry(format!("vit{}", tag(c))).or_default() += 1;
            n += 1;
        }
    }
    eprintln!("{n} targets; outcomes {seen:?}");
    // every path was exercised: scores, overflows, and SSV deferring to the full MSV
    for k in ["ssv0", "ssv16", "ssv19", "msv0", "msv16", "vit0", "vit16"] {
        assert!(seen.get(k).copied().unwrap_or(0) > 0, "no {k} case");
    }
}

/// `hmm` with nodes 1..M repeated `n` times (the last node's transitions only at the end).
fn stretched(hmm: &Hmm, n: usize) -> Hmm {
    let (k, m) = (hmm.k(), hmm.m);
    let mut h = hmm.clone();
    h.m = m * n;
    h.mat = hmm.mat[..k].to_vec();
    h.ins = hmm.ins[..k].to_vec();
    h.t = vec![hmm.t[0]];
    for j in 1..=h.m {
        let src = (j - 1) % m + 1;
        h.mat.extend_from_slice(hmm.mat(src));
        h.ins.extend_from_slice(hmm.ins(src));
        h.t.push(if src == m && j < h.m {
            hmm.t[m - 1]
        } else {
            hmm.t[src]
        });
    }
    (h.rf, h.mm, h.consensus, h.cs, h.map) = (None, None, None, None, None);
    h
}

/// SSV on 64 lanes (AVX-512BW) against node order: every fixture model, and models stretched
/// past one band of 13 vectors (832 nodes), on targets of awkward lengths.
#[test]
fn avx512_ssv_matches_node_order() {
    use mmhm::dp::avx512::{self, Avx512Ssv};
    if !avx512::available() {
        eprintln!("no AVX-512BW here: skipped");
        return;
    }
    let mut rng = Rng(0x2545F4914F6CDD1D);
    let mut seen = std::collections::BTreeMap::<String, usize>::new();
    let mut n = 0;
    let mut hmms = models();
    for (i, reps) in [(0, 4), (3, 7), (5, 2)] {
        let i = i % hmms.len();
        let s = stretched(&hmms[i], reps);
        hmms.push(s);
    }
    let mut bands = std::collections::BTreeSet::new();
    for hmm in &hmms {
        let bg = Bg::new(hmm.alphabet);
        let gm = Profile::config(hmm, &bg, 100, Mode::Local);
        let mut om = OProfile::convert(&gm);
        let p = Avx512Ssv::new(&om);
        let q = p.qb;
        bands.insert(q.div_ceil(13));
        let mut lens = vec![1, 2, 3, 5, 15, 16, 17, 63, 64, 65, 128, 255, 777, 3000];
        lens.extend([
            q - 1,
            q,
            q + 1,
            2 * q - 1,
            2 * q,
            2 * q + 1,
            12,
            13,
            14,
            26,
            27,
        ]);
        let mut targets: Vec<Vec<u8>> = lens
            .into_iter()
            .filter(|&l| l > 0)
            .map(|l| random_seq(&mut rng, hmm, l))
            .collect();
        let cons = consensus(hmm);
        targets.push(cons.clone());
        targets.push([cons.as_slice(), &cons].concat());
        let mut flanked = random_seq(&mut rng, hmm, 50);
        flanked.extend(&cons[..cons.len() / 2]);
        flanked.extend(random_seq(&mut rng, hmm, 300));
        targets.push(flanked);
        for dsq in &targets {
            om.reconfig_length(dsq.len());
            let a = avx512::ssv_filter(&om, &p, dsq);
            let want = msv::ssv_filter_scalar(&om, dsq);
            assert_eq!(a, want, "SSV-512 {} M={} L={}", hmm.name, hmm.m, dsq.len());
            // and MSV as the pipeline calls it: SSV on 64 lanes, the full filter on AVX2
            let mut f = mmhm::dp::Filters::with_avx512_ssv(&om);
            let full = f.msv(&om, dsq);
            assert_eq!(full, msv::msv_filter_scalar(&om, dsq), "MSV {}", hmm.name);
            *seen.entry(format!("msv{}", full.status())).or_default() += 1;
            *seen.entry(format!("ssv{}", a.status())).or_default() += 1;
            n += 1;
        }
    }
    eprintln!("{n} targets; bands {bands:?}; outcomes {seen:?}");
    assert!(bands.iter().any(|&b| b >= 2), "no multi-band model");
    for k in ["ssv0", "ssv16", "ssv19", "msv0", "msv16"] {
        assert!(seen.get(k).copied().unwrap_or(0) > 0, "no {k} case");
    }
}
