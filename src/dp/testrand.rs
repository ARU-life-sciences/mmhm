//! Seeded random targets for the unit tests (every architecture).

use crate::{Alphabet, Hmm, HmmReader};

/// xorshift64*, seeded.
pub(crate) struct Rand(pub u64);
impl Rand {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

/// `l` residues of `abc`, about one in ten a degenerate code (X, N, B, ...).
pub(crate) fn random_seq(rng: &mut Rand, abc: Alphabet, l: usize) -> Vec<u8> {
    (0..l)
        .map(|_| {
            if rng.below(10) == 0 {
                // a degenerate code (X, N, B, ...)
                loop {
                    let x = (abc.k() + 1 + rng.below(abc.kp() - abc.k() - 3)) as u8;
                    if abc.is_residue(x) {
                        break x;
                    }
                }
            } else {
                rng.below(abc.k()) as u8
            }
        })
        .collect()
}

/// Every model in `tests/data/models`.
pub(crate) fn fixture_models() -> Vec<Hmm> {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/models");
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

/// Targets for the filters: random ones of awkward lengths (around multiples of 16 and of the
/// model's 16-lane segment count), and consensus-built ones that score high enough to
/// overflow or to need the J state.
pub(crate) fn filter_targets(rng: &mut Rand, hmm: &Hmm) -> Vec<Vec<u8>> {
    let q = hmm.m.div_ceil(16).max(2);
    let mut targets: Vec<Vec<u8>> = [1, 2, 3, 15, 16, 17, 33, 100, 777, 2000]
        .into_iter()
        .chain([q - 1, q, q + 1, 2 * q, 2 * q + 1])
        .map(|l| random_seq(rng, hmm.alphabet, l))
        .collect();
    let cons: Vec<u8> = (1..=hmm.m)
        .map(|k| {
            let p = hmm.mat(k);
            (0..p.len()).max_by(|&a, &b| p[a].total_cmp(&p[b])).unwrap() as u8
        })
        .collect();
    let mut flanked = random_seq(rng, hmm.alphabet, 50);
    flanked.extend(&cons[..cons.len() / 2]);
    flanked.extend(random_seq(rng, hmm.alphabet, 300));
    flanked.extend(&cons[cons.len() / 3..]);
    targets.push(flanked);
    targets.push([cons.as_slice(), &cons].concat());
    targets.push(
        cons.iter()
            .copied()
            .cycle()
            .take(5 * cons.len() + 7)
            .collect(),
    );
    targets.push(cons);
    targets
}
