//! Easel's "fast" random number generator (`esl_randomness_CreateFast`): Knuth's 32-bit linear
//! congruential generator, the one HMMER's pipeline seeds (default 42) and resets for every
//! region it samples, so that results are reproducible.
//!
//! [`Rng`] draws the same numbers as Easel's generator from the same seed, so stochastic
//! tracebacks ([`crate::dp::stotrace`]) choose what HMMER's choose.

/// `esl_mix3`: Bob Jenkins' 96-bit mix, used to disperse the seed.
pub fn mix3(mut a: u32, mut b: u32, mut c: u32) -> u32 {
    a = a.wrapping_sub(b).wrapping_sub(c) ^ (c >> 13);
    b = b.wrapping_sub(c).wrapping_sub(a) ^ (a << 8);
    c = c.wrapping_sub(a).wrapping_sub(b) ^ (b >> 13);
    a = a.wrapping_sub(b).wrapping_sub(c) ^ (c >> 12);
    b = b.wrapping_sub(c).wrapping_sub(a) ^ (a << 16);
    c = c.wrapping_sub(a).wrapping_sub(b) ^ (b >> 5);
    a = a.wrapping_sub(b).wrapping_sub(c) ^ (c >> 3);
    b = b.wrapping_sub(c).wrapping_sub(a) ^ (a << 10);
    c = c.wrapping_sub(a).wrapping_sub(b) ^ (b >> 15);
    c
}

/// Easel's fast generator (`ESL_RANDOMNESS` of type `eslRND_FAST`): a seed and the 32-bit
/// state it is reset to.
///
/// # Examples
///
/// ```
/// use mmhm::rng::Rng;
///
/// let mut r = Rng::new(42);
/// let a = r.random();
/// assert!((0.0..1.0).contains(&a));
/// r.reinit(); // back to the seeded state, as HMMER does for every region
/// assert_eq!(r.random(), a);
/// assert_eq!(r.fchoose(&[0.0, 1.0, 0.0]), 1);
/// ```
#[derive(Clone, Debug)]
pub struct Rng {
    seed: u32,
    x: u32,
}

impl Rng {
    /// `esl_randomness_CreateFast(seed)`; seed 0 (Easel's "arbitrary seed") is not supported.
    ///
    /// # Panics
    ///
    /// If `seed` is 0.
    pub fn new(seed: u32) -> Rng {
        assert!(
            seed != 0,
            "seed 0 means an arbitrary seed in Easel; give a fixed one"
        );
        let mut r = Rng { seed, x: 0 };
        r.reinit();
        r
    }

    /// `esl_randomness_Init(r, esl_randomness_GetSeed(r))`: back to the seeded state.
    pub fn reinit(&mut self) {
        self.x = mix3(self.seed, 87654321, 12345678);
        if self.x == 0 {
            self.x = 42;
        }
    }

    /// The seed the generator was made with.
    pub fn seed(&self) -> u32 {
        self.seed
    }

    /// `esl_random`: uniform on [0,1).
    pub fn random(&mut self) -> f64 {
        self.x = self.x.wrapping_mul(69069).wrapping_add(1);
        self.x as f64 / 4294967296.0
    }

    /// `esl_rnd_FChoose`: an index drawn with probabilities `p` (normalised in double).
    ///
    /// # Panics
    ///
    /// If no index is chosen: `p` is empty, sums to zero, or holds a NaN.
    pub fn fchoose(&mut self, p: &[f32]) -> usize {
        let norm: f64 = p.iter().fold(0.0, |s, &v| s + v as f64);
        let roll = self.random();
        let mut sum = 0.0f64;
        for (i, &v) in p.iter().enumerate() {
            sum += v as f64;
            if roll < sum / norm {
                return i;
            }
        }
        panic!("esl_rnd_FChoose: no choice made (probabilities {p:?})");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn knuth_lcg() {
        let mut r = Rng::new(42);
        let x0 = mix3(42, 87654321, 12345678);
        let a = r.random();
        assert_eq!(
            a,
            x0.wrapping_mul(69069).wrapping_add(1) as f64 / 4294967296.0
        );
        r.random();
        r.reinit();
        assert_eq!(r.random(), a);
    }
}
