//! `p7_FLogsum`: log(e^a + e^b) in float, by HMMER's 16,000-entry lookup table.

use std::hint::black_box;
use std::sync::OnceLock;

const SCALE: f32 = 1000.0;
const TBL: usize = 16000;

fn table() -> &'static [f32] {
    static T: OnceLock<Vec<f32>> = OnceLock::new();
    T.get_or_init(|| {
        // flogsum_lookup[i] = log(1. + exp((double) -i / p7_LOGSUM_SCALE)), stored as float
        (0..TBL)
            .map(|i| {
                let x = -(i as f64) / SCALE as f64;
                crate::float::to_f32(black_box(1.0 + black_box(x).exp()).ln())
            })
            .collect()
    })
}

/// `p7_FLogsum(a, b)`.
#[inline]
pub fn flogsum(a: f32, b: f32) -> f32 {
    let max = if a > b { a } else { b };
    let min = if a < b { a } else { b };
    if min == f32::NEG_INFINITY || max - min >= 15.7 {
        max
    } else {
        max + table()[((max - min) * SCALE) as i32 as usize]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn logsum() {
        assert_eq!(flogsum(0.0, f32::NEG_INFINITY), 0.0);
        assert_eq!(flogsum(-20.0, 0.0), 0.0);
        assert_eq!(flogsum(0.0, 0.0), (2.0f64.ln()) as f32);
        assert!(
            (flogsum(-1.0, -2.0) - ((-1.0f64).exp() + (-2.0f64).exp()).ln() as f32).abs() < 1e-3
        );
    }
}
