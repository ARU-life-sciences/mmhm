//! Easel's vector operations (`esl_vectorops.c`) and `esl_stats_LogGamma`, with the C code's
//! types and order of operations: sums are Kahan-compensated, as Easel's are, and float
//! results stay float.

use std::hint::black_box;

/// The C library's `exp`, never constant-folded.
#[inline]
pub fn exp(x: f64) -> f64 {
    black_box(x).exp()
}

/// The C library's `log`.
#[inline]
pub fn log(x: f64) -> f64 {
    black_box(x).ln()
}

/// The C library's `log2`.
#[inline]
pub fn log2(x: f64) -> f64 {
    black_box(x).log2()
}

/// `esl_vec_DSum`: Kahan summation.
pub fn dsum(v: &[f64]) -> f64 {
    let (mut sum, mut c) = (0.0f64, 0.0f64);
    for &x in v {
        let y = x - c;
        let t = sum + y;
        c = (t - sum) - y;
        sum = t;
    }
    sum
}

/// `esl_vec_FSum`: Kahan summation in single precision.
pub fn fsum(v: &[f32]) -> f32 {
    let (mut sum, mut c) = (0.0f32, 0.0f32);
    for &x in v {
        let y = x - c;
        let t = sum + y;
        c = (t - sum) - y;
        sum = t;
    }
    sum
}

/// `esl_vec_DNorm`.
pub fn dnorm(v: &mut [f64]) {
    let sum = dsum(v);
    if sum != 0.0 {
        v.iter_mut().for_each(|x| *x /= sum);
    } else {
        let n = v.len() as f64;
        v.iter_mut().for_each(|x| *x = 1.0 / n);
    }
}

/// `esl_vec_FNorm`.
pub fn fnorm(v: &mut [f32]) {
    let sum = fsum(v);
    if sum != 0.0 {
        v.iter_mut().for_each(|x| *x /= sum);
    } else {
        let n = v.len() as f32;
        v.iter_mut().for_each(|x| *x = 1.0 / n);
    }
}

/// `esl_vec_FScale`: the scale is a float.
pub fn fscale(v: &mut [f32], scale: f32) {
    v.iter_mut().for_each(|x| *x *= scale);
}

/// `esl_vec_FArgMax`: the first maximum.
pub fn fargmax(v: &[f32]) -> usize {
    let mut best = 0;
    for i in 1..v.len() {
        if v[i] > v[best] {
            best = i;
        }
    }
    best
}

/// `esl_vec_FRelEntropy`: the relative entropy of `p` to `q` in bits, accumulated in a float.
pub fn frel_entropy(p: &[f32], q: &[f32]) -> f32 {
    let mut kl = 0.0f32;
    for (&pi, &qi) in p.iter().zip(q) {
        if pi > 0.0 {
            if qi == 0.0 {
                return f32::INFINITY;
            }
            kl = (kl as f64 + pi as f64 * log2((pi / qi) as f64)) as f32;
        }
    }
    kl
}

/// `esl_vec_DLogNorm`: `v` holds log values; it becomes the normalised probabilities.
pub fn dlog_norm(v: &mut [f64]) {
    // esl_vec_DLogSum
    let mut max = v[0];
    for &x in &v[1..] {
        if x > max {
            max = x;
        }
    }
    let denom = if max == f64::INFINITY {
        f64::INFINITY
    } else {
        let mut sum = 0.0;
        for &x in v.iter() {
            if x > max - 500.0 {
                sum += exp(x - max);
            }
        }
        log(sum) + max
    };
    for x in v.iter_mut() {
        *x = exp(*x - denom); // C: vec[i] + -1.0 * denom, the same double
    }
    dnorm(v);
}

#[allow(clippy::excessive_precision)] // the coefficients as Easel writes them
const LG_COF: [f64; 11] = [
    4.694580336184385e+04,
    -1.560605207784446e+05,
    2.065049568014106e+05,
    -1.388934775095388e+05,
    5.031796415085709e+04,
    -9.601592329182778e+03,
    8.785855930895250e+02,
    -3.155153906098611e+01,
    2.908143421162229e-01,
    -2.319827630494973e-04,
    1.251639670050933e-10,
];

/// `esl_stats_LogGamma` (Lanczos), for x > 0.
pub fn log_gamma(x: f64) -> f64 {
    debug_assert!(x > 0.0);
    let xx = x - 1.0;
    let mut tmp = xx + 11.0;
    let mut tx = tmp;
    let mut value = 1.0f64;
    for i in (0..=10).rev() {
        value += LG_COF[i] / tmp;
        tmp -= 1.0;
    }
    value = log(value);
    tx += 0.5;
    value += 0.918938533 + (xx + 0.5) * log(tx) - tx;
    value
}

/// [`log_gamma`] of each of `xs` into `out`, four at a time: lane by lane the same operations
/// in the same order (so the same doubles), with the four series interleaved so that their
/// divisions run two to an SSE2 instruction and their sums overlap.
#[allow(clippy::needless_range_loop)] // l indexes the four lanes of several arrays
pub fn log_gamma_n(xs: &[f64], out: &mut [f64]) {
    let out = &mut out[..xs.len()];
    let (xc, xr) = xs.as_chunks::<4>();
    let (oc, or) = out.as_chunks_mut::<4>();
    for (x, o) in xc.iter().zip(oc) {
        let xx = x.map(|v| v - 1.0);
        let mut tmp = xx.map(|v| v + 11.0);
        let tx = tmp.map(|v| v + 0.5);
        let mut value = [1.0f64; 4];
        for i in (0..=10).rev() {
            for l in 0..4 {
                value[l] += LG_COF[i] / tmp[l];
                tmp[l] -= 1.0;
            }
        }
        for l in 0..4 {
            o[l] = log(value[l]) + (0.918938533 + (xx[l] + 0.5) * log(tx[l]) - tx[l]);
        }
    }
    for (x, o) in xr.iter().zip(or) {
        *o = log_gamma(*x);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kahan_and_norm() {
        assert_eq!(dsum(&[1.0, 2.0, 3.0]), 6.0);
        let mut v = [0.0f32; 4];
        fnorm(&mut v);
        assert_eq!(v, [0.25; 4]);
        let mut l = [0.0f64.ln(), 0.5f64.ln(), 0.5f64.ln()];
        dlog_norm(&mut l);
        assert_eq!(l[0], 0.0);
        assert!((l[1] - 0.5).abs() < 1e-15);
    }

    #[test]
    fn log_gamma_values() {
        // Gamma(5) = 24
        assert!((log_gamma(5.0) - 24f64.ln()).abs() < 1e-9);
        assert!((log_gamma(0.5) - std::f64::consts::PI.sqrt().ln()).abs() < 1e-9);
    }

    #[test]
    fn log_gamma_n_is_log_gamma() {
        let xs: Vec<f64> = (1..=23).map(|i| i as f64 * 0.37 + 0.01).collect();
        let mut ys = vec![0.0; xs.len()];
        log_gamma_n(&xs, &mut ys);
        for (x, y) in xs.iter().zip(&ys) {
            assert_eq!(y.to_bits(), log_gamma(*x).to_bits(), "x = {x}");
        }
    }
}
