//! C `printf` conversions as glibc writes them, for HMMER's tables: `%W.Pg`, `%W.Pf`.
//!
//! Rust's float formatting rounds the exact binary value to nearest, ties to even, as glibc
//! does; `%g` is built from it with C's rules (style chosen from the exponent after rounding,
//! trailing zeros removed, at least two exponent digits). The tests compare both with glibc
//! 2.35's output on 200,000 values (`dev/cfmt_ref.sh`). Use [`g`] for E-values (`%9.2g`) and
//! [`f`] for scores (`%6.1f`).

fn special(x: f64) -> Option<String> {
    if x.is_nan() {
        Some(if x.is_sign_negative() { "-nan" } else { "nan" }.to_string())
    } else if x.is_infinite() {
        Some(if x < 0.0 { "-inf" } else { "inf" }.to_string())
    } else {
        None
    }
}

fn pad(s: String, width: usize) -> String {
    if s.len() >= width {
        s
    } else {
        format!("{s:>width$}")
    }
}

fn strip_zeros(s: &str) -> &str {
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.')
    } else {
        s
    }
}

/// C's `%{width}.{prec}g`: `x` with `prec` significant digits (at least 1), in fixed or
/// exponent style as C chooses, trailing zeros removed, right-aligned in `width` columns.
/// NaN and infinities print as glibc prints them (`nan`, `-nan`, `inf`, `-inf`).
///
/// # Examples
///
/// ```
/// use mmhm::cfmt::g;
///
/// assert_eq!(g(0.000125, 9, 2), "  0.00013");
/// assert_eq!(g(1.5e-5, 9, 2), "  1.5e-05");
/// assert_eq!(g(123456.0, 9, 2), "  1.2e+05");
/// assert_eq!(g(99.5, 9, 2), "    1e+02");
/// ```
pub fn g(x: f64, width: usize, prec: usize) -> String {
    if let Some(s) = special(x) {
        return pad(s, width);
    }
    let p = prec.max(1);
    let e = format!("{:.*e}", p - 1, x);
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let s = if exp < -4 || exp >= p as i32 {
        let sign = if exp < 0 { '-' } else { '+' };
        format!("{}e{sign}{:02}", strip_zeros(mant), exp.abs())
    } else {
        let f = format!("{:.*}", (p as i32 - 1 - exp) as usize, x);
        strip_zeros(&f).to_string()
    };
    pad(s, width)
}

/// C's `%{width}.{prec}f`: `x` with `prec` decimals, right-aligned in `width` columns (wider
/// if it needs more). NaN and infinities print as [`g`] prints them.
///
/// # Examples
///
/// ```
/// use mmhm::cfmt::f;
///
/// assert_eq!(f(0.25, 5, 1), "  0.2"); // ties to even on the exact binary value
/// assert_eq!(f(-0.04, 5, 1), " -0.0");
/// ```
pub fn f(x: f64, width: usize, prec: usize) -> String {
    if let Some(s) = special(x) {
        return pad(s, width);
    }
    pad(format!("{x:.prec$}"), width)
}

#[cfg(test)]
mod tests {
    use super::*;

    // expected strings from glibc 2.35 printf
    #[test]
    fn like_glibc() {
        assert_eq!(g(0.125, 9, 2), "     0.12");
        assert_eq!(g(12.25, 9, 2), "       12");
        assert_eq!(g(1e-5, 9, 2), "    1e-05");
        assert_eq!(g(1.5e-5, 9, 2), "  1.5e-05");
        assert_eq!(g(0.000125, 9, 2), "  0.00013");
        assert_eq!(g(2.5, 9, 2), "      2.5");
        assert_eq!(g(0.0, 9, 2), "        0");
        assert_eq!(g(123456.0, 9, 2), "  1.2e+05");
        assert_eq!(g(99.5, 9, 2), "    1e+02");
        assert_eq!(f(0.25, 5, 1), "  0.2");
        assert_eq!(f(-0.04, 5, 1), " -0.0");
        assert_eq!(f(1234567.0, 5, 1), "1234567.0");
    }

    /// 200,000 values (E-value magnitudes, two-decimal scores, exact binary ties, random float
    /// bits) printed by glibc 2.35, when the file is there (`dev/cfmt_ref.sh` makes it; set `MMHM_CFMT_REF`).
    #[test]
    fn many_like_glibc() {
        let Ok(path) = std::env::var("MMHM_CFMT_REF") else {
            return;
        };
        let text = std::fs::read_to_string(path).unwrap();
        let mut n = 0;
        for line in text.lines() {
            let c: Vec<&str> = line.split('\t').collect();
            let v = f64::from_bits(u64::from_str_radix(c[0], 16).unwrap());
            assert_eq!(g(v, 9, 2), c[1], "{v:e} %9.2g");
            assert_eq!(f(v, 6, 1), c[2], "{v:e} %6.1f");
            assert_eq!(f(v, 5, 1), c[3], "{v:e} %5.1f");
            assert_eq!(f(v, 4, 2), c[4], "{v:e} %4.2f");
            n += 1;
        }
        assert!(n > 0);
    }
}
