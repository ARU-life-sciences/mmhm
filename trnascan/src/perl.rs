//! The pieces of Perl 5.34's semantics the port relies on: how a string reads as a number, how
//! a number prints, `split`, `uc`, `sprintf`'s `%d`, `%.Nf` and `%-Ns`, and `lc`.
//!
//! Text from the input (sequence names, descriptions) is kept as bytes, as Perl keeps it: no
//! decoding, `uc` changes a-z only, and `\s` is `[\t\n\x0B\f\r ]`.

use regex::bytes::Regex;

/// Perl's numeric value of a string (`0 + $s`): leading whitespace, a sign, digits with an
/// optional fraction and exponent, or Inf/Infinity/NaN; whatever follows is ignored, and a
/// string with no number in front is 0.
pub fn num(s: &[u8]) -> f64 {
    let mut i = 0;
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c) {
        i += 1;
    }
    let start = i;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        i += 1;
    }
    let rest = &s[i..];
    let lower: Vec<u8> = rest
        .iter()
        .take(8)
        .map(|c| c.to_ascii_lowercase())
        .collect();
    if lower.starts_with(b"inf") {
        return if s[start] == b'-' {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        };
    }
    if lower.starts_with(b"nan") {
        return f64::NAN;
    }
    let digits_start = i;
    while i < s.len() && s[i].is_ascii_digit() {
        i += 1;
    }
    let mut ndig = i - digits_start;
    if i < s.len() && s[i] == b'.' {
        let j = i + 1;
        let mut k = j;
        while k < s.len() && s[k].is_ascii_digit() {
            k += 1;
        }
        if ndig > 0 || k > j {
            ndig += k - j;
            i = k;
        }
    }
    if ndig == 0 {
        return 0.0;
    }
    if i < s.len() && (s[i] == b'e' || s[i] == b'E') {
        let mut k = i + 1;
        if k < s.len() && (s[k] == b'+' || s[k] == b'-') {
            k += 1;
        }
        let e0 = k;
        while k < s.len() && s[k].is_ascii_digit() {
            k += 1;
        }
        if k > e0 {
            i = k;
        }
    }
    let txt = std::str::from_utf8(&s[start..i]).unwrap_or("0");
    let txt = txt.strip_prefix('+').unwrap_or(txt);
    let txt = if txt.starts_with('.') || txt.starts_with("-.") {
        txt.replacen('.', "0.", 1)
    } else {
        txt.to_string()
    };
    let txt = if txt.ends_with('.') {
        format!("{txt}0")
    } else {
        txt
    };
    let txt = txt.replace(".e", ".0e").replace(".E", ".0E");
    txt.parse::<f64>().unwrap_or(0.0)
}

/// [`num`] of a `&str`.
pub fn nums(s: &str) -> f64 {
    num(s.as_bytes())
}

/// How Perl prints a number: integers as integers, others with `%.15g`.
pub fn fmt_nv(x: f64) -> String {
    if x.is_nan() {
        return "NaN".into();
    }
    if x.is_infinite() {
        return if x < 0.0 { "-Inf".into() } else { "Inf".into() };
    }
    if x == x.trunc() && x.abs() < 1e15 {
        // an IV, or an NV %.15g prints without a fraction
        let i = x as i64;
        if i == 0 {
            return "0".into();
        }
        return i.to_string();
    }
    mmhm::cfmt::g(x, 0, 15)
}

/// `sprintf("%d", $s)` of a string: its numeric value truncated toward zero.
pub fn int_of(s: &[u8]) -> i64 {
    let x = num(s);
    if x.is_nan() {
        // Perl prints -1 for %d of NaN on x86-64
        return -1;
    }
    if x >= 9.223372036854776e18 {
        return i64::MAX;
    }
    if x <= -9.223372036854776e18 {
        return i64::MIN;
    }
    x.trunc() as i64
}

/// `sprintf("%.{prec}f", x)` as glibc writes it.
pub fn fixed(x: f64, prec: usize) -> String {
    if x.is_nan() {
        return if x.is_sign_negative() {
            "-nan".into()
        } else {
            "nan".into()
        };
    }
    if x.is_infinite() {
        return if x < 0.0 { "-inf".into() } else { "inf".into() };
    }
    format!("{x:.prec$}")
}

/// `uc`: a-z to A-Z, every other byte unchanged.
pub fn uc(s: &[u8]) -> Vec<u8> {
    s.to_ascii_uppercase()
}

/// `lc`: A-Z to a-z.
pub fn lc(s: &[u8]) -> Vec<u8> {
    s.to_ascii_lowercase()
}

/// `sprintf("%-{w}s", s)`: left-justified in `w` bytes.
pub fn ljust(s: &[u8], w: usize) -> Vec<u8> {
    let mut v = s.to_vec();
    while v.len() < w {
        v.push(b' ');
    }
    v
}

/// `sprintf("%-{w}d", n)`.
pub fn ljust_int(n: i64, w: usize) -> Vec<u8> {
    ljust(n.to_string().as_bytes(), w)
}

/// A regex with Perl's byte semantics (ASCII classes; `$` must be written as `\n?\z` where
/// the subject may end in a newline).
pub fn re(pat: &str) -> Regex {
    Regex::new(&format!("(?-u){pat}")).unwrap_or_else(|e| panic!("bad regex {pat}: {e}"))
}

// Perl's `$!`, which tRNAscan-SE prints after a failed cmsearch or cmscan ("Exit Code: $?
// $!"). Nothing there sets it on purpose: it is left over from the last system call that
// set errno, which for tRNAscan-SE is one of two. Opening a regular file sets ENOTTY (PerlIO
// asks isatty() whether to line-buffer it), and a buffered read that finds the end of a file
// sets 0 (PerlIOUnix_read's SETERRNO(0,0)), the first time after the handle was opened or
// last seeked: once the layer has its EOF flag it reads no more until a seek clears it.
// `eof()` sets that flag too but restores errno. The port calls these where tRNAscan-SE opens
// or reads a file on its way to a search.

thread_local! {
    static ERRNO: std::cell::Cell<i32> = const { std::cell::Cell::new(0) };
}

pub const ENOTTY: i32 = 25;

/// A Perl `open` of a regular file succeeded.
pub fn errno_opened() {
    ERRNO.with(|e| e.set(ENOTTY));
}

/// A read of the handle whose EOF flag is `flag` needed more data at the end of the file.
pub fn errno_eof(flag: &mut bool) {
    if !*flag {
        *flag = true;
        ERRNO.with(|e| e.set(0));
    }
}

/// `"$!"` now.
pub fn errno_text() -> &'static str {
    match ERRNO.with(|e| e.get()) {
        0 => "",
        2 => "No such file or directory",
        ENOTTY => "Inappropriate ioctl for device",
        _ => "Unknown error",
    }
}

#[cfg(test)]
pub fn errno_set(n: i32) {
    ERRNO.with(|e| e.set(n));
}

/// `split(/PAT/, $s)`: fields between matches; a leading empty field is kept (unless the
/// match there is empty), trailing empty fields are removed.
pub fn split(r: &Regex, s: &[u8]) -> Vec<Vec<u8>> {
    let mut v = split_keep(r, s);
    while v.last().is_some_and(|f| f.is_empty()) {
        v.pop();
    }
    v
}

/// `split(/PAT/, $s, -1)`: trailing empty fields kept.
pub fn split_keep(r: &Regex, s: &[u8]) -> Vec<Vec<u8>> {
    if s.is_empty() {
        return Vec::new();
    }
    let mut v = Vec::new();
    let mut last = 0;
    for m in r.find_iter(s) {
        if m.end() == 0 {
            continue;
        }
        if m.start() == m.end() && m.start() >= s.len() {
            break;
        }
        v.push(s[last..m.start()].to_vec());
        last = m.end();
    }
    v.push(s[last..].to_vec());
    v
}

/// `split(/\t/, $s)` without a regex.
pub fn split_byte(s: &[u8], sep: u8, keep_trailing: bool) -> Vec<Vec<u8>> {
    if s.is_empty() {
        return Vec::new();
    }
    let mut v: Vec<Vec<u8>> = s.split(|&c| c == sep).map(|f| f.to_vec()).collect();
    if !keep_trailing {
        while v.last().is_some_and(|f| f.is_empty()) {
            v.pop();
        }
    }
    v
}

/// `chomp`: drop one trailing newline.
pub fn chomp(s: &mut Vec<u8>) {
    if s.last() == Some(&b'\n') {
        s.pop();
    }
}

/// `substr($s, $off)` with Perl's clamping for a non-negative offset past the end (empty).
pub fn substr_from(s: &[u8], off: i64) -> &[u8] {
    let n = s.len() as i64;
    let o = if off < 0 { (n + off).max(0) } else { off };
    if o >= n { &[] } else { &s[o as usize..] }
}

/// `substr($s, $off, $len)` with Perl's rules for negative offsets and lengths
/// (`Perl_translate_substr_offsets`); empty where Perl returns undef (no warnings are on).
pub fn substr(s: &[u8], off: i64, len: i64) -> &[u8] {
    let n = s.len() as i64;
    let mut p1 = if off < 0 && n > 0 { n + off } else { off };
    let mut p2 = if len < 0 { n + len } else { p1 + len };
    if p2 < 0 {
        if p1 < 0 {
            return &[];
        }
        p2 = 0;
    } else if p1 < 0 {
        p1 = 0;
    }
    if p1 > n {
        return &[];
    }
    p2 = p2.max(p1).min(n);
    &s[p1 as usize..p2 as usize]
}

/// `index($s, $t, $from)`.
pub fn index(s: &[u8], t: &[u8], from: usize) -> i64 {
    if from > s.len() {
        return if t.is_empty() { s.len() as i64 } else { -1 };
    }
    if t.is_empty() {
        return from as i64;
    }
    s[from..]
        .windows(t.len())
        .position(|w| w == t)
        .map_or(-1, |p| (p + from) as i64)
}

/// Perl's string `<=>` for numbers in strings, for sort comparators: (a <=> b).
pub fn cmp_num(a: f64, b: f64) -> std::cmp::Ordering {
    a.partial_cmp(&b).unwrap_or(std::cmp::Ordering::Equal)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every `re(r"...")` pattern of the crate compiles (they are compiled lazily, at first use).
    #[test]
    fn every_pattern_compiles() {
        let srcs = [
            include_str!("analyze.rs"),
            include_str!("cmresult.rs"),
            include_str!("conf.rs"),
            include_str!("fpresult.rs"),
            include_str!("gcode.rs"),
            include_str!("modes.rs"),
            include_str!("opts.rs"),
            include_str!("output.rs"),
            include_str!("seq.rs"),
            include_str!("stats.rs"),
        ];
        let mut n = 0;
        for src in srcs {
            let mut rest = src;
            while let Some(i) = rest.find("re(r\"") {
                rest = &rest[i + 4..];
                let end = rest.find("\")").expect("closing quote");
                let pat = &rest[..end];
                rest = &rest[end..];
                let _ = re(pat);
                n += 1;
            }
        }
        assert!(n >= 20, "only {n} patterns found");
    }

    #[test]
    fn numification() {
        assert_eq!(num(b"75.3"), 75.3);
        assert_eq!(num(b"  12abc"), 12.0);
        assert_eq!(num(b"1_0"), 1.0);
        assert_eq!(num(b".5"), 0.5);
        assert_eq!(num(b"-.5e1"), -5.0);
        assert_eq!(num(b"5."), 5.0);
        assert_eq!(num(b"1e"), 1.0);
        assert_eq!(num(b"abc"), 0.0);
        assert_eq!(num(b""), 0.0);
        assert_eq!(num(b"-"), 0.0);
        assert_eq!(num(b"+3e1"), 30.0);
        assert_eq!(num(b"0x10"), 0.0);
        assert!(num(b"inf").is_infinite());
        assert_eq!(num(b"mammal"), 0.0);
    }

    #[test]
    fn number_printing() {
        assert_eq!(fmt_nv(75.3 - 40.1), "35.2");
        assert_eq!(fmt_nv(35.0), "35");
        assert_eq!(fmt_nv(-0.0), "0");
        assert_eq!(fmt_nv(753.0), "753");
        assert_eq!(fmt_nv(0.1 + 0.2), "0.3");
        assert_eq!(fmt_nv(1e20), "1e+20");
    }

    #[test]
    fn splitting() {
        let ws = re(r"\s+");
        assert_eq!(
            split(&ws, b" a b  c "),
            vec![b"".to_vec(), b"a".to_vec(), b"b".to_vec(), b"c".to_vec()]
        );
        assert_eq!(
            split_byte(b"a\t\tb\t\t", b'\t', false),
            vec![b"a".to_vec(), b"".to_vec(), b"b".to_vec()]
        );
        assert_eq!(split_byte(b"a\t\tb\t\t", b'\t', true).len(), 5);
        assert!(split_byte(b"", b';', false).is_empty());
    }

    #[test]
    fn substrings() {
        assert_eq!(substr(b"abcdef", 2, 3), b"cde");
        assert_eq!(substr(b"abcdef", -4, 2), b"cd");
        assert_eq!(substr(b"abc", 5, 2), b"");
        // start before the string: the length counts from the unclamped start (checked with perl 5.34)
        assert_eq!(substr(b"abc", -5, 2), b"");
        assert_eq!(substr(b"abc", -5, 4), b"ab");
        // both ends before the string: undef in Perl (empty here), not a slice from 0
        assert_eq!(substr(b"abc", -5, 1), b"");
        assert_eq!(substr(b"abc", -5, -4), b"");
        assert_eq!(substr(b"abcdef", 1, -2), b"bcd");
        assert_eq!(substr(b"abc", 2, -3), b"");
        assert_eq!(substr(b"abc", 3, 1), b"");
        assert_eq!(substr_from(b"abc", -5), b"abc");
        assert_eq!(substr_from(b"abc", -1), b"c");
        assert_eq!(substr_from(b"abcdef", 4), b"ef");
        assert_eq!(index(b"abcabc", b"ca", 0), 2);
        assert_eq!(index(b"abc", b"x", 0), -1);
    }
}
