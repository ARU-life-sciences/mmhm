//! The Perl behaviour the two filter scripts depend on, reproduced so that their messages and
//! exit statuses match: Getopt::Long in its default configuration, Perl's string to number
//! conversion and its "isn't numeric" warning, two-argument `open` file names, `die` exit
//! statuses, `system("mkdir -p ...")`, `printf "%d"` and `scalar localtime`.

use std::fs::{File, OpenOptions};
use std::io::{self, BufRead, BufReader, BufWriter};
use std::process::Command;

/// errno once Perl has opened a regular file: PerlIO asks `isatty()`, which fails with ENOTTY,
/// and a later `die` exits with whatever errno then holds.
pub(crate) const ENOTTY: i32 = 25;

/// errno when an open fails with no OS error to report (ENOENT).
const ENOENT: i32 = 2;

/// Perl's `\s` and isSPACE on byte strings outside `use locale`: space, \t, \n, \v, \f, \r.
pub(crate) fn is_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// The scripts' `trim`: `s/^\s+//; s/\s+$//`.
pub(crate) fn trim(s: &[u8]) -> &[u8] {
    let mut a = 0;
    let mut b = s.len();
    while a < b && is_space(s[a]) {
        a += 1;
    }
    while b > a && is_space(s[b - 1]) {
        b -= 1;
    }
    &s[a..b]
}

/// How an option takes its value: Getopt::Long's `name`, `name=s` and `name=f`.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Kind {
    Flag,
    Str,
    Float,
}

/// One `GetOptions` specification: `"result|i=s"` is `Spec { names: &["result", "i"], kind: Str }`.
/// The first name is the canonical one.
pub(crate) struct Spec {
    pub(crate) names: &'static [&'static str],
    pub(crate) kind: Kind,
}

/// `Getopt::Long::GetOptions(...)` as the scripts call it: the default configuration (permute,
/// auto-abbreviation, case ignored, `-`, `--` and `+` as option starters, `--name=value` and
/// `-name=value`, no bundling). Returns, per spec, the last value given ("1" for a flag; a
/// float as given, with its underscores removed, as Getopt::Long leaves it). Problems are
/// warnings, as in Perl, and the scripts carry on regardless; arguments that are not options are
/// left alone, as the scripts never look at them.
pub(crate) fn get_options(
    args: &[String],
    specs: &[Spec],
    warn: &mut dyn FnMut(&str),
) -> Vec<Option<String>> {
    let mut names: Vec<(&str, usize)> = Vec::new();
    for (k, s) in specs.iter().enumerate() {
        for n in s.names {
            names.push((n, k));
        }
    }
    names.sort();
    let lookup = |n: &str| names.iter().find(|(m, _)| *m == n).map(|&(_, k)| k);

    let mut out: Vec<Option<String>> = vec![None; specs.len()];
    let mut i = 0;
    while i < args.len() {
        let opt = args[i].as_str();
        i += 1;
        if opt == "--" {
            break;
        }
        if opt == "-" {
            continue;
        }
        let (starter, body) = if let Some(r) = opt.strip_prefix("--") {
            ("--", r)
        } else if let Some(r) = opt.strip_prefix('-') {
            ("-", r)
        } else if let Some(r) = opt.strip_prefix('+') {
            ("+", r)
        } else {
            continue;
        };
        // `index($opt, '=', 1) > 0`: a value after `=`, looked for from the second character
        let (name, optarg) = match body.bytes().skip(1).position(|c| c == b'=') {
            Some(q) => (&body[..q + 1], Some(&body[q + 2..])),
            None => (body, None),
        };
        let lname = name.to_ascii_lowercase();
        let tryopt = if lname.is_empty() {
            lname.clone()
        } else {
            let hits: Vec<(&str, usize)> = names
                .iter()
                .copied()
                .filter(|(n, _)| n.starts_with(lname.as_str()))
                .collect();
            let mut hit_names: Vec<&str> = hits.iter().map(|&(n, _)| n).collect();
            if !(hits.len() <= 1 || hits.iter().filter(|(n, _)| *n == lname).count() == 1) {
                let mut opts: Vec<usize> = hits.iter().map(|&(_, k)| k).collect();
                opts.sort_unstable();
                opts.dedup();
                if opts.len() != 1 {
                    warn(&format!(
                        "Option {lname} is ambiguous ({})\n",
                        hit_names.join(", ")
                    ));
                    continue;
                }
                hit_names = vec![specs[opts[0]].names[0]];
            }
            if hit_names.len() == 1 && hit_names[0] != lname {
                hit_names[0].to_string()
            } else {
                lname.clone()
            }
        };
        let Some(k) = lookup(&tryopt) else {
            if lname.is_empty() {
                warn(&format!("Missing option after {starter}\n"));
            } else {
                warn(&format!("Unknown option: {lname}\n"));
            }
            continue;
        };
        match specs[k].kind {
            Kind::Flag => {
                if optarg.is_some() {
                    warn(&format!("Option {tryopt} does not take an argument\n"));
                    continue;
                }
                out[k] = Some("1".to_string());
            }
            Kind::Str | Kind::Float => {
                let missing = match optarg {
                    Some(a) => a.is_empty(),
                    None => i >= args.len(),
                };
                if missing {
                    warn(&format!("Option {tryopt} requires an argument\n"));
                    continue;
                }
                let mut arg = match optarg {
                    Some(a) => a.to_string(),
                    None => {
                        i += 1;
                        args[i - 1].clone()
                    }
                };
                if specs[k].kind == Kind::Float {
                    if !is_float_arg(arg.as_bytes()) {
                        warn(&format!(
                            "Value \"{arg}\" invalid for option {tryopt} (real number expected)\n"
                        ));
                        continue;
                    }
                    arg.retain(|c| c != '_');
                }
                out[k] = Some(arg);
            }
        }
    }
    out
}

/// Getopt::Long's PAT_FLOAT, `^[-+]?(?=[0-9.])[0-9_]*(\.[0-9_]+)?([eE][-+]?[0-9_]+)?$`, where
/// `$` also matches before a final newline.
pub(crate) fn is_float_arg(b: &[u8]) -> bool {
    fn whole(b: &[u8]) -> bool {
        let digit = |c: u8| c.is_ascii_digit() || c == b'_';
        let mut i = 0;
        if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
            i += 1;
        }
        if !(i < b.len() && (b[i].is_ascii_digit() || b[i] == b'.')) {
            return false;
        }
        while i < b.len() && digit(b[i]) {
            i += 1;
        }
        if i + 1 < b.len() && b[i] == b'.' && digit(b[i + 1]) {
            i += 1;
            while i < b.len() && digit(b[i]) {
                i += 1;
            }
        }
        if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
            let mut j = i + 1;
            if j < b.len() && (b[j] == b'+' || b[j] == b'-') {
                j += 1;
            }
            if j < b.len() && digit(b[j]) {
                while j < b.len() && digit(b[j]) {
                    j += 1;
                }
                i = j;
            }
        }
        i == b.len()
    }
    whole(b) || (b.last() == Some(&b'\n') && whole(&b[..b.len() - 1]))
}

/// Perl's numeric value of a string, and whether the whole string is a number (if not, Perl
/// warns `Argument "..." isn't numeric`). Leading and trailing whitespace are allowed, as are
/// the infinity and NaN spellings of [`perl_numx`]; otherwise the longest leading decimal number
/// counts.
pub(crate) fn perl_num(s: &[u8]) -> (f64, bool) {
    let (v, ok, _) = perl_numx(s);
    (v, ok)
}

/// [`perl_num`], and whether a string that is not a number is an infinity or NaN with more after
/// it (`Inf5`, `nanx`, `infinit`). Perl warns about those only when it converts them on its way
/// to an integer: in `$a < $b`, when `$b` holds an integer. Spellings: `inf`, `infinity`, `nan`,
/// `nanq`, `nans`, `qnan`, `snan` in any case and signed, a NaN with a decimal, `0x` or `0b`
/// payload in brackets (`nan(1)`), and `1.#INF`, `1.#IND`, `1.#QNAN`, `1.#SNAN` with trailing
/// zeros. (Perl 5.34 takes some odder payloads, such as `nanq(1)x`, which are not reproduced.)
pub(crate) fn perl_numx(s: &[u8]) -> (f64, bool, bool) {
    let n = s.len();
    let mut i = 0;
    while i < n && is_space(s[i]) {
        i += 1;
    }
    let start = i;
    let negative = i < n && s[i] == b'-';
    if i < n && (s[i] == b'+' || s[i] == b'-') {
        i += 1;
    }
    let mant = i;
    let starts = |at: usize, w: &str| {
        s.len() >= at + w.len() && s[at..at + w.len()].eq_ignore_ascii_case(w.as_bytes())
    };
    let sign = |v: f64| if negative { -v } else { v };
    // 1.#INF and friends
    if starts(mant, "1.#") {
        let w = mant + 3;
        let hit = [
            ("INF", f64::INFINITY),
            ("IND", f64::NAN),
            ("QNAN", f64::NAN),
            ("SNAN", f64::NAN),
        ]
        .into_iter()
        .find(|(t, _)| starts(w, t));
        if let Some((t, v)) = hit {
            let mut j = w + t.len();
            while j < n && s[j] == b'0' {
                j += 1;
            }
            return (sign(v), trailing_space(s, j), true);
        }
    }
    while i < n && s[i].is_ascii_digit() {
        i += 1;
    }
    let mut digits = i - mant;
    if i < n && s[i] == b'.' {
        let f = i + 1;
        let mut j = f;
        while j < n && s[j].is_ascii_digit() {
            j += 1;
        }
        if digits > 0 || j > f {
            digits += j - f;
            i = j;
        }
    }
    if digits == 0 {
        let (v, mut j) = if starts(mant, "infinity") {
            (f64::INFINITY, mant + 8)
        } else if starts(mant, "inf") {
            (f64::INFINITY, mant + 3)
        } else if ["nanq", "nans", "qnan", "snan"]
            .iter()
            .any(|w| starts(mant, w))
        {
            (f64::NAN, mant + 4)
        } else if starts(mant, "nan") {
            (f64::NAN, mant + 3)
        } else {
            return (0.0, false, false);
        };
        if v.is_nan()
            && j < n
            && s[j] == b'('
            && let Some(k) = nan_payload(&s[j + 1..])
        {
            j += 1 + k;
        }
        return (sign(v), trailing_space(s, j), true);
    }
    if i < n && (s[i] == b'e' || s[i] == b'E') {
        let mut j = i + 1;
        if j < n && (s[j] == b'+' || s[j] == b'-') {
            j += 1;
        }
        if j < n && s[j].is_ascii_digit() {
            while j < n && s[j].is_ascii_digit() {
                j += 1;
            }
            i = j;
        }
    }
    // the text matched is ASCII digits, sign, point and exponent, so it parses
    let value = std::str::from_utf8(&s[start..i])
        .ok()
        .and_then(|t| t.parse::<f64>().ok())
        .unwrap_or(0.0);
    (value, trailing_space(s, i), false)
}

/// Whether only whitespace follows position i.
fn trailing_space(s: &[u8], i: usize) -> bool {
    s[i.min(s.len())..].iter().all(|&c| is_space(c))
}

/// A NaN payload after `(`: digits, `0x` hex digits or `0b` binary digits, then `)`; returns the
/// length taken, the `)` included.
fn nan_payload(s: &[u8]) -> Option<usize> {
    let (skip, ok): (usize, fn(u8) -> bool) =
        if s.len() > 1 && s[0] == b'0' && (s[1] | 0x20) == b'x' {
            (2, |c: u8| c.is_ascii_hexdigit())
        } else if s.len() > 1 && s[0] == b'0' && (s[1] | 0x20) == b'b' {
            (2, |c: u8| c == b'0' || c == b'1')
        } else {
            (0, |c: u8| c.is_ascii_digit())
        };
    let k = s[skip..].iter().take_while(|&&c| ok(c)).count();
    (k > 0 && s.get(skip + k) == Some(&b')')).then_some(skip + k + 1)
}

/// How Perl shows a string in `Argument "%s" isn't numeric` (sv.c, S_not_a_number, in the C
/// locale): control characters as `^X` or `\n`-style escapes, bytes above 127 as `M-` and their
/// low seven bits, cut after 56 output bytes with `...`.
pub(crate) fn not_a_number_display(s: &[u8]) -> String {
    const LIMIT: usize = 56;
    let mut d = String::new();
    let mut k = 0;
    while k < s.len() && d.len() < LIMIT {
        let mut ch = s[k];
        if !ch.is_ascii() {
            d.push_str("M-");
            ch &= 127;
        }
        match ch {
            b'\n' => d.push_str("\\n"),
            b'\r' => d.push_str("\\r"),
            0x0c => d.push_str("\\f"),
            b'\\' => d.push_str("\\\\"),
            0 => d.push_str("\\0"),
            0x20..=0x7e => d.push(ch as char),
            _ => {
                d.push('^');
                d.push((ch ^ 64) as char);
            }
        }
        k += 1;
    }
    if k < s.len() {
        d.push_str("...");
    }
    d
}

/// A hash key as Perl names it in `Use of uninitialized value $h{"KEY"}`.
pub(crate) fn key_display(s: &[u8]) -> String {
    let mut d = String::from("\"");
    for (k, &c) in s.iter().enumerate() {
        if k == 32 {
            d.push_str("\"...");
            return d;
        }
        match c {
            b'"' => d.push_str("\\\""),
            b'\\' => d.push_str("\\\\"),
            0x20..=0x7e => d.push(c as char),
            _ => d.push_str(&format!("\\{c:o}")),
        }
    }
    d.push('"');
    d
}

/// `printf "%d"` of a Perl number: truncated towards zero; `Inf`, `-Inf` and `NaN` as words.
pub(crate) fn fmt_d(x: f64) -> String {
    if x.is_nan() {
        "NaN".to_string()
    } else if x.is_infinite() {
        if x > 0.0 {
            "Inf".to_string()
        } else {
            "-Inf".to_string()
        }
    } else {
        format!("{}", x.trunc() as i64)
    }
}

/// `%-Ns` of a byte string: left-justified, padded with spaces to N bytes.
pub(crate) fn pad(s: &[u8], width: usize) -> Vec<u8> {
    let mut v = s.to_vec();
    while v.len() < width {
        v.push(b' ');
    }
    v
}

/// `open(FILE_IN, "$name")`, two-argument form: leading and trailing whitespace are dropped, a
/// leading `<` means read, and `-` is standard input. (Pipes and the other modes the two-argument
/// form allows are not followed: such a name is opened as a file.) The error is the errno that
/// Perl's `die` would exit with.
pub(crate) fn open_in(name: &str) -> Result<Box<dyn BufRead>, i32> {
    let mut n = trim(name.as_bytes());
    if n.first() == Some(&b'<') {
        n = trim(&n[1..]);
    }
    if n == b"-" {
        return Ok(Box::new(BufReader::new(io::stdin())));
    }
    let path = String::from_utf8_lossy(n).into_owned();
    match File::open(&path) {
        Ok(f) => Ok(Box::new(BufReader::with_capacity(1 << 16, f))),
        Err(e) => Err(e.raw_os_error().unwrap_or(ENOENT)),
    }
}

/// `open(FILE_OUT, ">$path")`: whitespace after the `>` and at the end is dropped, and a second
/// `>` means append.
pub(crate) fn open_out(path: &str) -> Result<BufWriter<File>, i32> {
    let mut n = path.as_bytes();
    while n.first().is_some_and(|&c| is_space(c)) {
        n = &n[1..];
    }
    let append = n.first() == Some(&b'>');
    if append {
        n = &n[1..];
    }
    let n = trim(n);
    let p = String::from_utf8_lossy(n).into_owned();
    let f = if append {
        OpenOptions::new().append(true).create(true).open(&p)
    } else {
        File::create(&p)
    };
    match f {
        Ok(f) => Ok(BufWriter::with_capacity(1 << 16, f)),
        Err(e) => Err(e.raw_os_error().unwrap_or(ENOENT)),
    }
}

/// `system("mkdir -p " . $dir)`: Perl splits the command at whitespace and runs `mkdir` with
/// the words, so its messages and their absence are those of the system's mkdir. (When the
/// directory name holds shell metacharacters Perl hands the command to `sh -c`; the port never
/// runs a shell and splits the same way.)
pub(crate) fn mkdir_p(dir: &str) {
    let words: Vec<&str> = dir
        .split(|c: char| c.is_ascii() && is_space(c as u8))
        .filter(|w| !w.is_empty())
        .collect();
    let _ = Command::new("mkdir").arg("-p").args(&words).status();
}

/// One line from a Perl `<FH>` read: up to and including the next newline. A read error ends
/// the file, as Perl's readline returns undef on one (a directory opened as a file reads as
/// empty, for one).
pub(crate) fn read_line(r: &mut dyn BufRead, buf: &mut Vec<u8>) -> bool {
    buf.clear();
    matches!(r.read_until(b'\n', buf), Ok(n) if n > 0)
}

// ---------------------------------------------------------------------------------------------
// scalar localtime

const DAYS: [&str; 7] = ["Sun", "Mon", "Tue", "Wed", "Thu", "Fri", "Sat"];
const MONTHS: [&str; 12] = [
    "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
];

/// `scalar localtime` for the current time.
pub(crate) fn localtime_now() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    localtime_string(secs)
}

/// Perl's `scalar localtime($secs)`, `"Tue Dec 29 21:05:03 2026"`, in the time zone the C
/// library would use: `TZ` (a zoneinfo file, absolute or under `TZDIR` or
/// /usr/share/zoneinfo, or a POSIX rule such as `EST5EDT,M3.2.0,M11.1.0`), else
/// /etc/localtime, else UTC.
pub fn localtime_string(secs: i64) -> String {
    localtime_string_tz(secs, std::env::var("TZ").ok().as_deref())
}

/// [`localtime_string`] with `tz` for the `TZ` environment variable (None: unset).
pub fn localtime_string_tz(secs: i64, tz: Option<&str>) -> String {
    let t = secs + local_offset(secs, tz);
    let days = t.div_euclid(86_400);
    let rem = t.rem_euclid(86_400);
    let (y, m, d) = civil_from_days(days);
    let wday = (days + 4).rem_euclid(7) as usize;
    format!(
        "{} {} {:2} {:02}:{:02}:{:02} {}",
        DAYS[wday],
        MONTHS[(m - 1) as usize],
        d,
        rem / 3600,
        rem % 3600 / 60,
        rem % 60,
        y
    )
}

/// Seconds east of UTC at `secs`.
fn local_offset(secs: i64, tz: Option<&str>) -> i64 {
    let zone = match tz {
        None => std::fs::read("/etc/localtime")
            .ok()
            .and_then(|b| Zone::parse_tzif(&b)),
        Some(tz) => {
            let tz = tz.strip_prefix(':').unwrap_or(tz).to_string();
            if tz.is_empty() {
                None
            } else {
                let dir =
                    std::env::var("TZDIR").unwrap_or_else(|_| "/usr/share/zoneinfo".to_string());
                let path = if tz.starts_with('/') {
                    tz.clone()
                } else {
                    format!("{dir}/{tz}")
                };
                std::fs::read(&path)
                    .ok()
                    .and_then(|b| Zone::parse_tzif(&b))
                    .or_else(|| {
                        let r = Rule::parse(tz.as_bytes())?;
                        if r.no_rule
                            && let Some((dst_east, ..)) = &r.dst
                            && let Some(z) = std::fs::read(format!("{dir}/posixrules"))
                                .ok()
                                .and_then(|b| Zone::parse_tzif(&b))
                                .and_then(|z| z.with_offsets(r.std_east, *dst_east))
                        {
                            return Some(z);
                        }
                        Some(Zone {
                            trans: vec![],
                            idx: vec![],
                            types: vec![],
                            isstd: vec![],
                            isut: vec![],
                            rule: Some(r),
                        })
                    })
            }
        }
    };
    zone.map_or(0, |z| z.offset(secs))
}

/// Days since 1970-01-01 to (year, month, day), proleptic Gregorian.
fn civil_from_days(z: i64) -> (i64, i64, i64) {
    let z = z + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    (y, m, d)
}

/// (year, month, day) to days since 1970-01-01.
fn days_from_civil(y: i64, m: i64, d: i64) -> i64 {
    let y = if m <= 2 { y - 1 } else { y };
    let era = y.div_euclid(400);
    let yoe = y.rem_euclid(400);
    let mp = if m > 2 { m - 3 } else { m + 9 };
    let doy = (153 * mp + 2) / 5 + d - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    era * 146_097 + doe - 719_468
}

fn is_leap(y: i64) -> bool {
    (y % 4 == 0 && y % 100 != 0) || y % 400 == 0
}

fn month_days(y: i64, m: i64) -> i64 {
    match m {
        2 if is_leap(y) => 29,
        2 => 28,
        4 | 6 | 9 | 11 => 30,
        _ => 31,
    }
}

/// A zoneinfo (TZif) file's transitions, and the POSIX rule for times after the last one.
struct Zone {
    trans: Vec<i64>,
    idx: Vec<u8>,
    /// (seconds east of UTC, DST) of each local time type
    types: Vec<(i64, bool)>,
    /// each type's standard/wall and UT/local indicators (missing ones are false, as in glibc)
    isstd: Vec<bool>,
    isut: Vec<bool>,
    rule: Option<Rule>,
}

impl Zone {
    fn parse_tzif(b: &[u8]) -> Option<Zone> {
        let be32 = |p: usize| -> Option<u32> {
            b.get(p..p + 4)
                .map(|s| u32::from_be_bytes([s[0], s[1], s[2], s[3]]))
        };
        let header = |p: usize| -> Option<[usize; 6]> {
            if b.get(p..p + 4)? != b"TZif" {
                return None;
            }
            let mut c = [0usize; 6];
            for (k, v) in c.iter_mut().enumerate() {
                *v = be32(p + 20 + 4 * k)? as usize;
            }
            Some(c)
        };
        let c1 = header(0)?;
        let version = *b.get(4)?;
        // isutcnt, isstdcnt, leapcnt, timecnt, typecnt, charcnt
        let block = |c: &[usize; 6], tsize: usize| {
            c[3] * tsize + c[3] + c[4] * 6 + c[5] + c[2] * (tsize + 4) + c[1] + c[0]
        };
        let (p, c, tsize) = if version >= b'2' {
            let p2 = 44 + block(&c1, 4);
            (p2 + 44, header(p2)?, 8)
        } else {
            (44, c1, 4)
        };
        let mut q = p;
        let mut trans = Vec::with_capacity(c[3]);
        for _ in 0..c[3] {
            let s = b.get(q..q + tsize)?;
            trans.push(if tsize == 8 {
                i64::from_be_bytes([s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]])
            } else {
                i64::from(i32::from_be_bytes([s[0], s[1], s[2], s[3]]))
            });
            q += tsize;
        }
        let idx = b.get(q..q + c[3])?.to_vec();
        q += c[3];
        let mut types = Vec::with_capacity(c[4]);
        for _ in 0..c[4] {
            let s = b.get(q..q + 6)?;
            types.push((
                i64::from(i32::from_be_bytes([s[0], s[1], s[2], s[3]])),
                s[4] != 0,
            ));
            q += 6;
        }
        if types.is_empty() || idx.iter().any(|&k| k as usize >= types.len()) {
            return None;
        }
        // past the abbreviations and the leap seconds: the indicators
        q += c[5] + c[2] * (tsize + 4);
        let isstd: Vec<bool> = b.get(q..q + c[1])?.iter().map(|&x| x != 0).collect();
        q += c[1];
        let isut: Vec<bool> = b.get(q..q + c[0])?.iter().map(|&x| x != 0).collect();
        let rule = if tsize == 8 {
            let end = p + block(&c, 8);
            b.get(end..).and_then(|f| {
                let f = f.strip_prefix(b"\n")?;
                let e = f.iter().position(|&x| x == b'\n')?;
                Rule::parse(&f[..e])
            })
        } else {
            None
        };
        Some(Zone {
            trans,
            idx,
            types,
            isstd,
            isut,
            rule,
        })
    }

    /// glibc's `__tzfile_default`, for a TZ string with a DST name and no rule (`EST5EDT`,
    /// `ABC5DEF4`): the transitions of this zone (the `posixrules` file) with two types left,
    /// standard at `std_east` and DST at `dst_east`, each transition moved by the difference
    /// between the file's offset and the string's unless the file gives it in UT. The file's
    /// offsets are those of the latest standard and DST transitions (`__tzfile_read`). The
    /// file's own POSIX rule still applies from its last transition on, with its own offsets.
    /// None with fewer than two types, as glibc then uses the string's default rules.
    fn with_offsets(mut self, std_east: i64, dst_east: i64) -> Option<Zone> {
        if self.types.len() < 2 {
            return None;
        }
        let (rule_std, rule_dst) = if self.trans.is_empty() {
            (self.types[0].0, self.types[0].0)
        } else {
            let (mut s, mut d) = (None, None);
            for &k in self.idx.iter().rev() {
                let (off, isdst) = self.types[k as usize];
                if s.is_none() && !isdst {
                    s = Some(off);
                } else if d.is_none() && isdst {
                    d = Some(off);
                }
                if s.is_some() && d.is_some() {
                    break;
                }
            }
            let s = s.unwrap_or(0);
            (s, d.unwrap_or(s))
        };
        // whether wall clock time was DST as of the previous transition
        let mut wall_dst = false;
        for i in 0..self.trans.len() {
            let k = self.idx[i] as usize;
            let isdst = self.types[k].1;
            self.idx[i] = u8::from(isdst);
            if self.isut.get(k).copied().unwrap_or(false) {
                // given in UT: nothing to correct
            } else if wall_dst && !self.isstd.get(k).copied().unwrap_or(false) {
                self.trans[i] += dst_east - rule_dst;
            } else {
                self.trans[i] += std_east - rule_std;
            }
            wall_dst = isdst;
        }
        self.types = vec![(std_east, false), (dst_east, true)];
        self.isstd.clear();
        self.isut.clear();
        Some(self)
    }

    /// glibc's `__tzfile_compute`: before the first transition, or with none, the first
    /// standard-time type; from the last one on, the file's POSIX rule if it has one.
    fn offset(&self, t: i64) -> i64 {
        if self.types.is_empty() {
            // a POSIX rule alone (TZ held a rule, not a file)
            return self.rule.as_ref().map_or(0, |r| r.offset(t));
        }
        if self.trans.is_empty() || t < self.trans[0] {
            return self
                .types
                .iter()
                .find(|ty| !ty.1)
                .unwrap_or(&self.types[0])
                .0;
        }
        if let Some(r) = &self.rule
            && t >= *self.trans.last().unwrap()
        {
            return r.offset(t);
        }
        let k = self.trans.partition_point(|&x| x <= t) - 1;
        self.types[self.idx[k] as usize].0
    }
}

/// A day in a POSIX TZ rule: `Jn` (1 to 365, no 29 February), `n` (0 to 365) or `Mm.w.d`.
enum RuleDay {
    Julian1(i64),
    Julian0(i64),
    Month(i64, i64, i64),
}

/// A POSIX TZ string: `std offset [dst [offset] [,start[/time],end[/time]]]`.
struct Rule {
    std_east: i64,
    dst: Option<(i64, RuleDay, i64, RuleDay, i64)>,
    /// a DST name with no rule (nothing, or a lone `,`, after it): glibc's default rules apply
    no_rule: bool,
}

impl Rule {
    fn parse(s: &[u8]) -> Option<Rule> {
        let mut p = 0;
        Self::name(s, &mut p)?;
        let std_east = -Self::offset_hms(s, &mut p)?;
        if p == s.len() {
            return Some(Rule {
                std_east,
                dst: None,
                no_rule: false,
            });
        }
        Self::name(s, &mut p)?;
        let mut dst_east = std_east + 3600;
        if p < s.len() && s[p] != b',' {
            dst_east = -Self::offset_hms(s, &mut p)?;
        }
        // glibc: no rule when nothing or a lone ',' follows the DST name and offset
        let no_rule = p == s.len() || &s[p..] == b",";
        let (d1, t1, d2, t2) = if no_rule {
            // glibc's default when a DST name has no rule and no posixrules file applies
            // (local_offset tries that file first): the United States' rules
            (
                RuleDay::Month(3, 2, 0),
                7200,
                RuleDay::Month(11, 1, 0),
                7200,
            )
        } else {
            if s[p] != b',' {
                return None;
            }
            p += 1;
            let (d1, t1) = Self::date(s, &mut p)?;
            if s.get(p) != Some(&b',') {
                return None;
            }
            p += 1;
            let (d2, t2) = Self::date(s, &mut p)?;
            if p != s.len() {
                return None;
            }
            (d1, t1, d2, t2)
        };
        Some(Rule {
            std_east,
            dst: Some((dst_east, d1, t1, d2, t2)),
            no_rule,
        })
    }

    fn name(s: &[u8], p: &mut usize) -> Option<()> {
        if s.get(*p) == Some(&b'<') {
            let e = s[*p..].iter().position(|&c| c == b'>')?;
            *p += e + 1;
            return Some(());
        }
        let a = *p;
        while *p < s.len() && s[*p].is_ascii_alphabetic() {
            *p += 1;
        }
        (*p - a >= 3).then_some(())
    }

    fn num(s: &[u8], p: &mut usize) -> Option<i64> {
        let a = *p;
        while *p < s.len() && s[*p].is_ascii_digit() {
            *p += 1;
        }
        if *p == a {
            return None;
        }
        std::str::from_utf8(&s[a..*p]).ok()?.parse().ok()
    }

    /// A zone's offset: `[+-]hh[:mm[:ss]]` as [`Rule::hms`], but glibc's `compute_offset`
    /// caps hours at 24 and minutes and seconds at 59.
    fn offset_hms(s: &[u8], p: &mut usize) -> Option<i64> {
        let neg = s.get(*p) == Some(&b'-');
        if matches!(s.get(*p), Some(b'+' | b'-')) {
            *p += 1;
        }
        let mut v = [0i64; 3];
        v[0] = Self::num(s, p)?;
        for slot in v.iter_mut().skip(1) {
            if s.get(*p) == Some(&b':') {
                *p += 1;
                *slot = Self::num(s, p)?;
            } else {
                break;
            }
        }
        let secs = v[0].min(24) * 3600 + v[1].min(59) * 60 + v[2].min(59);
        Some(if neg { -secs } else { secs })
    }

    /// `[+-]hh[:mm[:ss]]` in seconds.
    fn hms(s: &[u8], p: &mut usize) -> Option<i64> {
        let mut sign = 1;
        if let Some(&c) = s.get(*p)
            && (c == b'+' || c == b'-')
        {
            sign = if c == b'-' { -1 } else { 1 };
            *p += 1;
        }
        let mut v = Self::num(s, p)? * 3600;
        for mult in [60, 1] {
            if s.get(*p) == Some(&b':') {
                *p += 1;
                v += Self::num(s, p)? * mult;
            } else {
                break;
            }
        }
        Some(sign * v)
    }

    fn date(s: &[u8], p: &mut usize) -> Option<(RuleDay, i64)> {
        let day = match s.get(*p)? {
            b'J' => {
                *p += 1;
                RuleDay::Julian1(Self::num(s, p)?)
            }
            b'M' => {
                *p += 1;
                let m = Self::num(s, p)?;
                if s.get(*p) != Some(&b'.') {
                    return None;
                }
                *p += 1;
                let w = Self::num(s, p)?;
                if s.get(*p) != Some(&b'.') {
                    return None;
                }
                *p += 1;
                let d = Self::num(s, p)?;
                if !(1..=12).contains(&m) || !(1..=5).contains(&w) || d > 6 {
                    return None;
                }
                RuleDay::Month(m, w, d)
            }
            _ => RuleDay::Julian0(Self::num(s, p)?),
        };
        let mut time = 7200;
        if s.get(*p) == Some(&b'/') {
            *p += 1;
            time = Self::hms(s, p)?;
        }
        Some((day, time))
    }

    /// Days since 1970 of the rule's day in `year`.
    fn day(year: i64, d: &RuleDay) -> i64 {
        let jan1 = days_from_civil(year, 1, 1);
        match *d {
            RuleDay::Julian1(n) => jan1 + n - 1 + i64::from(is_leap(year) && n >= 60),
            RuleDay::Julian0(n) => jan1 + n,
            RuleDay::Month(m, w, wd) => {
                let first = days_from_civil(year, m, 1);
                let first_wday = (first + 4).rem_euclid(7);
                let mut day = 1 + (wd - first_wday).rem_euclid(7) + (w - 1) * 7;
                while day > month_days(year, m) {
                    day -= 7;
                }
                first + day - 1
            }
        }
    }

    /// glibc's `compute_change` and `__tz_compute`: the rule's two changes in the UTC year of
    /// `t`, counted from 1 January of that year, but from 1970-01-01 for 1970 and earlier (so
    /// before 1970 a northern-hemisphere rule never gives DST, a southern one always does).
    fn offset(&self, t: i64) -> i64 {
        let Some((dst_east, d1, t1, d2, t2)) = &self.dst else {
            return self.std_east;
        };
        let year = civil_from_days(t.div_euclid(86_400)).0;
        let jan1 = days_from_civil(year, 1, 1);
        let base = if year > 1970 { jan1 } else { 0 };
        let start = (base + Self::day(year, d1) - jan1) * 86_400 + t1 - self.std_east;
        let end = (base + Self::day(year, d2) - jan1) * 86_400 + t2 - dst_east;
        let dst = if start > end {
            t < end || t >= start
        } else {
            t >= start && t < end
        };
        if dst { *dst_east } else { self.std_east }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_as_perl_reads_them() {
        // checked against perl 5.34: `my $y = $x + 0` and its warnings
        let cases: &[(&str, f64, bool)] = &[
            ("12", 12.0, true),
            (" 12", 12.0, true),
            ("12 ", 12.0, true),
            ("0x10", 0.0, false),
            ("1_000", 1.0, false),
            ("inf", f64::INFINITY, true),
            ("Infinity", f64::INFINITY, true),
            ("-inf", f64::NEG_INFINITY, true),
            (".5", 0.5, true),
            ("5.", 5.0, true),
            ("+5", 5.0, true),
            ("-", 0.0, false),
            ("", 0.0, false),
            ("1e", 1.0, false),
            ("1e+", 1.0, false),
            ("1.5e3x", 1500.0, false),
            ("infx", f64::INFINITY, false),
            ("66.6", 66.6, true),
            ("OZ123176.1:300000001-308000000", 0.0, false),
            ("2L", 2.0, false),
        ];
        for &(s, v, ok) in cases {
            assert_eq!(perl_num(s.as_bytes()), (v, ok), "{s:?}");
        }
        let (v, ok) = perl_num(b"NaN ");
        assert!(v.is_nan() && ok);
        let (v, ok) = perl_num(b"nanq");
        assert!(v.is_nan() && ok);
        // checked with perl 5.34: (numeric, an infinity or NaN with more after it)
        for (s, ok, infnan) in [
            ("Inf5", false, true),
            ("infinit", false, true),
            (" infx ", false, true),
            ("-infx", false, true),
            ("nanq5", false, true),
            ("nan(1)", true, true),
            ("NaN(0x1)", true, true),
            ("nan(0b1)", true, true),
            ("snan(2)", true, true),
            ("nan()", false, true),
            ("nan(1", false, true),
            ("nan (1)", false, true),
            ("1.#INF", true, true),
            ("-1.#INF", true, true),
            ("1.#inf", true, true),
            ("1.#IND00", true, true),
            ("1.#QNAN", true, true),
            ("1.#INFx", false, true),
            ("1.#INF0x", false, true),
            ("2.#INF", false, false),
            ("1e2x", false, false),
            ("0x", false, false),
            ("abc", false, false),
        ] {
            let (_, o, i) = perl_numx(s.as_bytes());
            assert_eq!((o, o || i), (ok, ok || infnan), "{s:?}");
        }
        assert_eq!(perl_numx(b"-1.#INF").0, f64::NEG_INFINITY);
        assert_eq!(perl_numx(b"2.#INF").0, 2.0);
    }

    #[test]
    fn float_option_values() {
        for ok in [
            "50", "-1", "+.5e-3", "1_0", "5_", ".5", "1e5", "0", "070", "5\n",
        ] {
            assert!(is_float_arg(ok.as_bytes()), "{ok:?}");
        }
        for bad in [
            "", ".", "5.", "_5", "1e", ".5e", "x", "inf", "1.5.3", "0x10", "5 ", "--5",
        ] {
            assert!(!is_float_arg(bad.as_bytes()), "{bad:?}");
        }
    }

    #[test]
    fn not_a_number_display_matches_perl() {
        assert_eq!(not_a_number_display(b"chr1"), "chr1");
        assert_eq!(not_a_number_display(b"a\tb\\c\r"), "a^Ib\\\\c\\r");
        assert_eq!(not_a_number_display(&[0xc3, 0xa9]), "M-CM-)");
        let long = "x".repeat(60);
        assert_eq!(
            not_a_number_display(long.as_bytes()),
            format!("{}...", "x".repeat(56))
        );
        let exact = "y".repeat(56);
        assert_eq!(not_a_number_display(exact.as_bytes()), exact);
    }

    fn opts(args: &[&str]) -> (Vec<Option<String>>, String) {
        const SPECS: &[Spec] = &[
            Spec {
                names: &["result", "i"],
                kind: Kind::Str,
            },
            Spec {
                names: &["remove", "r"],
                kind: Kind::Flag,
            },
            Spec {
                names: &["cmscore1", "c1"],
                kind: Kind::Float,
            },
            Spec {
                names: &["isoscore1", "e1"],
                kind: Kind::Float,
            },
            Spec {
                names: &["isoscore2", "e2"],
                kind: Kind::Float,
            },
        ];
        let args: Vec<String> = args.iter().map(|s| s.to_string()).collect();
        let mut w = String::new();
        let v = get_options(&args, SPECS, &mut |m: &str| w.push_str(m));
        (v, w)
    }

    #[test]
    fn getopt_long_defaults() {
        let (v, w) = opts(&["-i", "a", "--res", "b", "-c", "5_0", "+r", "stray"]);
        assert_eq!(v[0].as_deref(), Some("b"));
        assert_eq!(v[1].as_deref(), Some("1"));
        assert_eq!(v[2].as_deref(), Some("50"));
        assert_eq!(w, "");
        let (v, w) = opts(&[
            "-e",
            "3",
            "--BOGUS",
            "-c1=x",
            "-I=f",
            "--remove=1",
            "-",
            "+",
            "-c1",
        ]);
        assert_eq!(v[0].as_deref(), Some("f"));
        assert_eq!(v[1], None);
        assert_eq!(
            w,
            "Option e is ambiguous (e1, e2)\nUnknown option: bogus\nValue \"x\" invalid for option c1 (real number expected)\n\
             Option remove does not take an argument\nMissing option after +\nOption c1 requires an argument\n"
        );
        let (v, _) = opts(&["-i", "x", "--", "-i", "y"]);
        assert_eq!(v[0].as_deref(), Some("x"));
        let (v, w) = opts(&["-i", "-r"]);
        assert_eq!(
            (v[0].as_deref(), v[1].as_deref(), w.as_str()),
            (Some("-r"), None, "")
        );
    }

    #[test]
    fn civil_dates() {
        assert_eq!(civil_from_days(0), (1970, 1, 1));
        assert_eq!(days_from_civil(2000, 2, 29), 11_016);
        assert_eq!(civil_from_days(11_016), (2000, 2, 29));
        assert_eq!(civil_from_days(-1), (1969, 12, 31));
    }

    #[test]
    fn posix_rules() {
        let r = Rule::parse(b"GMT0BST,M3.5.0/1,M10.5.0").unwrap();
        // 2026-03-29 00:59:59 UTC is GMT, 01:00:00 BST; 2026-10-25 00:59:59 UTC BST, 01:00 GMT
        let mar = days_from_civil(2026, 3, 29) * 86_400;
        assert_eq!(r.offset(mar + 3599), 0);
        assert_eq!(r.offset(mar + 3600), 3600);
        let oct = days_from_civil(2026, 10, 25) * 86_400;
        assert_eq!(r.offset(oct + 3599), 3600);
        assert_eq!(r.offset(oct + 3600), 0);
        let r = Rule::parse(b"AEST-10AEDT,M10.1.0,M4.1.0/3").unwrap();
        assert_eq!(r.offset(days_from_civil(2026, 1, 15) * 86_400), 39_600);
        assert_eq!(r.offset(days_from_civil(2026, 7, 15) * 86_400), 36_000);
        assert_eq!(Rule::parse(b"<+0330>-3:30").unwrap().offset(0), 12_600);
        assert!(Rule::parse(b"x").is_none());
    }
}
