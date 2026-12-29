//! tRNAscan-SE 2.0.12's two high-confidence filters, `bin/EukHighConfidenceFilter` and
//! `bin/MitoHighConfidenceFilter` (Perl; Chan and Lowe), ported line for line so that their
//! output files, standard output, standard error and exit statuses are the same byte for byte,
//! their bugs included (see `notes/` in the repository for the list).
//!
//! Both read a tRNAscan-SE output file (`-o`, made with `--detail`) and its secondary structure
//! file (`-f`), tag or remove tRNAs that fail their score and anticodon tests, and write
//! `PREFIX.out`, `PREFIX.ss` and `PREFIX.log` into the output directory.
//!
//! [`euk_main`] and [`mito_main`] take the whole command line, program name first (as
//! `std::env::args()` gives it): the name stands where Perl puts the script's path in its
//! warnings. They return the exit status.

mod perl;

pub mod euk;
pub mod mito;

pub use euk::{euk_main, euk_run};
pub use mito::{mito_main, mito_run};
pub use perl::{localtime_string, localtime_string_tz};

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};

use perl::{is_space, perl_num, trim};

/// A `die`: its message and the exit status Perl would give it (errno at that point, else 255).
pub(crate) struct Die {
    pub(crate) msg: String,
    pub(crate) code: i32,
}

pub(crate) type Run<T> = Result<T, Die>;

pub(crate) fn die(msg: impl Into<String>, code: i32) -> Die {
    Die {
        msg: msg.into(),
        code,
    }
}

/// Standard output and error, and what Perl adds to its warnings.
pub(crate) struct Ctx<'a> {
    /// `$0`: the program name as invoked
    prog: String,
    /// `$.` of FILE_IN while it is open; Perl appends `, <FILE_IN> line N` to a warning when it
    /// is not 0
    pub(crate) in_line: u64,
    out: &'a mut dyn Write,
    err: &'a mut dyn Write,
}

impl<'a> Ctx<'a> {
    pub(crate) fn new(
        args: &[String],
        default: &str,
        out: &'a mut dyn Write,
        err: &'a mut dyn Write,
    ) -> Ctx<'a> {
        Ctx {
            prog: args.first().cloned().unwrap_or_else(|| default.to_string()),
            in_line: 0,
            out,
            err,
        }
    }

    /// `print "..."` (standard output; write errors are ignored, as Perl ignores them)
    pub(crate) fn print(&mut self, s: &str) {
        let _ = self.out.write_all(s.as_bytes());
    }

    /// `print STDERR ...`
    pub(crate) fn eprint(&mut self, s: &[u8]) {
        let _ = self.err.write_all(s);
    }

    /// A Perl warning: `MSG at PROG line L[, <FILE_IN> line N].`
    pub(crate) fn warn(&mut self, msg: &str, line: u32) {
        let mut s = format!("{msg} at {} line {line}", self.prog);
        if self.in_line > 0 {
            s.push_str(&format!(", <FILE_IN> line {}", self.in_line));
        }
        s.push_str(".\n");
        self.eprint(s.as_bytes());
    }

    /// A `die`: the message on standard error, then the exit status.
    pub(crate) fn finish(&mut self, r: Run<()>) -> i32 {
        let code = match r {
            Ok(()) => 0,
            Err(d) => {
                self.eprint(d.msg.as_bytes());
                d.code
            }
        };
        let _ = self.out.flush();
        let _ = self.err.flush();
        code
    }

    /// `$x < $y` where `$x` holds text from the input: its numeric value, warning as Perl does
    /// when it is not a number. `name` is the variable Perl names when the value is undefined;
    /// `y_int` whether `$y` holds an integer (see [`Ctx::num_vs`]).
    pub(crate) fn num_lt(
        &mut self,
        v: &Option<Vec<u8>>,
        name: Option<&str>,
        y_int: bool,
        line: u32,
    ) -> f64 {
        match v {
            None => {
                let n = name.map(|n| format!(" {n}")).unwrap_or_default();
                self.warn(
                    &format!("Use of uninitialized value{n} in numeric lt (<)"),
                    line,
                );
                0.0
            }
            Some(s) => self.num_vs(s, y_int, line),
        }
    }

    /// The numeric value of text from the input converted on Perl's way to an integer, warning
    /// when it is not a number. In `$a < $b` that is `$b` (converted first), and `$a` when `$b`
    /// holds an integer; a value converted once does not warn again, nor do its copies.
    pub(crate) fn num(&mut self, s: &[u8], line: u32) -> f64 {
        self.num_vs(s, true, line)
    }

    /// `$a` in `$a < $b`: Perl converts `$a` on its way to an integer when `$b` holds one
    /// (`b_int`), else straight to a float, which does not warn about an infinity or NaN with
    /// more after it (`Inf5`).
    pub(crate) fn num_vs(&mut self, s: &[u8], b_int: bool, line: u32) -> f64 {
        let (x, ok, infnan) = perl::perl_numx(s);
        if !ok && (b_int || !infnan) {
            self.warn(
                &format!(
                    "Argument \"{}\" isn't numeric in numeric lt (<)",
                    perl::not_a_number_display(s)
                ),
                line,
            );
        }
        x
    }

    /// `$a < $b` with both holding text from the input: `$b` is converted first, on Perl's way to
    /// an integer, then `$a`, on that way only if `$b` turned out to be one. Returns both values.
    pub(crate) fn lt_texts(&mut self, a: &[u8], b: &[u8], line: u32) -> (f64, f64) {
        let bv = self.num(b, line);
        let av = self.num_vs(a, int_valued(bv, perl_num(b).1), line);
        (av, bv)
    }
}

/// Whether Perl holds a number it has converted as an integer (public IOK): a whole value that
/// fits, from text that is a number.
pub(crate) fn int_valued(v: f64, numeric: bool) -> bool {
    numeric && v.is_finite() && v.fract() == 0.0 && v.abs() < 9.2e18
}

/// The scripts print a dot to standard error every 1,000 lines read and a newline every 50,000.
pub(crate) fn progress(ctx: &mut Ctx, ct: u64) {
    if ct.is_multiple_of(1000) {
        ctx.eprint(b".");
    }
    if ct.is_multiple_of(50_000) {
        ctx.eprint(b"\n");
    }
}

/// The keys of the scripts' `%header`: which column holds what.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum K {
    Seqname,
    Anticodon,
    IntronStart,
    IntronEnd,
    Score,
    HmmScore,
    SsScore,
    HitOrigin,
    IsotypeType,
    TrnaId,
    Start,
    End,
    Isotype,
    IsotypeCm,
    IsotypeScore,
    Note,
    IntronCount,
}

const KEY_NAMES: [&str; 17] = [
    "seqname",
    "anticodon",
    "intron_start",
    "intron_end",
    "score",
    "hmm_score",
    "ss_score",
    "hit_origin",
    "isotype_type",
    "trna_id",
    "start",
    "end",
    "isotype",
    "isotype_cm",
    "isotype_score",
    "note",
    "intron_count",
];

/// `%header`: column index by key, filled in from the header lines as they come.
#[derive(Default)]
pub(crate) struct Header([Option<usize>; 17]);

impl Header {
    pub(crate) fn get(&self, k: K) -> Option<usize> {
        self.0[k as usize]
    }

    pub(crate) fn set(&mut self, k: K, i: usize) {
        self.0[k as usize] = Some(i);
    }

    /// `$columns[$header{KEY}]`: an undefined key warns and reads column 0, as in Perl; a
    /// column past the end of the row is undefined (None). (Perl's further warnings when such an
    /// undefined cell is used are not reproduced: tRNAscan-SE does not write short rows.)
    pub(crate) fn cell<'a>(
        &self,
        ctx: &mut Ctx,
        cols: &'a [Vec<u8>],
        k: K,
        line: u32,
    ) -> Option<&'a [u8]> {
        let i = match self.get(k) {
            Some(i) => i,
            None => {
                ctx.warn(
                    &format!(
                        "Use of uninitialized value $header{{\"{}\"}} in array element",
                        KEY_NAMES[k as usize]
                    ),
                    line,
                );
                0
            }
        };
        cols.get(i).map(Vec::as_slice)
    }

    /// The cell as a string (undefined reads as empty).
    pub(crate) fn str(&self, ctx: &mut Ctx, cols: &[Vec<u8>], k: K, line: u32) -> Vec<u8> {
        self.cell(ctx, cols, k, line).unwrap_or_default().to_vec()
    }
}

/// One line of a tRNAscan-SE output file as the scripts read it: `chomp`, `s/tRNA #/tRNA#/` on
/// the `Name` header line, `s/Intron Bounds/Intron\tBound/` on the `Sequence` one when
/// `fix_sequence`, then `split(/\t/, $line, -1)` and `trim` on every column. Returns the line as
/// changed and its columns.
pub(crate) fn split_row(raw: &[u8], fix_sequence: bool) -> (Vec<u8>, Vec<Vec<u8>>) {
    let mut line = raw.strip_suffix(b"\n").unwrap_or(raw).to_vec();
    if line.starts_with(b"Name") {
        replace_first(&mut line, b"tRNA #", b"tRNA#");
    }
    if fix_sequence && line.starts_with(b"Sequence") {
        replace_first(&mut line, b"Intron Bounds", b"Intron\tBound");
    }
    let cols = if line.is_empty() {
        Vec::new()
    } else {
        line.split(|&c| c == b'\t')
            .map(|c| trim(c).to_vec())
            .collect()
    };
    (line, cols)
}

fn replace_first(line: &mut Vec<u8>, from: &[u8], to: &[u8]) {
    if let Some(p) = find(line, from) {
        line.splice(p..p + from.len(), to.iter().copied());
    }
}

pub(crate) fn find(hay: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() {
        return Some(0);
    }
    hay.windows(needle.len()).position(|w| w == needle)
}

pub(crate) fn contains(hay: Option<&[u8]>, needle: &[u8]) -> bool {
    hay.is_some_and(|h| find(h, needle).is_some())
}

/// `$columns[0] =~ /^Sequence/ || $columns[0] =~ /^Name/ || $columns[0] =~ /^-----/`
pub(crate) fn is_header_row(cols: &[Vec<u8>]) -> bool {
    cols.first().is_some_and(|c| {
        c.starts_with(b"Sequence") || c.starts_with(b"Name") || c.starts_with(b"-----")
    })
}

/// `substr($id, 0, rindex($id, "."))`: with no dot, rindex is -1 and the last character goes.
pub(crate) fn seqname_of(id: &[u8]) -> Vec<u8> {
    match id.iter().rposition(|&c| c == b'.') {
        Some(p) => id[..p].to_vec(),
        None => id[..id.len().saturating_sub(1)].to_vec(),
    }
}

/// ArraytRNA::bsearch_id on `tRNAscan_id`, comparing as Perl's `lt` and `gt` do (bytes).
pub(crate) fn bsearch_id<T>(items: &[T], id: impl Fn(&T) -> &[u8], x: &[u8]) -> Option<usize> {
    let (mut l, mut u) = (0i64, items.len() as i64 - 1);
    while l <= u {
        let i = (l + u) / 2;
        let v = id(&items[i as usize]);
        if v < x {
            l = i + 1;
        } else if v > x {
            u = i - 1;
        } else {
            return Some(i as usize);
        }
    }
    None
}

/// The output files are written as Perl writes them; unlike Perl, a failed write is not
/// ignored: it ends the run with `Fail to write PATH` and errno.
pub(crate) fn put(w: &mut BufWriter<File>, b: &[u8], path: &str) -> Run<()> {
    w.write_all(b).map_err(|e| {
        die(
            format!("Fail to write {path}\n"),
            e.raw_os_error().unwrap_or(5),
        )
    })
}

pub(crate) fn close(mut w: BufWriter<File>, path: &str) -> Run<()> {
    w.flush().map_err(|e| {
        die(
            format!("Fail to write {path}\n"),
            e.raw_os_error().unwrap_or(5),
        )
    })
}

// ---------------------------------------------------------------------------------------------
// secondary structure file lines, the scripts' regular expressions

/// A cursor for the scripts' regular expressions, all of which match greedily without needing
/// to backtrack.
struct M<'a> {
    s: &'a [u8],
    p: usize,
}

impl M<'_> {
    fn lit(&mut self, t: &[u8]) -> bool {
        if self.s[self.p..].starts_with(t) {
            self.p += t.len();
            true
        } else {
            false
        }
    }

    fn run(&mut self, f: impl Fn(u8) -> bool) -> bool {
        let a = self.p;
        while self.p < self.s.len() && f(self.s[self.p]) {
            self.p += 1;
        }
        self.p > a
    }

    fn one(&mut self, f: impl Fn(u8) -> bool) -> bool {
        if self.p < self.s.len() && f(self.s[self.p]) {
            self.p += 1;
            true
        } else {
            false
        }
    }

    /// `$` without /m: the end, or a final newline
    fn end(&self) -> bool {
        self.p == self.s.len() || (self.p + 1 == self.s.len() && self.s[self.p] == b'\n')
    }
}

fn nonspace(c: u8) -> bool {
    !is_space(c)
}

fn digit(c: u8) -> bool {
    c.is_ascii_digit()
}

/// `/^(\S+)\s+\(\d+\-\d+\)\s+Length:\s\d+\sbp/`: a record's first line; returns `$1`.
pub(crate) fn ss_record(line: &[u8]) -> Option<&[u8]> {
    let mut m = M { s: line, p: 0 };
    let ok = m.run(nonspace);
    let id = &line[..m.p];
    (ok && m.run(is_space)
        && m.lit(b"(")
        && m.run(digit)
        && m.lit(b"-")
        && m.run(digit)
        && m.lit(b")")
        && m.run(is_space)
        && m.lit(b"Length:")
        && m.one(is_space)
        && m.run(digit)
        && m.one(is_space)
        && m.lit(b"bp"))
    .then_some(id)
}

/// `/^Type:\s(\S+)\s+Anticodon:\s(\S+)\sat\s.+\s\(.+\)\s+Score:\s\S+/`: returns `$1` and `$2`.
pub(crate) fn ss_type(line: &[u8]) -> Option<(&[u8], &[u8])> {
    let mut m = M { s: line, p: 0 };
    if !(m.lit(b"Type:") && m.one(is_space)) {
        return None;
    }
    let a = m.p;
    if !m.run(nonspace) {
        return None;
    }
    let iso = &line[a..m.p];
    if !(m.run(is_space) && m.lit(b"Anticodon:") && m.one(is_space)) {
        return None;
    }
    let b = m.p;
    if !m.run(nonspace) {
        return None;
    }
    let ac = &line[b..m.p];
    if !(m.one(is_space) && m.lit(b"at") && m.one(is_space)) {
        return None;
    }
    // `.+\s\(.+\)\s+Score:\s\S+` somewhere in the rest of the line (`.` is not a newline, and
    // the line's only newline is its last byte, so the match lies before it)
    let r = &line[m.p..];
    let r = &r[..r.iter().position(|&c| c == b'\n').unwrap_or(r.len())];
    for c in 0..r.len() {
        if !(r[c..].starts_with(b"Score:")
            && c + 7 < r.len()
            && is_space(r[c + 6])
            && !is_space(r[c + 7]))
        {
            continue;
        }
        // `\s+` runs back from c to a ')' at b
        let mut w = c;
        while w > 0 && is_space(r[w - 1]) {
            w -= 1;
        }
        if w == c || w == 0 || r[w - 1] != b')' {
            continue;
        }
        let b = w - 1;
        // `.+\s\(.+` before it: a space then '(' at a, with a >= 1 and a + 3 <= b
        if b >= 4 && (1..=b - 3).any(|a| is_space(r[a]) && r[a + 1] == b'(') {
            return Some((iso, ac));
        }
    }
    None
}

/// `HMM Sc=\S+\s+Sec struct Sc=\S+` from the cursor.
fn hmm_scores(m: &mut M) -> bool {
    m.lit(b"HMM Sc=")
        && m.run(nonspace)
        && m.run(is_space)
        && m.lit(b"Sec struct Sc=")
        && m.one(nonspace)
}

/// `/^HMM Sc=\S+\s+Sec struct Sc=\S+/`
pub(crate) fn ss_hmm(line: &[u8]) -> bool {
    hmm_scores(&mut M { s: line, p: 0 })
}

/// `/^Possible pseudogene:\s+HMM Sc=.../` or `/^Possible truncation, pseudogene:\s+HMM Sc=.../`
pub(crate) fn ss_pseudo(line: &[u8]) -> bool {
    [
        &b"Possible pseudogene:"[..],
        b"Possible truncation, pseudogene:",
    ]
    .iter()
    .any(|p| {
        let mut m = M { s: line, p: 0 };
        m.lit(p) && m.run(is_space) && hmm_scores(&mut m)
    })
}

/// `/^Possible intron: \d+-\d+ \(\d+-\d+\)/`
pub(crate) fn ss_intron(line: &[u8]) -> bool {
    let mut m = M { s: line, p: 0 };
    m.lit(b"Possible intron: ")
        && m.run(digit)
        && m.lit(b"-")
        && m.run(digit)
        && m.lit(b" (")
        && m.run(digit)
        && m.lit(b"-")
        && m.run(digit)
        && m.lit(b")")
}

/// `index($line, "     *    |    *    |    *    |") > -1`
pub(crate) fn ss_ruler(line: &[u8]) -> bool {
    find(line, b"     *    |    *    |    *    |").is_some()
}

/// `/^Seq:\s\S+$/` (with `tag` `Seq:`) or `/^Str:\s\S+$/`
pub(crate) fn ss_seq(line: &[u8], tag: &[u8]) -> bool {
    let mut m = M { s: line, p: 0 };
    m.lit(tag) && m.one(is_space) && m.run(nonspace) && m.end()
}

// ---------------------------------------------------------------------------------------------
// the scripts' tables

/// `%ac_list`: each isotype's anticodons in the summary's layout, `&nbsp` for a gap.
const AC_LIST: &[(&str, &[&str])] = &[
    ("Ala", &["AGC", "GGC", "CGC", "TGC"]),
    ("Gly", &["ACC", "GCC", "CCC", "TCC"]),
    ("Pro", &["AGG", "GGG", "CGG", "TGG"]),
    ("Thr", &["AGT", "GGT", "CGT", "TGT"]),
    ("Val", &["AAC", "GAC", "CAC", "TAC"]),
    (
        "Ser",
        &["AGA", "GGA", "CGA", "TGA", "ACT", "GCT", "&nbsp", "&nbsp"],
    ),
    (
        "Arg",
        &["ACG", "GCG", "CCG", "TCG", "&nbsp", "&nbsp", "CCT", "TCT"],
    ),
    (
        "Leu",
        &["AAG", "GAG", "CAG", "TAG", "&nbsp", "&nbsp", "CAA", "TAA"],
    ),
    ("Phe", &["AAA", "GAA", "&nbsp", "&nbsp"]),
    ("Asn", &["ATT", "GTT", "&nbsp", "&nbsp"]),
    ("Lys", &["&nbsp", "&nbsp", "CTT", "TTT"]),
    ("Asp", &["ATC", "GTC", "&nbsp", "&nbsp"]),
    ("Glu", &["&nbsp", "&nbsp", "CTC", "TTC"]),
    ("His", &["ATG", "GTG", "&nbsp", "&nbsp"]),
    ("Gln", &["&nbsp", "&nbsp", "CTG", "TTG"]),
    ("Tyr", &["ATA", "GTA", "&nbsp", "&nbsp"]),
    ("Sup", &["&nbsp", "&nbsp", "CTA", "TTA"]),
    ("Ile", &["AAT", "GAT", "&nbsp", "TAT"]),
    ("Met", &["&nbsp", "&nbsp", "CAT", "&nbsp"]),
    ("Cys", &["ACA", "GCA", "&nbsp", "&nbsp"]),
    ("Trp", &["&nbsp", "&nbsp", "CCA", "&nbsp"]),
    ("SeC", &["&nbsp", "&nbsp", "&nbsp", "TCA"]),
];

pub(crate) const NBSP: &str = "&nbsp";

pub(crate) fn ac_list(iso: &[u8]) -> &'static [&'static str] {
    AC_LIST
        .iter()
        .find(|(i, _)| i.as_bytes() == iso)
        .map_or(&[], |(_, l)| l)
}

/// `%aa_list`: the isotype of each of the 64 anticodons.
const AA_LIST: &[(&str, &str)] = &[
    ("AGC", "Ala"),
    ("GGC", "Ala"),
    ("CGC", "Ala"),
    ("TGC", "Ala"),
    ("ACC", "Gly"),
    ("GCC", "Gly"),
    ("CCC", "Gly"),
    ("TCC", "Gly"),
    ("AGG", "Pro"),
    ("GGG", "Pro"),
    ("CGG", "Pro"),
    ("TGG", "Pro"),
    ("AGT", "Thr"),
    ("GGT", "Thr"),
    ("CGT", "Thr"),
    ("TGT", "Thr"),
    ("AAC", "Val"),
    ("GAC", "Val"),
    ("CAC", "Val"),
    ("TAC", "Val"),
    ("AGA", "Ser"),
    ("GGA", "Ser"),
    ("CGA", "Ser"),
    ("TGA", "Ser"),
    ("ACT", "Ser"),
    ("GCT", "Ser"),
    ("ACG", "Arg"),
    ("GCG", "Arg"),
    ("CCG", "Arg"),
    ("TCG", "Arg"),
    ("CCT", "Arg"),
    ("TCT", "Arg"),
    ("AAG", "Leu"),
    ("GAG", "Leu"),
    ("CAG", "Leu"),
    ("TAG", "Leu"),
    ("CAA", "Leu"),
    ("TAA", "Leu"),
    ("AAA", "Phe"),
    ("GAA", "Phe"),
    ("ATT", "Asn"),
    ("GTT", "Asn"),
    ("CTT", "Lys"),
    ("TTT", "Lys"),
    ("ATC", "Asp"),
    ("GTC", "Asp"),
    ("CTC", "Glu"),
    ("TTC", "Glu"),
    ("ATG", "His"),
    ("GTG", "His"),
    ("CTG", "Gln"),
    ("TTG", "Gln"),
    ("ATA", "Tyr"),
    ("GTA", "Tyr"),
    ("CTA", "Sup"),
    ("TTA", "Sup"),
    ("AAT", "Ile"),
    ("GAT", "Ile"),
    ("TAT", "Ile"),
    ("CAT", "Met"),
    ("ACA", "Cys"),
    ("GCA", "Cys"),
    ("CCA", "Trp"),
    ("TCA", "SeC"),
];

pub(crate) fn aa(ac: &[u8]) -> Option<&'static str> {
    AA_LIST
        .iter()
        .find(|(a, _)| a.as_bytes() == ac)
        .map(|&(_, i)| i)
}

/// The anticodons of tRNA counts, starting from 0 for all 64 (`get_ac_count`).
pub(crate) type AcCount = HashMap<Vec<u8>, i64>;

pub(crate) fn zero_ac_count() -> AcCount {
    AA_LIST
        .iter()
        .map(|(a, _)| (a.as_bytes().to_vec(), 0))
        .collect()
}

pub(crate) fn ac_n(c: &AcCount, ac: &[u8]) -> i64 {
    c.get(ac).copied().unwrap_or(0)
}

/// The summary's "Isotype / Anticodon Counts After Filtering" table, for `isotypes` in order.
pub(crate) fn counts_table(isotypes: &[&str], ac_count: &AcCount) -> Vec<u8> {
    let mut iso_count: HashMap<&str, i64> = HashMap::new();
    for (ac, iso) in AA_LIST {
        *iso_count.entry(iso).or_insert(0) += ac_n(ac_count, ac.as_bytes());
    }
    let mut s = String::new();
    s.push_str("Isotype / Anticodon Counts After Filtering\n------------------------------------------------------\n\n");
    for aa in isotypes {
        let n = iso_count.get(aa).copied().unwrap_or(0);
        let name = match *aa {
            "SeC" => "SelCys",
            "Sup" => "Supres",
            a => a,
        };
        s.push_str(&format!("{name:<8}: {n}\t"));
        for ac in ac_list(aa.as_bytes()) {
            if *ac == NBSP {
                s.push_str("             ");
            } else {
                s.push_str(&format!("{ac:>5}: {:<6}", ac_n(ac_count, ac.as_bytes())));
            }
        }
        s.push('\n');
    }
    s.push('\n');
    s.into_bytes()
}

/// An option value that Perl holds as the text given (printed so) and compares as a number.
#[derive(Clone, Debug)]
pub(crate) struct Num {
    pub(crate) text: String,
    pub(crate) v: f64,
}

impl Num {
    pub(crate) fn new(given: Option<String>, default: &str) -> Num {
        let text = given.unwrap_or_else(|| default.to_string());
        let v = perl_num(text.as_bytes()).0;
        Num { text, v }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ss_record_lines() {
        assert_eq!(
            ss_record(b"chr1.trna1 (100-172)\tLength: 73 bp\n"),
            Some(&b"chr1.trna1"[..])
        );
        assert_eq!(
            ss_record(b"x.trna2 (9-1)  Length: 5 bp extra"),
            Some(&b"x.trna2"[..])
        );
        assert_eq!(ss_record(b"x (1-2) Length:  5 bp"), None);
        assert_eq!(ss_record(b" x (1-2) Length: 5 bp"), None);
        assert_eq!(ss_record(b"x (1-2)Length: 5 bp"), None);
        assert_eq!(ss_record(b"x (1-2) Length: 5bp"), None);
    }

    #[test]
    fn ss_type_lines() {
        let t = b"Type: Leu\tAnticodon: CAA at 35-37 (12654-12656)\tScore: 71.5\n";
        assert_eq!(ss_type(t), Some((&b"Leu"[..], &b"CAA"[..])));
        assert_eq!(
            ss_type(b"Type: Thr\tCodon: ACA at 34-36 (196-198)\tScore: 78.0\n"),
            None
        );
        assert_eq!(
            ss_type(b"Type: Thr\tAnticodon: TGT at 34-36 (196-198)\tScore:\n"),
            None
        );
        assert_eq!(
            ss_type(b"Type: Thr\tAnticodon: TGT at (1-2)\tScore: 7"),
            None
        );
        assert_eq!(
            ss_type(b"Type: Thr\tAnticodon: TGT at x (1-2)\tScore: 7"),
            Some((&b"Thr"[..], &b"TGT"[..]))
        );
        assert_eq!(
            ss_type(b"Type: Thr\tAnticodon: TGT at x ()\tScore: 7"),
            None
        );
        assert_eq!(
            ss_type(b"Type: Thr\tAnticodon: TGT at x (y) z)  Score: 7 (more)"),
            Some((&b"Thr"[..], &b"TGT"[..]))
        );
        assert_eq!(ss_type(b"Type: Thr Anticodon: TGT at x (y)Score: 7"), None);
    }

    #[test]
    fn ss_other_lines() {
        assert!(ss_hmm(b"HMM Sc=56.60\tSec struct Sc=25.90\n"));
        assert!(!ss_hmm(b"HMM Sc=56.60\tSec struct Sc=\n"));
        assert!(ss_pseudo(
            b"Possible pseudogene:  HMM Sc=48.90\tSec struct Sc=5.70\n"
        ));
        assert!(ss_pseudo(
            b"Possible truncation, pseudogene:  HMM Sc=1\tSec struct Sc=2\n"
        ));
        assert!(!ss_pseudo(
            b"Possible pseudogene:HMM Sc=1\tSec struct Sc=2\n"
        ));
        assert!(ss_intron(b"Possible intron: 38-57 (12656-12675)\n"));
        assert!(ss_seq(b"Seq: ACGT\n", b"Seq:"));
        assert!(ss_seq(b"Str: >>..<<", b"Str:"));
        assert!(!ss_seq(b"Seq: ACGT \n", b"Seq:"));
        assert!(!ss_seq(b"Seq: ACGT\n\n", b"Seq:"));
        assert!(ss_ruler(b"         *    |    *    |    *    |    * \n"));
    }

    #[test]
    fn rows_as_the_scripts_split_them() {
        let (line, cols) = split_row(b"Name  \ttRNA #\tBegin\t\n", false);
        assert_eq!(line, b"Name  \ttRNA#\tBegin\t");
        assert_eq!(
            cols,
            vec![
                b"Name".to_vec(),
                b"tRNA#".to_vec(),
                b"Begin".to_vec(),
                vec![]
            ]
        );
        let (line, _) = split_row(b"Sequence\tIntron Bounds\tIntron Bounds", true);
        assert_eq!(line, b"Sequence\tIntron\tBound\tIntron Bounds");
        assert!(split_row(b"\n", true).1.is_empty());
        assert_eq!(seqname_of(b"chr1.2.trna5"), b"chr1.2");
        assert_eq!(seqname_of(b"nodot"), b"nodo");
    }

    #[test]
    fn binary_search_as_arraytrna() {
        let v: Vec<&[u8]> = vec![b"a", b"b", b"b", b"c"];
        assert_eq!(bsearch_id(&v, |x| x, b"b"), Some(1));
        assert_eq!(bsearch_id(&v, |x| x, b"c"), Some(3));
        assert_eq!(bsearch_id(&v, |x| x, b"0"), None);
        let e: Vec<&[u8]> = vec![];
        assert_eq!(bsearch_id(&e, |x| x, b"a"), None);
    }
}
