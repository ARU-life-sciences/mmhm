//! cmsearch's `--tblout` (`cm_tophits_TabularTargets1()`, `cm_tophits_TabularTail()`), byte for
//! byte: the column widths come from every hit of the model, duplicates and unreported hits
//! included, and the numbers are printed with C's `printf` rounding.
//!
//! A table is [`targets`] for each model searched (the header lines with the first), then
//! [`tail`] once. cmscan's tables are in [`crate::cm::cmscan`].

// the header lines pass their labels as arguments, as the C does
#![allow(clippy::write_literal)]

use std::io::{self, Write};

use super::search::CmResult;
use crate::cfmt::{f, g};
use crate::seqfile::Seq;

/// `%-*s`
fn l(s: &str, w: usize) -> String {
    format!("{s:<w$}")
}

/// `%*s`
fn r(s: &str, w: usize) -> String {
    format!("{s:>w$}")
}

/// Writes one model's reported hits as cmsearch's `--tblout` lines
/// (`cm_tophits_TabularTargets1()`), in E-value order, with the two header lines first when
/// `header` (the first model).
///
/// `qname` and `qacc` are the model's name and accession; `res` is its search of `seqs`
/// ([`crate::cm::search::cmsearch`]), or of [`crate::cm::search::Streamed::seqs`] for a
/// streamed search. The columns: target name, accession (`-`), model name and accession,
/// `mdl` (`cm` or `hmm`), model from and to, sequence from and to, strand, truncation, pass,
/// G+C fraction, bias, score, E-value, inclusion (`!` or `?`) and the target's description.
///
/// # Errors
///
/// The first error from writing to `o`.
///
/// # Panics
///
/// If a hit's sequence index is not in `seqs`, or `res.ali` is shorter than `res.hits`.
///
/// # Examples
///
/// The first line of the table as Infernal 1.1.5 writes it for `cmsearch -g -E 1000`:
///
/// ```
/// use mmhm::Alphabet;
/// use mmhm::cm::search::{SearchOpts, Strategy, cmsearch};
/// use mmhm::cm::{Mode, config::configure, read_cms, tblout};
/// use mmhm::seqfile::read_fasta;
///
/// # fn main() -> mmhm::Result<()> {
/// # let (cm_path, fa_path) = ("tests/data/cm/tRNA5.c.cm", "tests/data/cm/targets.fa");
/// let cm = read_cms(cm_path)?.remove(0);
/// let opts = SearchOpts {
///     strategy: Strategy::Default,
///     mode: Mode::Glocal,
///     trunc: true,
///     e: 1000.0,
///     ..SearchOpts::default()
/// };
/// let c = configure(&cm, opts.mode, None)?;
/// let seqs = read_fasta(fa_path, Alphabet::Rna)?;
/// let res = cmsearch(&cm, &c, &seqs, &opts)?;
/// let mut out = Vec::new();
/// tblout::targets(&mut out, &cm.name, cm.acc.as_deref(), &res, &seqs, true)?;
/// let text = String::from_utf8(out).expect("UTF-8");
/// let mut lines = text.lines();
/// assert!(lines.next().expect("header").starts_with("#target name"));
/// let first = lines.nth(1).expect("a hit");
/// assert_eq!(
///     first,
///     "trna_flank           -         tRNA5                -          cm        1       72      \
///      301      373      +    no    1 0.53   0.0   81.3   4.1e-16 !   a tRNA between random \
///      flanks"
/// );
/// # Ok(())
/// # }
/// ```
pub fn targets(
    o: &mut impl Write,
    qname: &str,
    qacc: Option<&str>,
    res: &CmResult,
    seqs: &[Seq],
    header: bool,
) -> io::Result<()> {
    let hits = &res.hits;
    let tnamew = hits
        .iter()
        .map(|h| seqs[h.seq].name.len())
        .max()
        .unwrap_or(0)
        .max(20);
    let qnamew = qname.len().max(20);
    let qaccw = qacc.map_or(9, |a| a.len().max(9));
    // FASTA targets have no accessions
    let taccw = 9;
    let digits = |x: i64| x.to_string().len();
    let posw = hits
        .iter()
        .map(|h| digits(h.start).max(digits(h.stop)))
        .max()
        .unwrap_or(0)
        .max(8);
    if header {
        writeln!(
            o,
            "#{} {} {} {} {:>3} {:>8} {:>8} {} {} {:>6} {:>5} {:>4} {:>4} {:>5} {:>6} {:>9} {:>3} {}",
            l("target name", tnamew - 1),
            l("accession", taccw),
            l("query name", qnamew),
            l("accession", qaccw),
            "mdl",
            "mdl from",
            "mdl to",
            r("seq from", posw),
            r("seq to", posw),
            "strand",
            "trunc",
            "pass",
            "gc",
            "bias",
            "score",
            "E-value",
            "inc",
            "description of target"
        )?;
        writeln!(
            o,
            "#{} {} {} {} {:<3} {:<7} {:<7} {} {} {:>6} {:>5} {:>4} {:>4} {:>5} {:>6} {:>9} {:>3} {}",
            "-".repeat(tnamew - 1),
            "-".repeat(taccw),
            "-".repeat(qnamew),
            "-".repeat(qaccw),
            "---",
            "--------",
            "--------",
            "-".repeat(posw),
            "-".repeat(posw),
            "------",
            "-----",
            "----",
            "----",
            "-----",
            "------",
            "---------",
            "---",
            "---------------------"
        )?;
    }
    let qacc = match qacc {
        Some(a) if !a.is_empty() => a,
        _ => "-",
    };
    for &i in &res.order {
        let h = &hits[i];
        if !h.reported {
            continue;
        }
        let sq = &seqs[h.seq];
        writeln!(
            o,
            "{} {} {} {} {:>3} {:>8} {:>8} {} {} {:>6} {:>5} {:>4} {} {} {} {} {:<3} {}",
            l(&sq.name, tnamew),
            l("-", taccw),
            l(qname, qnamew),
            l(qacc, qaccw),
            h.mdl(),
            h.cfrom,
            h.cto,
            r(&h.start.to_string(), posw),
            r(&h.stop.to_string(), posw),
            if h.in_rc { "-" } else { "+" },
            // cm_alidisplay_TruncString(), and the pass that found the hit
            res.ali[i].as_ref().map_or("no", |a| a.trunc_str()),
            h.pass,
            f(h.gc as f64, 4, 2),
            f(h.bias as f64, 5, 1),
            f(h.score as f64, 6, 1),
            g(h.evalue, 9, 2),
            if h.included { "!" } else { "?" },
            if sq.desc.is_empty() { "-" } else { &sq.desc }
        )?;
    }
    Ok(())
}

/// Writes the end of cmsearch's `--tblout` (`cm_tophits_TabularTail()`): the program, version
/// and pipeline mode, the query and target files, the options, the working directory and the
/// date, then `# [ok]`.
///
/// `qfile` is the model file and `tfile` the target sequence file, as given. `options` is the
/// command line as it should be recorded (Infernal joins the arguments with spaces and adds a
/// trailing space); `date` is the time in `ctime()` form, such as
/// `Mon Dec 30 12:00:00 2026`. The version written is Infernal's, 1.1.5.
///
/// # Errors
///
/// The first error from writing to `o`.
///
/// # Examples
///
/// ```
/// use mmhm::cm::tblout;
///
/// let mut out = Vec::new();
/// let date = "Mon Dec 30 12:00:00 2026";
/// tblout::tail(&mut out, "t.cm", "t.fa", "cmsearch t.cm t.fa ", "/tmp", date).unwrap();
/// let text = String::from_utf8(out).unwrap();
/// assert!(text.starts_with("#\n# Program:         cmsearch\n"));
/// assert!(text.ends_with("# [ok]\n"));
/// ```
pub fn tail(
    o: &mut impl Write,
    qfile: &str,
    tfile: &str,
    options: &str,
    cwd: &str,
    date: &str,
) -> io::Result<()> {
    writeln!(o, "#")?;
    writeln!(o, "# Program:         cmsearch")?;
    writeln!(o, "# Version:         1.1.5 (Sep 2023)")?;
    writeln!(o, "# Pipeline mode:   SEARCH")?;
    writeln!(o, "# Query file:      {qfile}")?;
    writeln!(o, "# Target file:     {tfile}")?;
    writeln!(o, "# Option settings: {options}")?;
    writeln!(o, "# Current dir:     {cwd}")?;
    writeln!(o, "# Date:            {date}")?;
    writeln!(o, "# [ok]")
}
