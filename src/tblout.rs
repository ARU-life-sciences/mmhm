//! `--tblout` and `--domtblout` as HMMER writes them (`p7_tophits_TabularTargets`,
//! `p7_tophits_TabularDomains`, `p7_tophits_TabularTail`), byte for byte: the same column
//! widths (from every hit in the list, reported or not), and C's `printf` rounding.
//!
//! | Program | Per-target table | Per-domain table | Trailer |
//! |---|---|---|---|
//! | hmmsearch | [`targets`] | [`domains`] | [`tail`] |
//! | hmmscan | [`targets`] | [`domains`] | [`tail_scan`] |
//! | nhmmer | [`targets_long`] | none | [`tail`] |
//! | nhmmscan | [`targets_scan`] | none | [`tail_scan`] |
//!
//! Each table function writes one query's lines, with the column headers when `header` is
//! true (for the first query); the trailer comes once, after the last query. Only reported
//! hits, and reported domains of reported hits, are written.
//!
//! # Examples
//!
//! hmmsearch's tables for HMMER's tutorial model fn3 against 7LESS_DROME, the same as HMMER
//! 3.4's:
//!
//! ```
//! use mmhm::HmmReader;
//! use mmhm::pipeline::Options;
//! use mmhm::pipeline::search::search;
//! use mmhm::seqfile::read_fasta;
//! use mmhm::tblout::{self, Query};
//!
//! # let (hmm_path, seq_path) = ("tests/data/models/fn3.hmm", "tests/data/seqs/7LESS_DROME.fa");
//! let hmm = HmmReader::open(hmm_path)?.read()?.expect("one model");
//! let seqs = read_fasta(seq_path, hmm.alphabet)?;
//! let res = search(&hmm, &seqs, &Options::default())?;
//!
//! let q = Query { name: &hmm.name, acc: hmm.acc.as_deref() };
//! let (mut tbl, mut domtbl) = (Vec::new(), Vec::new());
//! tblout::targets(&mut tbl, &q, &res, true)?;
//! tblout::domains(&mut domtbl, &q, &res, true)?;
//! tblout::tail(&mut tbl, "hmmsearch", hmm_path, seq_path, "-", "-", "-")?;
//!
//! // HMMER's tables, up to the trailer (whose options, folder and date vary)
//! # let golden = |ext| std::fs::read_to_string(format!("tests/data/golden/p02_fn3_7less.{ext}"));
//! let (want, want_dom) = (golden("tbl")?, golden("domtbl")?);
//! let upto_tail =
//!     |s: &str| s.lines().take_while(|l| *l != "#").map(String::from).collect::<Vec<_>>();
//! assert_eq!(upto_tail(&String::from_utf8_lossy(&tbl)), upto_tail(&want));
//! assert_eq!(upto_tail(&String::from_utf8_lossy(&domtbl)), upto_tail(&want_dom));
//! assert_eq!(upto_tail(&want_dom).len(), 3 + 9); // 9 fn3 domains reported
//! # Ok::<(), mmhm::Error>(())
//! ```
// the header lines pass their labels as arguments, as the C does
#![allow(clippy::write_literal)]

use std::io::{self, Write};

use crate::cfmt::{f, g};
use crate::evd::evalue;
use crate::pipeline::search::QueryResult;

/// `eslCONST_LOG2R` (1.44269504088896341, the same double).
const LOG2R: f64 = std::f64::consts::LOG2_E;

/// The query's name and accession, as the tables print them: the model's for hmmsearch and
/// nhmmer, the sequence's for hmmscan and nhmmscan (with no accession).
pub struct Query<'a> {
    /// The query's name.
    pub name: &'a str,
    /// The query's accession; `None` or empty prints as `-`.
    pub acc: Option<&'a str>,
}

/// `%-*s`
fn l(s: &str, w: usize) -> String {
    format!("{s:<w$}")
}

/// `%*s`
fn r(s: &str, w: usize) -> String {
    format!("{s:>w$}")
}

struct Widths {
    qname: usize,
    tname: usize,
    qacc: usize,
    tacc: usize,
}

fn widths(q: &Query, res: &QueryResult) -> Widths {
    let hits = &res.hits.hits;
    let tname = hits.iter().map(|h| h.name.len()).max().unwrap_or(0);
    let tacc = hits
        .iter()
        .filter_map(|h| h.acc.as_ref())
        .map(|a| a.len())
        .max()
        .unwrap_or(0);
    Widths {
        qname: q.name.len().max(20),
        tname: tname.max(20),
        qacc: q.acc.map_or(10, |a| a.len().max(10)),
        tacc: tacc.max(10),
    }
}

fn qacc<'a>(q: &Query<'a>) -> &'a str {
    match q.acc {
        Some(a) if !a.is_empty() => a,
        _ => "-",
    }
}

/// Writes one query's per-target table (`p7_tophits_TabularTargets`, `--tblout`) for
/// hmmsearch or hmmscan: one line per reported hit, with the three header lines when `header`
/// (the first query).
///
/// The E-values are over `res.z`; the "best 1 domain" columns are the hit's `best_domain`.
///
/// # Errors
///
/// Any error from writing to `o`.
///
/// # Panics
///
/// If a reported hit has no domains, which no search produces.
pub fn targets(o: &mut impl Write, q: &Query, res: &QueryResult, header: bool) -> io::Result<()> {
    let w = widths(q, res);
    if header {
        let pad = w.tname + w.qname + w.tacc + w.qacc + 2;
        writeln!(
            o,
            "#{} {} {} {}",
            r("", pad),
            r("--- full sequence ----", 22),
            r("--- best 1 domain ----", 22),
            r("--- domain number estimation ----", 33)
        )?;
        writeln!(
            o,
            "#{} {} {} {} {:>9} {:>6} {:>5} {:>9} {:>6} {:>5} {:>5} {:>3} {:>3} {:>3} {:>3} {:>3} {:>3} {:>3} {}",
            l(" target name", w.tname - 1),
            l("accession", w.tacc),
            l("query name", w.qname),
            l("accession", w.qacc),
            "  E-value",
            " score",
            " bias",
            "  E-value",
            " score",
            " bias",
            "exp",
            "reg",
            "clu",
            " ov",
            "env",
            "dom",
            "rep",
            "inc",
            "description of target"
        )?;
        writeln!(
            o,
            "#{} {} {} {} {:>9} {:>6} {:>5} {:>9} {:>6} {:>5} {:>5} {:>3} {:>3} {:>3} {:>3} {:>3} {:>3} {:>3} {}",
            r("-------------------", w.tname - 1),
            r("----------", w.tacc),
            r("--------------------", w.qname),
            r("----------", w.qacc),
            "---------",
            "------",
            "-----",
            "---------",
            "------",
            "-----",
            "---",
            "---",
            "---",
            "---",
            "---",
            "---",
            "---",
            "---",
            "---------------------"
        )?;
    }
    for h in res.hits.hits.iter().filter(|h| h.reported) {
        let d = &h.dcl[h.best_domain];
        writeln!(
            o,
            "{} {} {} {} {} {} {} {} {} {} {} {:>3} {:>3} {:>3} {:>3} {:>3} {:>3} {:>3} {}",
            l(&h.name, w.tname),
            l(h.acc.as_deref().unwrap_or("-"), w.tacc),
            l(q.name, w.qname),
            l(qacc(q), w.qacc),
            g(evalue(h.lnp, res.z), 9, 2),
            f(h.score as f64, 6, 1),
            f((h.pre_score - h.score) as f64, 5, 1),
            g(evalue(d.lnp, res.z), 9, 2),
            f(d.bitscore as f64, 6, 1),
            f(d.dombias as f64 * LOG2R, 5, 1),
            f(h.nexpected as f64, 5, 1),
            h.nregions,
            h.nclustered,
            h.noverlaps,
            h.nenvelopes,
            h.dcl.len(),
            h.nreported,
            h.nincluded,
            h.desc.as_deref().unwrap_or("-")
        )?;
    }
    Ok(())
}

/// Writes one query's per-domain table (`p7_tophits_TabularDomains`, `--domtblout`) for
/// hmmsearch or hmmscan: one line per reported domain of each reported hit, with the three
/// header lines when `header` (the first query).
///
/// The conditional E-value (`c-Evalue`) is over `res.dom_z` and the independent one
/// (`i-Evalue`) over `res.z`; `acc` is the domain's `oasc` per envelope residue.
///
/// # Errors
///
/// Any error from writing to `o`.
pub fn domains(o: &mut impl Write, q: &Query, res: &QueryResult, header: bool) -> io::Result<()> {
    let w = widths(q, res);
    if header {
        let pad = w.tname + w.qname - 1 + 15 + w.tacc + w.qacc;
        writeln!(
            o,
            "#{} {} {} {} {} {}",
            r("", pad),
            r("--- full sequence ---", 22),
            r("-------------- this domain -------------", 40),
            r("hmm coord", 11),
            r("ali coord", 11),
            r("env coord", 11)
        )?;
        writeln!(
            o,
            "#{} {} {:>5} {} {} {:>5} {:>9} {:>6} {:>5} {:>3} {:>3} {:>9} {:>9} {:>6} {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {:>4} {}",
            l(" target name", w.tname - 1),
            l("accession", w.tacc),
            "tlen",
            l("query name", w.qname),
            l("accession", w.qacc),
            "qlen",
            "E-value",
            "score",
            "bias",
            "#",
            "of",
            "c-Evalue",
            "i-Evalue",
            "score",
            "bias",
            "from",
            "to",
            "from",
            "to",
            "from",
            "to",
            "acc",
            "description of target"
        )?;
        writeln!(
            o,
            "#{} {} {:>5} {} {} {:>5} {:>9} {:>6} {:>5} {:>3} {:>3} {:>9} {:>9} {:>6} {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {:>4} {}",
            r("-------------------", w.tname - 1),
            r("----------", w.tacc),
            "-----",
            r("--------------------", w.qname),
            r("----------", w.qacc),
            "-----",
            "---------",
            "------",
            "-----",
            "---",
            "---",
            "---------",
            "---------",
            "------",
            "-----",
            "-----",
            "-----",
            "-----",
            "-----",
            "-----",
            "-----",
            "----",
            "---------------------"
        )?;
    }
    for h in res.hits.hits.iter().filter(|h| h.reported) {
        let mut nd = 0;
        for d in h.dcl.iter().filter(|d| d.is_reported) {
            nd += 1;
            let span = (d.jenv as i64 - d.ienv as i64) as f32;
            writeln!(
                o,
                "{} {} {:>5} {} {} {:>5} {} {} {} {:>3} {:>3} {} {} {} {} {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {} {}",
                l(&h.name, w.tname),
                l(h.acc.as_deref().unwrap_or("-"), w.tacc),
                h.l,
                l(q.name, w.qname),
                l(qacc(q), w.qacc),
                h.m,
                g(evalue(h.lnp, res.z), 9, 2),
                f(h.score as f64, 6, 1),
                f((h.pre_score - h.score) as f64, 5, 1),
                nd,
                h.nreported,
                g(evalue(d.lnp, res.dom_z), 9, 2),
                g(evalue(d.lnp, res.z), 9, 2),
                f(d.bitscore as f64, 6, 1),
                f(d.dombias as f64 * LOG2R, 5, 1),
                d.hmmfrom,
                d.hmmto,
                d.iali,
                d.jali,
                d.ienv,
                d.jenv,
                f(d.oasc as f64 / (1.0 + (span as f64).abs()), 4, 2),
                h.desc.as_deref().unwrap_or("-")
            )?;
        }
    }
    Ok(())
}

/// Writes one query's table for nhmmer (`p7_tophits_TabularTargets` with long targets,
/// `--tblout`): one line per reported hit, with its model and sequence coordinates and strand,
/// and the two header lines when `header` (the first query).
///
/// The widths come from every hit in the list, duplicates and unreported ones included. A hit
/// on the reverse strand has strand `-` and its `alifrom` and `envfrom` greater than its
/// `ali to` and `env to`. E-values are `exp(lnp)`, the search space being in already.
///
/// # Errors
///
/// Any error from writing to `o`.
///
/// # Panics
///
/// If a hit has no domains, which no search produces.
pub fn targets_long(
    o: &mut impl Write,
    q: &Query,
    res: &crate::pipeline::longtarget::LongResult,
    header: bool,
) -> io::Result<()> {
    let hits = &res.hits;
    let tname = hits.iter().map(|h| h.name.len()).max().unwrap_or(0);
    let tacc = hits.iter().filter_map(|h| h.acc.as_ref()).map(|a| a.len());
    let posw = hits
        .iter()
        .filter(|h| h.dcl[0].iali > 0)
        .flat_map(|h| [h.dcl[0].iali, h.dcl[0].jali])
        .map(|x| x.to_string().len())
        .max()
        .unwrap_or(0)
        .max(7);
    let w = Widths {
        qname: q.name.len().max(20),
        tname: tname.max(20),
        qacc: q.acc.map_or(10, |a| a.len().max(10)),
        tacc: tacc.max().unwrap_or(0).max(10),
    };
    if header {
        writeln!(
            o,
            "#{} {} {} {} {} {} {} {} {} {} {} {:>6} {:>9} {:>6} {:>5}  {}",
            l(" target name", w.tname - 1),
            l("accession", w.tacc),
            l("query name", w.qname),
            l("accession", w.qacc),
            "hmmfrom",
            "hmm to",
            r("alifrom", posw),
            r("ali to", posw),
            r("envfrom", posw),
            r("env to", posw),
            r("sq len", posw),
            "strand",
            "  E-value",
            " score",
            " bias",
            "description of target"
        )?;
        writeln!(
            o,
            "#{} {} {} {} {} {} {} {} {} {} {} {:>6} {:>9} {:>6} {:>5} {}",
            r("-------------------", w.tname - 1),
            r("----------", w.tacc),
            r("--------------------", w.qname),
            r("----------", w.qacc),
            "-------",
            "-------",
            r("-------", posw),
            r("-------", posw),
            r("-------", posw),
            r("-------", posw),
            r("-------", posw),
            "------",
            "---------",
            "------",
            "-----",
            "---------------------"
        )?;
    }
    for h in hits.iter().filter(|h| h.reported) {
        let d = &h.dcl[h.best_domain];
        writeln!(
            o,
            "{} {} {} {} {:>7} {:>7} {} {} {} {} {} {:>6} {} {} {}  {}",
            l(&h.name, w.tname),
            l(h.acc.as_deref().unwrap_or("-"), w.tacc),
            l(q.name, w.qname),
            l(qacc(q), w.qacc),
            d.hmmfrom,
            d.hmmto,
            r(&d.iali.to_string(), posw),
            r(&d.jali.to_string(), posw),
            r(&d.ienv.to_string(), posw),
            r(&d.jenv.to_string(), posw),
            r(&h.l.to_string(), posw),
            if d.iali < d.jali { "   +  " } else { "   -  " },
            g(evalue(h.lnp, 1.0), 9, 2),
            f(h.score as f64, 6, 1),
            f(d.dombias as f64 * LOG2R, 5, 1),
            h.desc.as_deref().unwrap_or("-")
        )?;
    }
    Ok(())
}

/// Writes the trailer HMMER ends a search's table file with (`p7_tophits_TabularTail`,
/// `# Pipeline mode:   SEARCH`), for hmmsearch and nhmmer.
///
/// `program`, the query file `qfile`, the target file `tfile`, the command line as it should be
/// recorded (`options`), the current folder `cwd` and the date `date` are written as given; the
/// version line is HMMER's, `3.4 (Aug 2023)`.
///
/// # Errors
///
/// Any error from writing to `o`.
pub fn tail(
    o: &mut impl Write,
    program: &str,
    qfile: &str,
    tfile: &str,
    options: &str,
    cwd: &str,
    date: &str,
) -> io::Result<()> {
    writeln!(o, "#")?;
    writeln!(o, "# Program:         {program}")?;
    writeln!(o, "# Version:         3.4 (Aug 2023)")?;
    writeln!(o, "# Pipeline mode:   SEARCH")?;
    writeln!(o, "# Query file:      {qfile}")?;
    writeln!(o, "# Target file:     {tfile}")?;
    writeln!(o, "# Option settings: {options}")?;
    writeln!(o, "# Current dir:     {cwd}")?;
    writeln!(o, "# Date:            {date}")?;
    writeln!(o, "# [ok]")
}

/// Writes one query sequence's table for nhmmscan (`p7_tophits_TabularTargets` with long
/// targets, in scan mode): one line per reported hit, the target being the model (its length in
/// the `modlen` column), and the two header lines when `header` (the first query sequence).
///
/// The widths come from every hit in the list, duplicates and unreported ones included.
///
/// # Errors
///
/// Any error from writing to `o`.
///
/// # Panics
///
/// If a hit has no domains, which no search produces.
pub fn targets_scan(
    o: &mut impl Write,
    q: &Query,
    res: &crate::pipeline::nhmmscan::ScanResult,
    header: bool,
) -> io::Result<()> {
    long_table(o, q, &res.hits, header, "modlen")
}

/// The long-target table (`p7_tophits_TabularTargets` with `pli->long_targets`); `lencol` is
/// the length column's label ("sq len", or "modlen" in scan mode), whose values are `h.l`.
fn long_table(
    o: &mut impl Write,
    q: &Query,
    hits: &[crate::tophits::Hit],
    header: bool,
    lencol: &str,
) -> io::Result<()> {
    let tname = hits.iter().map(|h| h.name.len()).max().unwrap_or(0);
    let tacc = hits.iter().filter_map(|h| h.acc.as_ref()).map(|a| a.len());
    let posw = hits
        .iter()
        .filter(|h| h.dcl[0].iali > 0)
        .flat_map(|h| [h.dcl[0].iali, h.dcl[0].jali])
        .map(|x| x.to_string().len())
        .max()
        .unwrap_or(0)
        .max(7);
    let w = Widths {
        qname: q.name.len().max(20),
        tname: tname.max(20),
        qacc: q.acc.map_or(10, |a| a.len().max(10)),
        tacc: tacc.max().unwrap_or(0).max(10),
    };
    if header {
        writeln!(
            o,
            "#{} {} {} {} {} {} {} {} {} {} {} {:>6} {:>9} {:>6} {:>5}  {}",
            l(" target name", w.tname - 1),
            l("accession", w.tacc),
            l("query name", w.qname),
            l("accession", w.qacc),
            "hmmfrom",
            "hmm to",
            r("alifrom", posw),
            r("ali to", posw),
            r("envfrom", posw),
            r("env to", posw),
            r(lencol, posw),
            "strand",
            "  E-value",
            " score",
            " bias",
            "description of target"
        )?;
        writeln!(
            o,
            "#{} {} {} {} {} {} {} {} {} {} {} {:>6} {:>9} {:>6} {:>5} {}",
            r("-------------------", w.tname - 1),
            r("----------", w.tacc),
            r("--------------------", w.qname),
            r("----------", w.qacc),
            "-------",
            "-------",
            r("-------", posw),
            r("-------", posw),
            r("-------", posw),
            r("-------", posw),
            r("-------", posw),
            "------",
            "---------",
            "------",
            "-----",
            "---------------------"
        )?;
    }
    for h in hits.iter().filter(|h| h.reported) {
        let d = &h.dcl[h.best_domain];
        writeln!(
            o,
            "{} {} {} {} {:>7} {:>7} {} {} {} {} {} {:>6} {} {} {}  {}",
            l(&h.name, w.tname),
            l(h.acc.as_deref().unwrap_or("-"), w.tacc),
            l(q.name, w.qname),
            l(qacc(q), w.qacc),
            d.hmmfrom,
            d.hmmto,
            r(&d.iali.to_string(), posw),
            r(&d.jali.to_string(), posw),
            r(&d.ienv.to_string(), posw),
            r(&d.jenv.to_string(), posw),
            r(&h.l.to_string(), posw),
            if d.iali < d.jali { "   +  " } else { "   -  " },
            g(evalue(h.lnp, 1.0), 9, 2),
            f(h.score as f64, 6, 1),
            f(d.dombias as f64 * LOG2R, 5, 1),
            h.desc.as_deref().unwrap_or("-")
        )?;
    }
    Ok(())
}

/// Writes the trailer for the scan programs, hmmscan and nhmmscan (`p7_tophits_TabularTail`,
/// `# Pipeline mode:   SCAN`).
///
/// The query file is the sequence file and the target file the model database, as HMMER
/// records them; the other arguments are as [`tail`]'s. hmmscan's tables are [`targets`] and
/// [`domains`] of hits whose targets are models (`Hit::l` the model's length, `Hit::m` the
/// sequence's); nhmmscan's is [`targets_scan`].
///
/// # Errors
///
/// Any error from writing to `o`.
pub fn tail_scan(
    o: &mut impl Write,
    program: &str,
    qfile: &str,
    tfile: &str,
    options: &str,
    cwd: &str,
    date: &str,
) -> io::Result<()> {
    writeln!(o, "#")?;
    writeln!(o, "# Program:         {program}")?;
    writeln!(o, "# Version:         3.4 (Aug 2023)")?;
    writeln!(o, "# Pipeline mode:   SCAN")?;
    writeln!(o, "# Query file:      {qfile}")?;
    writeln!(o, "# Target file:     {tfile}")?;
    writeln!(o, "# Option settings: {options}")?;
    writeln!(o, "# Current dir:     {cwd}")?;
    writeln!(o, "# Date:            {date}")?;
    writeln!(o, "# [ok]")
}

#[cfg(test)]
mod tests {
    #[test]
    fn easel_constants() {
        assert_eq!(
            "0.69314718055994529".parse::<f64>().unwrap(),
            std::f64::consts::LN_2
        );
        assert_eq!("1.44269504088896341".parse::<f64>().unwrap(), super::LOG2R);
    }
}
