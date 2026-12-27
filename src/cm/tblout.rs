//! cmsearch's `--tblout` (`cm_tophits_TabularTargets1()`, `cm_tophits_TabularTail()`), byte for
//! byte: the column widths come from every hit of the model, duplicates and unreported hits
//! included, and the numbers are printed with C's `printf` rounding.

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

/// One model's hits (`cm_tophits_TabularTargets1()`), with the two header lines when `header`
/// (the first model). `qacc` is the model's accession, if it has one.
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

/// `cm_tophits_TabularTail()`. `options` is the command line as it should be recorded.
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
