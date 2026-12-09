//! `--tblout` and `--domtblout` as HMMER writes them (`p7_tophits_TabularTargets`,
//! `p7_tophits_TabularDomains`, `p7_tophits_TabularTail`), byte for byte: the same column
//! widths (from every hit in the list, reported or not), and C's `printf` rounding.
// the header lines pass their labels as arguments, as the C does
#![allow(clippy::write_literal)]

use std::io::{self, Write};

use crate::cfmt::{f, g};
use crate::evd::evalue;
use crate::pipeline::search::QueryResult;

/// `eslCONST_LOG2R` (1.44269504088896341, the same double).
const LOG2R: f64 = std::f64::consts::LOG2_E;

/// The query's name and accession, as the tables print them.
pub struct Query<'a> {
    pub name: &'a str,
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

/// `p7_tophits_TabularTargets` (hmmsearch): the per-sequence table of one query, with the
/// three header lines when `header` (the first query).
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

/// `p7_tophits_TabularDomains` (hmmsearch): the per-domain table of one query.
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

/// `p7_tophits_TabularTargets` for nhmmer (long targets): one line per reported hit, with
/// its model and sequence coordinates and strand, and the two header lines when `header`.
/// The widths come from every hit in the list, duplicates and unreported ones included.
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

/// `p7_tophits_TabularTail`. `options` is the command line as it should be recorded.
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

/// `p7_tophits_TabularTargets` for nhmmscan (long targets, scan mode): one line per
/// reported hit of a query sequence, the target being the model (its length in the `modlen`
/// column), and the two header lines when `header` (the first query sequence). The widths
/// come from every hit in the list, duplicates and unreported ones included.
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

/// `p7_tophits_TabularTail` for the scan programs, hmmscan and nhmmscan
/// (`# Pipeline mode:   SCAN`): the query file is the sequence file and the target file the
/// model database, as HMMER records them. hmmscan's tables are [`targets`] and [`domains`] of
/// hits whose targets are models (`Hit::l` the model's length, `Hit::m` the sequence's: see
/// `pipeline::scan`); nhmmscan's is [`targets_scan`].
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
