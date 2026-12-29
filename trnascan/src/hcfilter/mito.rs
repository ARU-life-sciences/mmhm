//! MitoHighConfidenceFilter v1.0: possible mitochondrial tRNA pseudogenes in tRNAscan-SE output.
//!
//! Groups the tRNAs by isotype (Leu and Ser by anticodon too, as the mitochondrial models are),
//! and where a model has more than one hit tags all but the best: "pseudo" below the score cutoff
//! (`-c`, 30), "extra gene" above it. tRNAs of no model (Undet, SeC, Sup, other Leu and Ser
//! anticodons) are tagged the same way.

use std::collections::HashMap;
use std::io::{self, Write};

use super::euk::write_row;
use super::perl::{self, ENOTTY, Kind, Spec, perl_num, read_line};
use super::{
    AcCount, Ctx, Header, K, Num, Run, bsearch_id, close, counts_table, die, int_valued,
    is_header_row, progress, put, split_row, ss_record, ss_ruler, ss_seq, ss_type, zero_ac_count,
};

const SPECS: &[Spec] = &[
    Spec {
        names: &["result", "i"],
        kind: Kind::Str,
    },
    Spec {
        names: &["ss", "s"],
        kind: Kind::Str,
    },
    Spec {
        names: &["output", "o"],
        kind: Kind::Str,
    },
    Spec {
        names: &["prefix", "p"],
        kind: Kind::Str,
    },
    Spec {
        names: &["remove", "r"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["score", "c"],
        kind: Kind::Float,
    },
    Spec {
        names: &["help", "h"],
        kind: Kind::Flag,
    },
];

const USAGE: &str = "Usage: MitoHighConfidenceFilter [options]\n\
Options\n\
--result -i <file>         tRNAscan-SE output file used as input\n\
--ss -s <file>             tRNAscan-SE secondary structure file used as input\n\
--output -o <file path>    Directory where output files will be written\n\
--prefix -p <name>         Prefix for output file name\n\
--remove -r                Remove filtered tRNA hits (default: filtered tRNA hits are only tagged)\n\
--score -c <num>           Score cutoff for pseudogenes (default = 30)\n\
--help -h                  Print this help\n\n";

/// `@isotypes`, the summary's rows (no SeC).
const ISOTYPES: &[&str] = &[
    "Ala", "Gly", "Pro", "Thr", "Val", "Ser", "Arg", "Leu", "Phe", "Asn", "Lys", "Asp", "Glu",
    "His", "Gln", "Ile", "Met", "Tyr", "Sup", "Cys", "Trp",
];

/// `@models`: the mitochondrial isotype models.
const MODELS: &[&str] = &[
    "Ala", "Gly", "Pro", "Thr", "Val", "SerGCT", "SerTGA", "Arg", "LeuTAA", "LeuTAG", "Phe", "Asn",
    "Lys", "Asp", "Glu", "His", "Gln", "Ile", "Met", "Tyr", "Cys", "Trp",
];

struct Opts {
    result: String,
    ss: String,
    remove: bool,
    score: Num,
    out_file: String,
    ss_file: String,
    log_file: String,
}

struct Trna {
    id: Vec<u8>,
    isotype: Vec<u8>,
    anticodon: Vec<u8>,
    /// the Inf column as read: Perl compares the text each time, warning each time when it is not
    /// a number
    score: Vec<u8>,
    /// 0, 1 (pseudo) or 2 (extra gene)
    pseudo: u8,
}

impl Trna {
    /// The model a tRNA belongs to: its isotype, with the anticodon for Leu and Ser.
    fn model(&self) -> Vec<u8> {
        let mut m = self.isotype.clone();
        if m == b"Leu" || m == b"Ser" {
            m.extend_from_slice(&self.anticodon);
        }
        m
    }
}

#[derive(Default)]
struct Counts {
    total: i64,
    pseudogene_filter: i64,
    secondary_filter: i64,
}

/// `MitoHighConfidenceFilter ARGS...`; `args[0]` is the program name. Returns the exit status.
pub fn mito_main(args: &[String]) -> i32 {
    mito_run(args, &mut io::stdout().lock(), &mut io::stderr().lock())
}

/// [`mito_main`] with its standard output and error written to `out` and `err`.
pub fn mito_run(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> i32 {
    let mut ctx = Ctx::new(args, "MitoHighConfidenceFilter", out, err);
    let r = run(&mut ctx, args.get(1..).unwrap_or(&[]));
    ctx.finish(r)
}

fn run(ctx: &mut Ctx, args: &[String]) -> Run<()> {
    let (o, output) = set_options(ctx, args)?;
    perl::mkdir_p(&output);
    let mut counts = Counts::default();
    let mut trnas = read_trnas(ctx, &o, &mut counts)?;
    pseudogene_filter(ctx, &o, &mut trnas, &mut counts);
    trnas.sort_by(|a, b| a.id.cmp(&b.id));
    let ac_count = get_ac_count(&trnas);
    write_out_file(ctx, &o, &trnas)?;
    write_ss_file(ctx, &o, &trnas)?;
    write_summary(ctx, &o, &ac_count, &counts)
}

fn set_options(ctx: &mut Ctx, args: &[String]) -> Run<(Opts, String)> {
    let mut v = perl::get_options(args, SPECS, &mut |m: &str| ctx.eprint(m.as_bytes())).into_iter();
    let mut next = || v.next().flatten().unwrap_or_default();
    let (result, ss, output, prefix) = (next(), next(), next(), next());
    let remove = !next().is_empty();
    let score = next();
    let score = Num::new((!score.is_empty()).then_some(score), "30");
    let help = !next().is_empty();
    if help
        || result.is_empty()
        || ss.is_empty()
        || output.is_empty()
        || prefix.is_empty()
        || score.v < 0.0
    {
        return Err(die(USAGE, 255));
    }
    let o = Opts {
        out_file: format!("{output}/{prefix}.out"),
        ss_file: format!("{output}/{prefix}.ss"),
        log_file: format!("{output}/{prefix}.log"),
        result,
        ss,
        remove,
        score,
    };
    Ok((o, output))
}

fn open_result(o: &Opts) -> Run<Box<dyn std::io::BufRead>> {
    perl::open_in(&o.result).map_err(|e| die(format!("Fail to open {}\n", o.result), e))
}

fn read_trnas(ctx: &mut Ctx, o: &Opts, counts: &mut Counts) -> Run<Vec<Trna>> {
    counts.total = 0;
    ctx.print("Status: Reading tRNA preedictions\n");
    let mut r = open_result(o)?;
    let mut h = Header::default();
    let mut trnas = Vec::new();
    let mut buf = Vec::new();
    let mut ct = 0;
    while read_line(&mut *r, &mut buf) {
        ct += 1;
        ctx.in_line = ct;
        progress(ctx, ct);
        let (_, cols) = split_row(&buf, true);
        if is_header_row(&cols) {
            if cols[0].starts_with(b"Sequence") {
                for (i, c) in cols.iter().enumerate() {
                    match c.as_slice() {
                        b"Sequence" => h.set(K::Seqname, i),
                        b"Anti" => h.set(K::Anticodon, i),
                        b"Intron" => {
                            h.set(K::IntronStart, i);
                            h.set(K::IntronEnd, i + 1);
                        }
                        b"Inf" => h.set(K::Score, i),
                        _ => {}
                    }
                }
            } else if cols[0].starts_with(b"Name") {
                for (i, c) in cols.iter().enumerate() {
                    match c.as_slice() {
                        b"tRNA#" => h.set(K::TrnaId, i),
                        b"Begin" if h.get(K::Start).is_none() => {
                            h.set(K::Start, i);
                            h.set(K::End, i + 1);
                        }
                        b"Type" => h.set(K::Isotype, i),
                        b"Note" => h.set(K::Note, i),
                        _ => {}
                    }
                }
            }
            continue;
        }
        if h.get(K::Note).is_none() {
            return Err(die(
                "Error: This filter requires tRNAscan-SE v2 output file.\n",
                ENOTTY,
            ));
        }
        counts.total += 1;
        h.cell(ctx, &cols, K::Seqname, 265);
        let mut id = h.str(ctx, &cols, K::Seqname, 266);
        id.extend_from_slice(b".trna");
        id.extend_from_slice(&h.str(ctx, &cols, K::TrnaId, 266));
        let startpos = h.str(ctx, &cols, K::Start, 267);
        let endpos = h.str(ctx, &cols, K::End, 268);
        // `$startpos < $endpos` (only the strand depends on it, which nothing uses)
        ctx.lt_texts(&startpos, &endpos, 269);
        let isotype = h.str(ctx, &cols, K::Isotype, 281);
        let anticodon = h.str(ctx, &cols, K::Anticodon, 282);
        let score = h.str(ctx, &cols, K::Score, 283);
        id.push(b'-');
        id.extend_from_slice(&isotype);
        id.extend_from_slice(&anticodon);
        trnas.push(Trna {
            id,
            isotype,
            anticodon,
            score,
            pseudo: 0,
        });
    }
    ctx.in_line = 0;
    ctx.eprint(b"\n");
    Ok(trnas)
}

fn pseudogene_filter(ctx: &mut Ctx, o: &Opts, trnas: &mut [Trna], counts: &mut Counts) {
    // get_isotype_count: hits and best score per model. A best score is kept as Perl keeps it,
    // with its text while that has not been converted to a number: the models start at the
    // number 0; another isotype starts with its first hit's text. `max` copies `$a` into the
    // value it returns before comparing, so `$a`'s text survives (to warn again next time) unless
    // `$b` wins, whose copy is made after the comparison converted it.
    let mut count: HashMap<Vec<u8>, i64> =
        MODELS.iter().map(|m| (m.as_bytes().to_vec(), 0)).collect();
    let mut max: HashMap<Vec<u8>, Best> = MODELS
        .iter()
        .map(|m| {
            (
                m.as_bytes().to_vec(),
                Best {
                    v: 0.0,
                    text: None,
                    int: true,
                },
            )
        })
        .collect();
    for t in trnas.iter() {
        let iso = t.model();
        *count.entry(iso.clone()).or_insert(0) += 1;
        match max.get_mut(&iso) {
            Some(m) => {
                // max($isotype_max_score{$iso}, $tRNA->score()): `$a < $b`, $b converted first
                let b = ctx.num(&t.score, 434);
                let b_int = int_valued(b, perl_num(&t.score).1);
                let (a, text, a_int) = match m.text.take() {
                    Some(text) => {
                        let a = ctx.num_vs(&text, b_int, 434);
                        let a_int = int_valued(a, perl_num(&text).1);
                        (a, Some(text), a_int)
                    }
                    None => (m.v, None, m.int),
                };
                *m = if a < b {
                    Best {
                        v: b,
                        text: None,
                        int: b_int,
                    }
                } else {
                    Best {
                        v: a,
                        text,
                        int: a_int,
                    }
                };
            }
            None => {
                max.insert(
                    iso,
                    Best {
                        v: perl_num(&t.score).0,
                        text: Some(t.score.clone()),
                        int: false,
                    },
                );
            }
        }
    }

    ctx.print("Status: Pseudogene filtering\n");
    counts.pseudogene_filter = 0;
    counts.secondary_filter = 0;
    let n = |k: &[u8]| count.get(k).copied().unwrap_or(0);
    for t in trnas.iter_mut() {
        let iso = t.model();
        let line = if MODELS.iter().any(|m| m.as_bytes() == iso) {
            // a model's best score has been through `max`, so only the tRNA's own score warns
            let best = &max[&iso];
            (n(&iso) > 1 && ctx.num_vs(&t.score, best.int, 320) < best.v).then_some(322)
        } else if (t.isotype == b"Leu" && n(b"LeuTAA") > 0 && n(b"LeuTAG") > 0)
            || (t.isotype == b"Ser" && n(b"SerGCT") > 0 && n(b"SerTGA") > 0)
        {
            Some(340)
        } else if t.isotype != b"Leu" && t.isotype != b"Ser" {
            Some(353)
        } else {
            None
        };
        if let Some(line) = line {
            if ctx.num_vs(&t.score, int_valued(o.score.v, true), line) < o.score.v {
                counts.pseudogene_filter += 1;
                t.pseudo = 1;
            } else {
                counts.secondary_filter += 1;
                t.pseudo = 2;
            }
        }
    }
}

/// A model's best score so far, as Perl holds it: a number (`int`: one Perl holds as an
/// integer), or the text it was read as while that has not been converted.
struct Best {
    v: f64,
    text: Option<Vec<u8>>,
    int: bool,
}

fn get_ac_count(trnas: &[Trna]) -> AcCount {
    let mut c = zero_ac_count();
    for t in trnas.iter().filter(|t| t.pseudo == 0) {
        *c.entry(t.anticodon.clone()).or_insert(0) += 1;
    }
    c
}

fn write_out_file(ctx: &mut Ctx, o: &Opts, trnas: &[Trna]) -> Run<()> {
    ctx.print(&format!("Status: Writing output file {}\n", o.out_file));
    let mut r = open_result(o)?;
    let path = o.out_file.as_str();
    let mut w = perl::open_out(path).map_err(|e| die(format!("Fail to open {path}\n"), e))?;
    let mut h = Header::default();
    let mut buf = Vec::new();
    let mut ct = 0;
    while read_line(&mut *r, &mut buf) {
        ct += 1;
        ctx.in_line = ct;
        progress(ctx, ct);
        let (line, cols) = split_row(&buf, false);
        if is_header_row(&cols) {
            put(&mut w, &line, path)?;
            put(&mut w, b"\n", path)?;
            if cols[0].starts_with(b"Sequence") {
                for (i, c) in cols.iter().enumerate() {
                    match c.as_slice() {
                        b"Sequence" => h.set(K::Seqname, i),
                        b"Anti" => h.set(K::Anticodon, i),
                        _ => {}
                    }
                }
            } else if cols[0].starts_with(b"Name") {
                for (i, c) in cols.iter().enumerate() {
                    match c.as_slice() {
                        b"tRNA#" => h.set(K::TrnaId, i),
                        b"Type" => h.set(K::Isotype, i),
                        b"Note" => h.set(K::Note, i),
                        _ => {}
                    }
                }
            }
            continue;
        }
        let mut include = false;
        let mut tag: &[u8] = b"";
        let mut id = h.str(ctx, &cols, K::Seqname, 517);
        id.extend_from_slice(b".trna");
        id.extend_from_slice(&h.str(ctx, &cols, K::TrnaId, 517));
        id.push(b'-');
        id.extend_from_slice(&h.str(ctx, &cols, K::Isotype, 517));
        id.extend_from_slice(&h.str(ctx, &cols, K::Anticodon, 517));
        match bsearch_id(trnas, |t| &t.id, &id) {
            None => include = !o.remove,
            Some(k) => {
                let t = &trnas[k];
                if t.pseudo != 0 {
                    if !o.remove {
                        include = true;
                        tag = match t.pseudo {
                            1 => b"pseudo",
                            2 => b"extra gene",
                            _ => b"",
                        };
                    }
                } else {
                    include = true;
                }
            }
        }
        if include {
            write_row(&mut w, path, &cols, h.get(K::Note).unwrap_or(0), tag, b"; ")?;
        }
    }
    ctx.in_line = 0;
    close(w, path)?;
    ctx.eprint(b"\n");
    Ok(())
}

fn write_ss_file(ctx: &mut Ctx, o: &Opts, trnas: &[Trna]) -> Run<()> {
    let path = o.ss_file.as_str();
    ctx.print(&format!(
        "Status: Writing secondary structure file {path}\n"
    ));
    let mut r =
        perl::open_in(&o.ss).map_err(|e| die(format!("Error: Fail to open {}\n", o.ss), e))?;
    let mut w = perl::open_out(path).map_err(|e| die(format!("Fail to open {path}\n"), e))?;
    let mut id: Vec<u8> = Vec::new();
    let mut print_line: Vec<u8> = Vec::new();
    let mut include = false;
    let mut tag: &[u8] = b"";
    let mut has_note = false;
    let mut ct = 0;
    let mut line = Vec::new();
    let mut lines = 0;
    while read_line(&mut *r, &mut line) {
        lines += 1;
        ctx.in_line = lines;
        if let Some(rid) = ss_record(&line) {
            id = rid.to_vec();
            print_line = line.clone();
            include = false;
            tag = b"";
            has_note = false;
            ct += 1;
            progress(ctx, ct);
        } else if let Some((iso, ac)) = ss_type(&line) {
            id.push(b'-');
            id.extend_from_slice(iso);
            id.extend_from_slice(ac);
            print_line.extend_from_slice(&line);
            match bsearch_id(trnas, |t| &t.id, &id) {
                None => include = include || !o.remove,
                Some(k) => {
                    let t = &trnas[k];
                    if t.pseudo != 0 && !o.remove {
                        include = true;
                        tag = match t.pseudo {
                            1 => b"Possible pseudogene",
                            2 => b"Possible extra gene",
                            _ => b"",
                        };
                    } else if t.pseudo == 0 {
                        include = true;
                    }
                }
            }
            if !tag.is_empty() {
                print_line.extend_from_slice(b"Note: ");
                print_line.extend_from_slice(tag);
            }
        } else if line.starts_with(b"Note: ") {
            if !tag.is_empty() {
                print_line.extend_from_slice(b"; ");
                print_line.extend_from_slice(&line[6..]);
            } else {
                print_line.extend_from_slice(&line);
            }
            has_note = true;
        } else if ss_ruler(&line) {
            if !tag.is_empty() && !has_note {
                print_line.push(b'\n');
            }
            print_line.extend_from_slice(&line);
        } else if ss_seq(&line, b"Seq:") {
            print_line.extend_from_slice(&line);
        } else if ss_seq(&line, b"Str:") {
            print_line.extend_from_slice(&line);
            if include {
                put(&mut w, &print_line, path)?;
                put(&mut w, b"\n", path)?;
            }
        }
    }
    ctx.in_line = 0;
    close(w, path)?;
    ctx.eprint(b"\n");
    Ok(())
}

fn write_summary(ctx: &mut Ctx, o: &Opts, ac_count: &AcCount, counts: &Counts) -> Run<()> {
    let path = o.log_file.as_str();
    ctx.print(&format!("Status: Writing summary file {path}\n"));
    let mut w = perl::open_out(path).map_err(|e| die(format!("Fail to open {path}\n"), e))?;
    let mut s = format!(
        "MitoPseudogeneFilter v1.0 Summary\nCompleted Time: {}\n\n",
        perl::localtime_now()
    );
    s.push_str(&format!(
        "Inputs\n------------------------------------------------------\ntRNAscan-SE output file: {}\ntRNAscan-SE ss file: {}\n",
        o.result, o.ss
    ));
    s.push_str(&format!(
        "Pseudogene filtering score cutoff: {}\n",
        o.score.text
    ));
    s.push_str(if o.remove {
        "Remove filtered hits: Yes\n"
    } else {
        "Remove filtered hits: No\n"
    });
    s.push('\n');
    s.push_str(&format!(
        "Outputs\n------------------------------------------------------\ntRNAscan-SE output file: {}\ntRNAscan-SE ss file: {}\nSummary file: {}\n\n",
        o.out_file, o.ss_file, o.log_file
    ));
    let mut remaining = counts.total - counts.pseudogene_filter;
    s.push_str("Summary statistics\n------------------------------------------------------\n");
    s.push_str(&format!(
        "Total tRNA predictions:                                {}\n",
        counts.total
    ));
    s.push_str(&format!(
        "Possible pseudogenes:                                  {}\n",
        counts.pseudogene_filter
    ));
    s.push_str(&format!(
        "Extra tRNA genes with score > cutoff and < highest:    {}\n",
        counts.secondary_filter
    ));
    remaining -= counts.secondary_filter;
    s.push_str(&format!(
        "High confidence set:                                   {remaining}\n\n"
    ));
    let mut b = s.into_bytes();
    b.extend_from_slice(&counts_table(ISOTYPES, ac_count));
    put(&mut w, &b, path)?;
    close(w, path)
}
