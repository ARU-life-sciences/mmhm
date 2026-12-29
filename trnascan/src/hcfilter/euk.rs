//! EukHighConfidenceFilter v1.0: the eukaryotic high-confidence tRNA set from tRNAscan-SE output.
//!
//! Drops chrM/M/chrMT/MT, counts tRNAs noted as pseudogenes, tags as "secondary filtered" those
//! below the isotype-model, Infernal or secondary-structure score cutoffs, and, for isotypes with
//! an anticodon of more than 40 copies, raises the isotype-model cutoff one bit at a time up to
//! `-x` until that anticodon has 40 or fewer, tagging the rest "tertiary filtered". The
//! survivors are tagged isotype mismatch, undetermined isotype, unexpected anticodon or high
//! confidence set. Line numbers in warnings are those of the Perl script.

use std::collections::{BTreeMap, BTreeSet};
use std::io::{self, Write};

use super::perl::{self, ENOTTY, Kind, Spec, fmt_d, key_display, pad, read_line};
use super::{
    AcCount, Ctx, Die, Header, K, NBSP, Num, Run, ac_list, ac_n, bsearch_id, close, contains,
    counts_table, die, int_valued, is_header_row, progress, put, seqname_of, split_row, ss_hmm,
    ss_intron, ss_pseudo, ss_record, ss_ruler, ss_seq, ss_type, zero_ac_count,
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
        names: &["cmscore1", "c1"],
        kind: Kind::Float,
    },
    Spec {
        names: &["ssscore1", "m1"],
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
    Spec {
        names: &["isomaxscore2", "x"],
        kind: Kind::Float,
    },
    Spec {
        names: &["help", "h"],
        kind: Kind::Flag,
    },
];

const USAGE: &str = "Usage: EukHighConfidenceFilter [options]\n\
Options\n\
--result -i <file>         tRNAscan-SE output file used as input\n\
--ss -s <file>             tRNAscan-SE secondary structure file used as input\n\
--output -o <file path>    Directory where output files will be written\n\
--prefix -p <name>         Prefix for output file name\n\
--remove -r                Remove filtered tRNA hits (default: filtered tRNA hits are only tagged)\n\
--cmscore1 -c1 <num>       Domain-specific model score cutoff for secondary filtering (default = 50; -1 if not used for filtering)\n\
--ssscore1 -m1 <num>       Secondary structure score cutoff for secondary filtering (default = 10; -1 if not used for filtering)\n\
--isoscore1 -e1 <num>      Isotype-specific model score cutoff for secondary filtering (default = 70; -1 if not used for filtering)\n\
--isoscore2 -e2 <num>      Isotype-specific model starting score cutoff for tertiary filtering (default = 70; -1 if not used for filtering)\n\
--isomaxscore2 -x <num>    Maximum isotype-specific model score cutoff for tertiary filtering (default = 95)\n\
--help -h                  Print this help\n\n";

const ANTICODON_COUNT_CUTOFF: i64 = 40;

/// The anticodons of `%euk_aa_list`: those expected in eukaryotic cytosolic tRNAs.
const EUK_ANTICODONS: &[&str] = &[
    "AGC", "CGC", "TGC", "GCC", "CCC", "TCC", "AGG", "CGG", "TGG", "AGT", "CGT", "TGT", "AAC",
    "CAC", "TAC", "AGA", "CGA", "TGA", "GCT", "ACG", "CCG", "TCG", "CCT", "TCT", "AAG", "CAG",
    "TAG", "CAA", "TAA", "GAA", "GTT", "CTT", "TTT", "GTC", "CTC", "TTC", "GTG", "CTG", "TTG",
    "GTA", "CTA", "TTA", "AAT", "GAT", "TAT", "CAT", "GCA", "CCA", "TCA",
];

fn euk_aa(ac: &[u8]) -> bool {
    EUK_ANTICODONS.iter().any(|a| a.as_bytes() == ac)
}

/// `@isotypes`, the summary's rows.
const ISOTYPES: &[&str] = &[
    "Ala", "Gly", "Pro", "Thr", "Val", "Ser", "Arg", "Leu", "Phe", "Asn", "Lys", "Asp", "Glu",
    "His", "Gln", "Ile", "Met", "Tyr", "Sup", "Cys", "Trp", "SeC",
];

struct Opts {
    result: String,
    ss: String,
    output: String,
    remove: bool,
    cmscore1: Num,
    ssscore1: Num,
    isoscore1: Num,
    isoscore2: Num,
    isomaxscore2: Num,
    out_file: String,
    ss_file: String,
    log_file: String,
}

/// A tRNA as the script keeps it (tRNAscanSE::tRNA, the fields it uses).
struct Trna {
    /// `seqname.trnaN-IsotypeAnticodon`
    id: Vec<u8>,
    seqname: Vec<u8>,
    /// numeric value of the lower coordinate
    start: f64,
    isotype: Vec<u8>,
    anticodon: Vec<u8>,
    score: Option<Vec<u8>>,
    ss_score: Option<Vec<u8>>,
    /// the isotype model hit: "cytosolic" or the Type column ("cytosolic", "mito")
    hit_type: Vec<u8>,
    hit_score: Option<Vec<u8>>,
    /// 0, or 1 (secondary filtered) or 2 (tertiary filtered)
    pseudo: u8,
}

/// The copies the tertiary filter scores (`$isotype_tRNAs`).
struct IsoCopy {
    anticodon: Vec<u8>,
    score: Option<Vec<u8>>,
    pseudo: bool,
}

#[derive(Default)]
struct Counts {
    total: i64,
    pseudo_filter: i64,
    secondary_filter: i64,
    tertiary_filter: i64,
    iso_filter: i64,
    undet_filter: i64,
    ac_filter: i64,
}

/// The tertiary filter's results for the summary.
#[derive(Default)]
struct Tertiary {
    /// anticodon: count before and after (`%sec_pass_filtered_ac`)
    before_after: BTreeMap<Vec<u8>, (i64, i64)>,
    /// isotype: final cutoff (`%iso_score_cutoff`)
    cutoff: BTreeMap<Vec<u8>, f64>,
}

/// `EukHighConfidenceFilter ARGS...`; `args[0]` is the program name. Returns the exit status.
pub fn euk_main(args: &[String]) -> i32 {
    euk_run(args, &mut io::stdout().lock(), &mut io::stderr().lock())
}

/// [`euk_main`] with its standard output and error written to `out` and `err`.
pub fn euk_run(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> i32 {
    let mut ctx = Ctx::new(args, "EukHighConfidenceFilter", out, err);
    let r = run(&mut ctx, args.get(1..).unwrap_or(&[]));
    ctx.finish(r)
}

fn run(ctx: &mut Ctx, args: &[String]) -> Run<()> {
    let o = set_options(ctx, args)?;
    perl::mkdir_p(&o.output);
    let mut counts = Counts::default();
    let mut trnas = pseudogene_filter(ctx, &o, &mut counts)?;
    secondary_filter(ctx, &o, &mut trnas, &mut counts);
    let mut tert = Tertiary::default();
    if o.isoscore2.v != -1.0 {
        tert = tertiary_filter(ctx, &o, &mut trnas, &mut counts)?;
    }
    trnas.sort_by(|a, b| a.id.cmp(&b.id));
    let ac_count = get_ac_count(&trnas);
    write_out_file(ctx, &o, &trnas, &ac_count, &mut counts)?;
    write_ss_file(ctx, &o, &trnas)?;
    write_summary(ctx, &o, &trnas, &tert, &counts)
}

fn set_options(ctx: &mut Ctx, args: &[String]) -> Run<Opts> {
    let mut v = perl::get_options(args, SPECS, &mut |m: &str| ctx.eprint(m.as_bytes())).into_iter();
    let mut next = || v.next().flatten();
    let (result, ss, output, prefix) = (next(), next(), next(), next());
    let remove = next().is_some();
    let cmscore1 = Num::new(next(), "50");
    let ssscore1 = Num::new(next(), "10");
    let isoscore1 = Num::new(next(), "70");
    let isoscore2 = Num::new(next(), "70");
    let isomaxscore2 = Num::new(next(), "95");
    let help = next().is_some();
    let (result, ss, output, prefix) = (
        result.unwrap_or_default(),
        ss.unwrap_or_default(),
        output.unwrap_or_default(),
        prefix.unwrap_or_default(),
    );
    if help
        || result.is_empty()
        || ss.is_empty()
        || output.is_empty()
        || prefix.is_empty()
        || cmscore1.v < -1.0
        || ssscore1.v < -1.0
        || isoscore1.v < -1.0
        || isoscore2.v < -1.0
        || isomaxscore2.v < -1.0
    {
        return Err(die(USAGE, 255));
    }
    Ok(Opts {
        out_file: format!("{output}/{prefix}.out"),
        ss_file: format!("{output}/{prefix}.ss"),
        log_file: format!("{output}/{prefix}.log"),
        result,
        ss,
        output,
        remove,
        cmscore1,
        ssscore1,
        isoscore1,
        isoscore2,
        isomaxscore2,
    })
}

/// `$columns[$header{seqname}] eq "chrM" or ... eq "M" or ... eq "chrMT" or ... eq "MT"`
fn mito_seqname(ctx: &mut Ctx, h: &Header, cols: &[Vec<u8>], line: u32) -> bool {
    for name in [&b"chrM"[..], b"M", b"chrMT", b"MT"] {
        if h.cell(ctx, cols, K::Seqname, line).unwrap_or_default() == name {
            return true;
        }
    }
    false
}

fn is_mito_name(s: &[u8]) -> bool {
    s == b"chrM" || s == b"M" || s == b"chrMT" || s == b"MT"
}

fn read_header(h: &mut Header, cols: &[Vec<u8>]) {
    if cols[0].starts_with(b"Sequence") {
        for (i, c) in cols.iter().enumerate() {
            match c.as_slice() {
                b"Sequence" => h.set(K::Seqname, i),
                b"Anti" => h.set(K::Anticodon, i),
                b"Intron" => {
                    h.set(K::IntronStart, i);
                    h.set(K::IntronEnd, i + 1);
                }
                b"Inf" | b"Cove" => h.set(K::Score, i),
                b"HMM" => h.set(K::HmmScore, i),
                b"2'Str" => h.set(K::SsScore, i),
                b"Hit" => h.set(K::HitOrigin, i),
                b"Type" => h.set(K::IsotypeType, i),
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
                b"CM" => {
                    h.set(K::IsotypeCm, i);
                    h.set(K::IsotypeScore, i + 1);
                }
                b"Note" => h.set(K::Note, i),
                b"Count" => h.set(K::IntronCount, i),
                _ => {}
            }
        }
    }
}

fn open_result(o: &Opts) -> Run<Box<dyn std::io::BufRead>> {
    perl::open_in(&o.result).map_err(|e| die(format!("Fail to open {}\n", o.result), e))
}

fn pseudogene_filter(ctx: &mut Ctx, o: &Opts, counts: &mut Counts) -> Run<Vec<Trna>> {
    counts.total = 0;
    counts.pseudo_filter = 0;
    ctx.print("Status: Filtering pseudogenes\n");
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
            read_header(&mut h, &cols);
            continue;
        }
        if h.get(K::IsotypeCm).is_none() {
            return Err(die(
                "Error: This filter requires isotype-specific model scan result in the tRNAscan-SE v2 output file.\n",
                ENOTTY,
            ));
        }
        if h.get(K::Note).is_none() {
            return Err(die(
                "Error: This filter requires tRNAscan-SE v2 output file.\n",
                ENOTTY,
            ));
        }
        counts.total += 1;
        if mito_seqname(ctx, &h, &cols, 348) {
            counts.total -= 1;
            continue;
        }
        if contains(h.cell(ctx, &cols, K::Note, 353), b"pseudo") {
            counts.pseudo_filter += 1;
            continue;
        }
        let seqname = h.str(ctx, &cols, K::Seqname, 361);
        let mut id = h.str(ctx, &cols, K::Seqname, 362);
        id.extend_from_slice(b".trna");
        id.extend_from_slice(&h.str(ctx, &cols, K::TrnaId, 362));
        let begin = h.str(ctx, &cols, K::Start, 363);
        let end = h.str(ctx, &cols, K::End, 364);
        // `$startpos < $endpos`
        let (begin, end) = ctx.lt_texts(&begin, &end, 365);
        let start = if begin < end { begin } else { end };
        let isotype = h.str(ctx, &cols, K::Isotype, 378);
        let anticodon = h.str(ctx, &cols, K::Anticodon, 379);
        let score = h.cell(ctx, &cols, K::Score, 380).map(<[u8]>::to_vec);
        h.cell(ctx, &cols, K::HmmScore, 381);
        let ss_score = h.cell(ctx, &cols, K::SsScore, 382).map(<[u8]>::to_vec);
        id.push(b'-');
        id.extend_from_slice(&isotype);
        id.extend_from_slice(&anticodon);
        let hit_type = if h.get(K::IsotypeType).is_some() {
            h.str(ctx, &cols, K::IsotypeType, 387)
        } else {
            b"cytosolic".to_vec()
        };
        h.cell(ctx, &cols, K::IsotypeCm, 389);
        let hit_score = h.cell(ctx, &cols, K::IsotypeScore, 389).map(<[u8]>::to_vec);
        trnas.push(Trna {
            id,
            seqname,
            start,
            isotype,
            anticodon,
            score,
            ss_score,
            hit_type,
            hit_score,
            pseudo: 0,
        });
    }
    ctx.in_line = 0;
    ctx.eprint(b"\n");
    Ok(trnas)
}

// the branches are the Perl's if/elsif chain: each condition is evaluated (and warns) only when
// the ones before it are false
#[allow(clippy::if_same_then_else)]
fn secondary_filter(ctx: &mut Ctx, o: &Opts, trnas: &mut [Trna], counts: &mut Counts) {
    ctx.print("Status: Secondary filtering\n");
    counts.secondary_filter = 0;
    for t in trnas.iter_mut() {
        if o.isoscore1.v > -1.0
            && t.pseudo == 0
            && (t.hit_type == b"mito"
                || (t.hit_type == b"cytosolic"
                    && ctx.num_lt(
                        &t.hit_score,
                        Some("$iso_score"),
                        int_valued(o.isoscore1.v, true),
                        447,
                    ) < o.isoscore1.v))
        {
            t.pseudo = 1;
            counts.secondary_filter += 1;
        } else if o.cmscore1.v > -1.0
            && t.pseudo == 0
            && ctx.num_lt(&t.score, None, int_valued(o.cmscore1.v, true), 452) < o.cmscore1.v
        {
            t.pseudo = 1;
            counts.secondary_filter += 1;
        } else if o.ssscore1.v > -1.0
            && t.pseudo == 0
            && ctx.num_lt(&t.ss_score, None, int_valued(o.ssscore1.v, true), 457) < o.ssscore1.v
            && t.isotype != b"SeC"
        {
            t.pseudo = 1;
            counts.secondary_filter += 1;
        }
    }
}

/// `get_ac_count`: the anticodons of the cytosolic tRNAs not filtered.
fn get_ac_count(trnas: &[Trna]) -> AcCount {
    let mut c = zero_ac_count();
    for t in trnas.iter().filter(|t| t.pseudo == 0) {
        *c.entry(t.anticodon.clone()).or_insert(0) += 1;
    }
    c
}

fn tertiary_filter(
    ctx: &mut Ctx,
    o: &Opts,
    trnas: &mut [Trna],
    counts: &mut Counts,
) -> Run<Tertiary> {
    ctx.print("Status: Tertiary filtering\n");
    counts.tertiary_filter = 0;
    let ac_count = get_ac_count(trnas);

    // the isotypes of the anticodons with more than 40 copies
    let mut by_count: Vec<(&Vec<u8>, i64)> = ac_count.iter().map(|(a, &n)| (a, n)).collect();
    by_count.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(b.0)));
    let mut filtering: BTreeSet<Vec<u8>> = BTreeSet::new();
    for (ac, n) in by_count {
        if n <= ANTICODON_COUNT_CUTOFF {
            break;
        }
        match super::aa(ac) {
            Some(iso) => {
                filtering.insert(iso.as_bytes().to_vec());
            }
            None => {
                // `$aa_list{$ac}` is undefined: Perl warns and uses "" as the key
                let msg = format!(
                    "Use of uninitialized value $aa_list{{{}}} in hash element",
                    key_display(ac)
                );
                ctx.warn(&msg, 530);
                if filtering.insert(Vec::new()) {
                    ctx.warn(&msg, 532);
                }
            }
        }
    }

    trnas.sort_by(|a, b| {
        a.isotype
            .cmp(&b.isotype)
            .then_with(|| a.anticodon.cmp(&b.anticodon))
            .then_with(|| a.seqname.cmp(&b.seqname))
            .then_with(|| {
                a.start
                    .partial_cmp(&b.start)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
    });

    let mut tert = Tertiary::default();
    let mut index = 0;
    for iso in &filtering {
        let mut cutoff = o.isoscore2.v;
        let mut find = false;
        let mut copies: Vec<IsoCopy> = Vec::new();
        let mut range: Option<(usize, usize)> = None;
        while !find && index < trnas.len() {
            let t = &trnas[index];
            if t.isotype < *iso {
                index += 1;
            } else if t.isotype == *iso {
                range = Some((range.map_or(index, |r| r.0), index));
                if t.pseudo == 0 {
                    copies.push(IsoCopy {
                        anticodon: t.anticodon.clone(),
                        score: t.hit_score.clone(),
                        pseudo: false,
                    });
                }
                index += 1;
            } else {
                find = true;
            }
        }
        // Perl leaves the last isotype in sort order unfiltered: `$find` is only set when a
        // later isotype is reached
        if find {
            for ac in ac_list(iso).iter().filter(|a| **a != NBSP) {
                let before = ac_n(&ac_count, ac.as_bytes());
                let mut local = before;
                while local > ANTICODON_COUNT_CUTOFF && cutoff <= o.isomaxscore2.v {
                    local = iso_score_filter(ctx, &mut copies, ac.as_bytes(), cutoff, local);
                    cutoff += 1.0;
                }
                if before > local {
                    cutoff -= 1.0;
                }
            }
            for ac in ac_list(iso).iter().filter(|a| **a != NBSP) {
                tert.before_after
                    .insert(ac.as_bytes().to_vec(), (ac_n(&ac_count, ac.as_bytes()), 0));
                let Some((first, last)) = range else {
                    // `$tRNAs->get(-1)` is undef
                    // the exit status is errno, which Perl's conversions of the scores to
                    // numbers have left at 0 by now: so 255
                    return Err(Die {
                        msg: format!(
                            "Can't call method \"get_highest_score_model\" on an undefined value at {} line 611.\n",
                            ctx_prog(ctx)
                        ),
                        code: 255,
                    });
                };
                for t in &mut trnas[first..=last] {
                    if t.isotype == *iso
                        && t.pseudo == 0
                        && (t.hit_type == b"mito"
                            || (t.hit_type == b"cytosolic"
                                && ctx.num_lt(
                                    &t.hit_score,
                                    Some("$iso_score"),
                                    int_valued(cutoff, true),
                                    614,
                                ) < cutoff))
                    {
                        t.pseudo = 2;
                        counts.tertiary_filter += 1;
                    }
                }
            }
        }
        tert.cutoff.insert(iso.clone(), cutoff);
    }

    let after = get_ac_count(trnas);
    for (ac, v) in tert.before_after.iter_mut() {
        v.1 = ac_n(&after, ac);
    }
    Ok(tert)
}

fn ctx_prog<'b>(ctx: &'b Ctx<'_>) -> &'b str {
    &ctx.prog
}

fn iso_score_filter(
    ctx: &mut Ctx,
    copies: &mut [IsoCopy],
    ac: &[u8],
    cutoff: f64,
    local: i64,
) -> i64 {
    let mut count = local;
    for t in copies.iter_mut() {
        if t.anticodon == ac
            && !t.pseudo
            && ctx.num_lt(&t.score, None, int_valued(cutoff, true), 644) < cutoff
        {
            t.pseudo = true;
            count -= 1;
        }
    }
    count
}

fn euk_anticodon_filter(ac_count: &AcCount, t: &Trna, counts: &mut Counts) -> &'static [u8] {
    if t.pseudo != 0 {
        return b"";
    }
    if t.isotype == b"Sup" {
        counts.ac_filter += 1;
        return b"unexpected anticodon";
    }
    if euk_aa(&t.anticodon) {
        return b"";
    }
    let ac = &t.anticodon;
    let mut alt = ac.clone();
    match ac.first() {
        Some(b'A') => alt[0] = b'G',
        Some(b'G') => alt[0] = b'A',
        _ => {}
    }
    if super::aa(ac).is_some()
        && super::aa(&alt).is_some()
        && euk_aa(&alt)
        && ac_n(ac_count, ac) > ac_n(ac_count, &alt)
    {
        return b"";
    }
    counts.ac_filter += 1;
    b"unexpected anticodon"
}

fn write_out_file(
    ctx: &mut Ctx,
    o: &Opts,
    trnas: &[Trna],
    ac_count: &AcCount,
    counts: &mut Counts,
) -> Run<()> {
    counts.iso_filter = 0;
    counts.undet_filter = 0;
    counts.ac_filter = 0;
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
                        b"Type" => h.set(K::IsotypeType, i),
                        _ => {}
                    }
                }
            } else if cols[0].starts_with(b"Name") {
                for (i, c) in cols.iter().enumerate() {
                    match c.as_slice() {
                        b"tRNA#" => h.set(K::TrnaId, i),
                        b"Type" => h.set(K::Isotype, i),
                        b"CM" => {
                            h.set(K::IsotypeCm, i);
                            h.set(K::IsotypeScore, i + 1);
                        }
                        b"Note" => h.set(K::Note, i),
                        _ => {}
                    }
                }
            }
            continue;
        }
        let mut include = false;
        let mut tag: &[u8] = b"";
        let mut id = h.str(ctx, &cols, K::Seqname, 744);
        id.extend_from_slice(b".trna");
        id.extend_from_slice(&h.str(ctx, &cols, K::TrnaId, 744));
        id.push(b'-');
        id.extend_from_slice(&h.str(ctx, &cols, K::Isotype, 744));
        id.extend_from_slice(&h.str(ctx, &cols, K::Anticodon, 744));
        match bsearch_id(trnas, |t| &t.id, &id) {
            None => {
                if mito_seqname(ctx, &h, &cols, 748) {
                } else if !o.remove {
                    include = true;
                }
            }
            Some(k) => {
                let t = &trnas[k];
                if t.pseudo != 0 && !o.remove {
                    include = true;
                    tag = match t.pseudo {
                        1 => b"secondary filtered",
                        2 => b"tertiary filtered",
                        _ => b"",
                    };
                } else if t.pseudo == 0 {
                    include = true;
                    if contains(h.cell(ctx, &cols, K::Note, 773), b"IPD")
                        && h.cell(ctx, &cols, K::Isotype, 773).unwrap_or_default() != b"Sup"
                    {
                        counts.iso_filter += 1;
                        tag = b"isotype mismatch";
                    } else if h.cell(ctx, &cols, K::Isotype, 778).unwrap_or_default() == b"Undet" {
                        counts.undet_filter += 1;
                        tag = b"undetermined isotype";
                    } else {
                        tag = euk_anticodon_filter(ac_count, t, counts);
                        if tag.is_empty() {
                            tag = b"high confidence set";
                        }
                    }
                }
            }
        }
        if include {
            write_row(&mut w, path, &cols, h.get(K::Note).unwrap_or(0), tag, b",")?;
        }
    }
    ctx.in_line = 0;
    close(w, path)?;
    ctx.eprint(b"\n");
    Ok(())
}

/// A data row as the scripts rebuild it: the trimmed columns joined by tabs, with `tag` added to
/// the Note column after `sep` (or as the note, if it was empty).
pub(crate) fn write_row(
    w: &mut std::io::BufWriter<std::fs::File>,
    path: &str,
    cols: &[Vec<u8>],
    note: usize,
    tag: &[u8],
    sep: &[u8],
) -> Run<()> {
    let mut s = Vec::new();
    for i in 0..note {
        s.extend_from_slice(cols.get(i).map_or(&[][..], Vec::as_slice));
        s.push(b'\t');
    }
    let n = cols.get(note).map_or(&[][..], Vec::as_slice);
    if !n.is_empty() {
        s.extend_from_slice(n);
        if !tag.is_empty() {
            s.extend_from_slice(sep);
            s.extend_from_slice(tag);
        }
    } else {
        s.extend_from_slice(tag);
    }
    for c in cols.iter().skip(note + 1) {
        s.push(b'\t');
        s.extend_from_slice(c);
    }
    s.push(b'\n');
    super::put(w, &s, path)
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
    let mut seqname: Vec<u8> = Vec::new();
    let mut print_line: Vec<u8> = Vec::new();
    let mut include = false;
    let mut tag: &[u8] = b"";
    let mut ct = 0;
    let mut line = Vec::new();
    let mut lines = 0;
    while read_line(&mut *r, &mut line) {
        lines += 1;
        ctx.in_line = lines;
        if let Some(rid) = ss_record(&line) {
            id = rid.to_vec();
            seqname = seqname_of(&id);
            print_line = line.clone();
            include = false;
            tag = b"";
            ct += 1;
            progress(ctx, ct);
        } else if let Some((iso, ac)) = ss_type(&line) {
            id.push(b'-');
            id.extend_from_slice(iso);
            id.extend_from_slice(ac);
            print_line.extend_from_slice(&line);
            match bsearch_id(trnas, |t| &t.id, &id) {
                None => {
                    if !o.remove {
                        include = true;
                        tag = b"Filtered";
                    }
                }
                Some(k) => {
                    let t = &trnas[k];
                    if t.pseudo != 0 && !o.remove {
                        include = true;
                        tag = b"Filtered";
                    } else if t.pseudo == 0 {
                        include = true;
                    }
                }
            }
        } else if ss_hmm(&line) {
            if !tag.is_empty() {
                print_line.extend_from_slice(tag);
                print_line.extend_from_slice(b":  ");
            }
            print_line.extend_from_slice(&line);
        } else if ss_pseudo(&line) {
            if !tag.is_empty() {
                print_line.extend_from_slice(tag);
                print_line.extend_from_slice(b", ");
            }
            print_line.extend_from_slice(&line);
        } else if ss_intron(&line) || ss_ruler(&line) || ss_seq(&line, b"Seq:") {
            print_line.extend_from_slice(&line);
        } else if ss_seq(&line, b"Str:") {
            print_line.extend_from_slice(&line);
            if !is_mito_name(&seqname) && include {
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

fn write_summary(
    ctx: &mut Ctx,
    o: &Opts,
    trnas: &[Trna],
    tert: &Tertiary,
    counts: &Counts,
) -> Run<()> {
    let path = o.log_file.as_str();
    ctx.print(&format!("Status: Writing summary file {path}\n"));
    let mut w = perl::open_out(path).map_err(|e| die(format!("Fail to open {path}\n"), e))?;
    let mut s: Vec<u8> = Vec::new();
    let mut p = |t: &str| s.extend_from_slice(t.as_bytes());
    p(&format!(
        "EukHighConfidenceFilter v1.0 Summary\nCompleted Time: {}\n\n",
        perl::localtime_now()
    ));
    p(&format!(
        "Inputs\n------------------------------------------------------\ntRNAscan-SE output file: {}\ntRNAscan-SE ss file: {}\n",
        o.result, o.ss
    ));
    let cutoff = |n: &Num, what: &str| {
        if n.v == -1.0 {
            format!("{what}: Disabled\n")
        } else {
            format!("{what} cutoff: {}\n", n.text)
        }
    };
    p(&cutoff(
        &o.cmscore1,
        "Secondary filtering domain-specific model score",
    ));
    p(&cutoff(
        &o.ssscore1,
        "Secondary filtering secondary structure score",
    ));
    p(&cutoff(
        &o.isoscore1,
        "Secondary filtering isotype-specific model score",
    ));
    if o.isoscore2.v == -1.0 {
        p("Tertiary filtering isotype-specific model score: Disabled\n");
    } else {
        p(&format!(
            "Tertiary filtering isotype-specific model starting score cutoff: {}\n",
            o.isoscore2.text
        ));
        p(&format!(
            "Tertiary filtering maximum isotype-specific model score cutoff: {}\n",
            o.isomaxscore2.text
        ));
    }
    p(if o.remove {
        "Remove filtered hits: Yes\n"
    } else {
        "Remove filtered hits: No\n"
    });
    p("\n");
    p(&format!(
        "Outputs\n------------------------------------------------------\ntRNAscan-SE output file: {}\ntRNAscan-SE ss file: {}\nSummary file: {}\n\n",
        o.out_file, o.ss_file, o.log_file
    ));
    let mut remaining = counts.total - counts.pseudo_filter;
    p("Summary statistics\n------------------------------------------------------\n");
    p(&format!(
        "Total tRNA predictions:                                {}\n",
        counts.total
    ));
    p(&format!(
        "Possible pseudogenes:                                  {}\n",
        counts.pseudo_filter
    ));
    if o.isoscore1.v > -1.0 || o.ssscore1.v > -1.0 || o.cmscore1.v > -1.0 {
        p(&format!(
            "tRNAs with scores lower than secondary cutoffs:        {}\n",
            counts.secondary_filter
        ));
        remaining -= counts.secondary_filter;
    }
    if o.isoscore2.v > -1.0 {
        remaining -= counts.tertiary_filter;
        p(&format!(
            "tRNAs failed tertiary filter:                          {}\n\n",
            counts.tertiary_filter
        ));
    }
    p(&format!(
        "tRNAs after filtering:                                 {remaining}\n\n"
    ));
    p(&format!(
        "tRNAs with mismatched isotype:                         {}\n",
        counts.iso_filter
    ));
    p(&format!(
        "tRNAs with undetermined isotype:                       {}\n",
        counts.undet_filter
    ));
    p(&format!(
        "tRNAs with unexpected anticodon:                       {}\n\n",
        counts.ac_filter
    ));
    p(&format!(
        "High confidence set:                                   {}\n\n",
        remaining - counts.iso_filter - counts.undet_filter - counts.ac_filter
    ));
    if o.isoscore2.v > -1.0 && counts.tertiary_filter > 0 {
        s.extend_from_slice(b"Tertiary filter - anticodon counts\n------------------------------------------------------\n\n");
        s.extend_from_slice(
            b"Isotype  Anticodon  BeforeFiltering  AfterFiltering  FinalScoreCutoff\n",
        );
        for (iso, &cut) in &tert.cutoff {
            for ac in ac_list(iso)
                .iter()
                .filter(|a| **a != NBSP && euk_aa(a.as_bytes()))
            {
                let (before, after) = match tert.before_after.get(ac.as_bytes()) {
                    Some(&(b, a)) => (b, a),
                    None => {
                        // an isotype the tertiary filter skipped: both counts are undef
                        ctx.warn("Use of uninitialized value in printf", 1031);
                        ctx.warn("Use of uninitialized value in printf", 1031);
                        (0, 0)
                    }
                };
                s.extend_from_slice(&pad(iso, 7));
                s.extend_from_slice(b"  ");
                s.extend_from_slice(&pad(ac.as_bytes(), 9));
                s.extend_from_slice(b"  ");
                s.extend_from_slice(&pad(before.to_string().as_bytes(), 15));
                s.extend_from_slice(b"  ");
                s.extend_from_slice(&pad(after.to_string().as_bytes(), 14));
                s.extend_from_slice(b"  ");
                s.extend_from_slice(&pad(fmt_d(cut).as_bytes(), 16));
                s.push(b'\n');
            }
        }
        s.push(b'\n');
    }
    s.extend_from_slice(&counts_table(ISOTYPES, &get_ac_count(trnas)));
    put(&mut w, &s, path)?;
    close(w, path)
}
