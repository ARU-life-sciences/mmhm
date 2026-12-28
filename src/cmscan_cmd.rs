//! `mmhm cmscan`: Infernal's cmscan, local or glocal (`-g`), with the default pipeline or
//! `--mid`, `--rfam`, `--nohmm` or `--max`, hits truncated at the ends of the queries unless
//! `--notrunc` (which `--nohmm` and `--max` imply) or anywhere with `--anytrunc`, and models
//! searched with their filter HMM alone (those without base pairs, or all with `--hmmonly`):
//! each query sequence against every model of a CM database, its text report and `--tblout`
//! (`--fmt 1`, `2` or `3`) as Infernal 1.1.5 writes them.
//!
//! The database is read from its text, whether or not `cmpress` has been run on it (Infernal's
//! pressed files hold the same models and filter HMMs). Each model is configured once, and
//! every (query, model) search runs on the thread pool; the results are put back in the order
//! serial cmscan finds them, so the output does not depend on `--cpu`.

use std::io::{self, Write};

use clap::Args;
use mmhm::Alphabet;
use mmhm::cfmt::g;
use mmhm::cm::cmscan::{self, Clans, Target};
use mmhm::cm::report::{self, Layout};
use mmhm::cm::search::{HmmOnlyOpts, SearchCache, SearchOpts, Strategy, cmsearch_cached};
use mmhm::cm::{Cm, Configured, Mode, config::configure, read_cms};
use mmhm::seqfile::{Event, FastaStream, Seq};
use mmio::log::step;
use rayon::prelude::*;

use super::{
    SCAN_BATCH_RESIDUES, SCAN_BATCH_SEQS, Through, create, ctime_utc, open_stream, plural,
    positive, provenance, threads, write_provenance,
};

/// The next batch of whole query sequences (empty at the end of the file), and the error
/// that ended the reading, if one did. The sequences before the error are kept: cmscan reads
/// one query at a time (`esl_sqio_Read()`), so it reports every query before a bad record,
/// then fails.
fn read_queries(stream: &mut FastaStream) -> (Vec<Seq>, Option<String>) {
    let mut batch: Vec<Seq> = Vec::new();
    let mut nres = 0;
    let mut cur: Option<Seq> = None;
    loop {
        let mut buf = Vec::new();
        let dsq = match cur.as_mut() {
            Some(s) => &mut s.dsq,
            None => &mut buf,
        };
        match stream.next(dsq, 1 << 22) {
            Err(e) => return (batch, Some(e.to_string())),
            Ok(Event::Seq { name, desc }) => {
                cur = Some(Seq {
                    name,
                    desc,
                    dsq: Vec::new(),
                });
            }
            Ok(Event::Residues { last }) => {
                if last && let Some(s) = cur.take() {
                    nres += s.dsq.len();
                    batch.push(s);
                    if nres >= SCAN_BATCH_RESIDUES || batch.len() >= SCAN_BATCH_SEQS {
                        return (batch, None);
                    }
                }
            }
            Ok(Event::Eof) => return (batch, None),
        }
    }
}

#[derive(Args)]
#[command(
    arg_required_else_help = true,
    // as Infernal's banner line, which tRNAscan-SE checks (`cmscan -h | grep INFERNAL`)
    before_help = concat!("# mmhm ", env!("CARGO_PKG_VERSION"), ", reimplementing INFERNAL 1.1.5 (Sep 2023)")
)]
pub struct CmscanArgs {
    /// Target covariance model database, Infernal 1.1 format (calibrated: E-values need the
    /// ECM lines); its cmpress files are not needed
    pub cmdb: String,
    /// Query sequences, FASTA
    pub seqfile: String,

    /// Write the report to FILE, not stdout
    #[arg(short = 'o', value_name = "FILE", help_heading = "Output")]
    pub output: Option<String>,
    /// Save a table of hits to FILE
    #[arg(long, value_name = "FILE", help_heading = "Output")]
    pub tblout: Option<String>,
    /// Format of the table: 1, 2 (with overlaps between models, clans, model and query
    /// lengths) or 3 (1 with the model and query lengths) [default: 1]
    #[arg(long, value_name = "N", help_heading = "Output", requires = "tblout",
          value_parser = clap::value_parser!(u8).range(1..=3))]
    pub fmt: Option<u8>,
    /// Prefer accessions over names in the report
    #[arg(long, help_heading = "Output")]
    pub acc: bool,
    /// Don't show the alignments of hits in the report
    #[arg(long, help_heading = "Output")]
    pub noali: bool,
    /// Unlimited line width in the report
    #[arg(long, help_heading = "Output", conflicts_with = "textw")]
    pub notextw: bool,
    /// Maximum line width of the report [default: 120]
    #[arg(long, value_name = "N", help_heading = "Output",
          value_parser = clap::value_parser!(u32).range(120..))]
    pub textw: Option<u32>,
    /// Don't write the provenance line (#mm {json}) at the top of output files (also
    /// MM_NO_PROVENANCE=1); use it for byte-for-byte comparisons with Infernal
    #[arg(long, help_heading = "Output")]
    pub no_provenance: bool,
    /// Fingerprint whole input files in the provenance line, not just their ends
    #[arg(long, help_heading = "Output")]
    pub provenance_full: bool,

    /// Report hits <= this E-value [default: 10.0]
    #[arg(short = 'E', value_name = "X", help_heading = "Reporting thresholds",
          value_parser = positive, conflicts_with = "t")]
    pub e: Option<f64>,
    /// Report hits >= this score
    #[arg(
        short = 'T',
        value_name = "X",
        help_heading = "Reporting thresholds",
        allow_negative_numbers = true
    )]
    pub t: Option<f64>,
    /// Hits <= this E-value are significant [default: 0.01]; as Infernal, it applies when
    /// reporting is by E-value
    #[arg(long = "incE", value_name = "X", help_heading = "Inclusion thresholds",
          value_parser = positive)]
    pub inc_e: Option<f64>,
    /// Hits >= this score are significant [default: 0]; as Infernal, it applies when
    /// reporting is by score (-T)
    #[arg(
        long = "incT",
        value_name = "X",
        help_heading = "Inclusion thresholds",
        allow_negative_numbers = true
    )]
    pub inc_t: Option<f64>,
    /// Search space size in Mb, for E-values [default: the number of models times the
    /// query's length, both strands]
    #[arg(short = 'Z', value_name = "X", help_heading = "Reporting thresholds",
          value_parser = positive)]
    pub z: Option<f64>,

    /// Glocal alignment of the models (default: local)
    #[arg(short = 'g', help_heading = "Pipeline")]
    pub glocal: bool,
    /// No filters: Inside over every window, without bands
    #[arg(long, help_heading = "Pipeline", conflicts_with_all = ["nohmm", "mid", "rfam", "fz", "f6"])]
    pub max: bool,
    /// No HMM filters: a banded CYK filter, then banded Inside
    #[arg(long, help_heading = "Pipeline", conflicts_with_all = ["mid", "rfam", "fz"])]
    pub nohmm: bool,
    /// No SSV or Viterbi HMM filter; the Forward filters at P <= --Fmid
    #[arg(long, help_heading = "Pipeline", conflicts_with_all = ["rfam", "fz"])]
    pub mid: bool,
    /// With --mid, the P-value threshold of the HMM stages [default: 0.02]
    #[arg(
        long = "Fmid",
        value_name = "X",
        help_heading = "Pipeline",
        requires = "mid"
    )]
    pub fmid: Option<f64>,
    /// The filters of a search space of 20 Gb (Rfam's)
    #[arg(long, help_heading = "Pipeline", conflicts_with = "fz")]
    pub rfam: bool,
    /// The filters of a search space of X Mb [default: the search space]
    #[arg(long = "FZ", value_name = "X", help_heading = "Pipeline")]
    pub fz: Option<f64>,
    /// Don't look for hits truncated at the ends of the queries (--nohmm and --max never do)
    #[arg(long, help_heading = "Pipeline")]
    pub notrunc: bool,
    /// Look for hits truncated anywhere in the queries too, not only at their ends
    #[arg(long, help_heading = "Pipeline",
          conflicts_with_all = ["glocal", "notrunc", "max", "nohmm"])]
    pub anytrunc: bool,
    /// Search with the filter HMMs only, never the CMs
    #[arg(long, help_heading = "HMM-only",
          conflicts_with_all = ["glocal", "max", "nohmm", "mid", "rfam", "fz", "f6", "anytrunc",
                                "nonull3", "nohmmonly"])]
    pub hmmonly: bool,
    /// Never search with a filter HMM alone, not even models without base pairs
    #[arg(long, help_heading = "HMM-only", conflicts_with = "hmmmax")]
    pub nohmmonly: bool,
    /// HMM-only: no filters
    #[arg(long, help_heading = "HMM-only",
          conflicts_with_all = ["hmm_f1", "hmm_f2", "hmm_f3", "hmmnobias"])]
    pub hmmmax: bool,
    /// HMM-only: P-value threshold of the SSV filter [default: 0.02]
    #[arg(long = "hmmF1", value_name = "X", help_heading = "HMM-only", value_parser = positive,
          conflicts_with = "nohmmonly")]
    pub hmm_f1: Option<f64>,
    /// HMM-only: P-value threshold of the Viterbi filter [default: 1e-3]
    #[arg(long = "hmmF2", value_name = "X", help_heading = "HMM-only", value_parser = positive,
          conflicts_with = "nohmmonly")]
    pub hmm_f2: Option<f64>,
    /// HMM-only: P-value threshold of the Forward filter [default: 1e-5]
    #[arg(long = "hmmF3", value_name = "X", help_heading = "HMM-only", value_parser = positive,
          conflicts_with = "nohmmonly")]
    pub hmm_f3: Option<f64>,
    /// HMM-only: no bias composition filter
    #[arg(long, help_heading = "HMM-only", conflicts_with = "nohmmonly")]
    pub hmmnobias: bool,
    /// HMM-only: no null2 score correction
    #[arg(long, help_heading = "HMM-only", conflicts_with = "nohmmonly")]
    pub hmmnonull2: bool,
    /// P-value threshold of the CYK filter [default: 1e-4]
    #[arg(long = "F6", value_name = "X", help_heading = "Pipeline", value_parser = positive)]
    pub f6: Option<f64>,
    /// Don't apply the null3 score correction
    #[arg(long, help_heading = "Pipeline")]
    pub nonull3: bool,
    /// Search the top strand only
    #[arg(long, help_heading = "Pipeline", conflicts_with = "bottomonly")]
    pub toponly: bool,
    /// Search the bottom strand only
    #[arg(long, help_heading = "Pipeline")]
    pub bottomonly: bool,

    /// Read clans from FILE (lines of a clan name and its models' names); with --fmt 2
    #[arg(long, value_name = "FILE", help_heading = "Clans", requires = "fmt")]
    pub clanin: Option<String>,
    /// With --fmt 2, mark overlaps only between models of one clan
    #[arg(long, help_heading = "Clans", requires_all = ["fmt", "clanin"])]
    pub oclan: bool,
    /// With --fmt 2, leave out of the table hits that overlap a better one
    #[arg(long, help_heading = "Clans", requires = "fmt")]
    pub oskip: bool,

    /// Worker threads; 0 runs on one [default: $LSB_DJOB_NUMPROC, else min(8, cores)]
    #[arg(long, value_name = "N")]
    pub cpu: Option<usize>,
}

impl CmscanArgs {
    fn options(&self) -> Result<SearchOpts, String> {
        // cmscan's own checks of --fmt (process_commandline())
        for (on, opt) in [
            (self.clanin.is_some(), "--clanin"),
            (self.oclan, "--oclan"),
            (self.oskip, "--oskip"),
        ] {
            if on && self.fmt != Some(2) {
                return Err(format!(
                    "Failed to parse command line: with {opt}, the additional option of --fmt <n> is required with <n> == 2"
                ));
            }
        }
        let strategy = if self.max {
            Strategy::Max
        } else if self.nohmm {
            Strategy::NoHmm
        } else if self.mid {
            Strategy::Mid(self.fmid.unwrap_or(0.02))
        } else if self.rfam {
            Strategy::Rfam
        } else {
            Strategy::Default
        };
        let d = SearchOpts::default();
        Ok(SearchOpts {
            strategy,
            mode: if self.glocal {
                Mode::Glocal
            } else {
                Mode::Local
            },
            by_e: self.t.is_none(),
            e: self.e.unwrap_or(d.e),
            t: self.t.unwrap_or(d.t),
            inc_e: self.inc_e.unwrap_or(d.inc_e),
            inc_t: self.inc_t.unwrap_or(d.inc_t),
            z: None,
            // Infernal's default (do_trunc_ends), which --nohmm and --max turn off
            trunc: strategy.hmm() && !self.notrunc,
            anytrunc: self.anytrunc,
            hmmonly: HmmOnlyOpts {
                always: self.hmmonly,
                never: self.nohmmonly,
                f1: self.hmm_f1,
                f2: self.hmm_f2,
                f3: self.hmm_f3,
                max: self.hmmmax,
                nobias: self.hmmnobias,
                nonull2: self.hmmnonull2,
            },
            top: !self.bottomonly,
            bottom: !self.toponly,
            null3: !self.nonull3,
            f6: self.f6,
            fz: self.fz,
        })
    }
}

/// A model of the database, read and configured once.
struct Model {
    raw: Cm,
    c: Configured,
    /// What the searches set up for it, kept from one query to the next.
    cache: SearchCache,
}

/// Queries are searched in batches (all of a batch's (query, model) searches on the thread
/// pool at once), then reported in order: up to this many residues times models ...
const BATCH_RESIDUES: usize = 1 << 20;
/// ... and this many queries per thread (the results, alignments included, are held until
/// the batch is reported).
const BATCH_QUERIES_PER_THREAD: usize = 8;

pub fn cmscan(a: &CmscanArgs) -> Result<(), String> {
    let opts = a.options()?;
    let nt = threads(a.cpu);
    rayon::ThreadPoolBuilder::new()
        .num_threads(nt)
        .build_global()
        .map_err(|e| e.to_string())?;

    // the database, configured, and the clans, before any output (as cmscan reads its
    // database and clan file before it writes anything)
    step!("reading the CM database {}", a.cmdb);
    let raws = read_cms(&a.cmdb).map_err(|e| format!("{}: {e}", a.cmdb))?;
    if raws.is_empty() {
        return Err(format!("{}: no models", a.cmdb));
    }
    let clans = match &a.clanin {
        Some(p) => {
            let names: Vec<&str> = raws.iter().map(|m| m.name.as_str()).collect();
            cmscan::read_clans(p, &names)?
        }
        None => Clans::default(),
    };
    for cm in &raws {
        // a model searched with its filter HMM alone needs no E-value parameters of its own
        if cm.exp.is_none() && !opts.hmmonly_for(opts.mode, cm.nbp()) {
            return Err(format!(
                "model {} has no E-value parameters (ECM lines): run cmcalibrate on it first",
                cm.name
            ));
        }
    }
    // the bands stored with each model must be the ones --nohmm uses (--fbeta, --beta)
    let betas = match opts.strategy {
        Strategy::NoHmm => Some((1e-7, 1e-15)),
        _ => None,
    };
    let models: Vec<Model> = raws
        .into_par_iter()
        .map(|raw| {
            let c = configure(&raw, opts.mode, betas).map_err(|e| e.to_string())?;
            Ok(Model {
                raw,
                c,
                cache: SearchCache::default(),
            })
        })
        .collect::<Result<_, String>>()?;
    let targets: Vec<Target> = models
        .iter()
        .map(|m| Target {
            name: m.raw.name.clone(),
            acc: m.raw.acc.clone(),
            desc: m.raw.desc.clone(),
            clen: m.raw.clen,
            clan: clans.of.get(&m.raw.name).copied(),
        })
        .collect();
    step!("read {} from {}", plural(models.len(), "model"), a.cmdb);

    // the queries are read a batch at a time, as cmscan reads them one at a time
    let mut stream = open_stream(&a.seqfile, Alphabet::Rna, nt)?;
    let (mut seqs, mut failed) = read_queries(&mut stream);
    if seqs.is_empty() {
        // as Infernal, which reads no sequence from it either
        return Err(failed
            .unwrap_or_else(|| format!("Sequence file {} is empty or misformatted", a.seqfile)));
    }
    step!(
        "scanning the query sequences in {} against {}",
        a.seqfile,
        plural(models.len(), "model")
    );
    let mut scanning = Through::new("scanning", &a.seqfile);

    let prov = provenance(a.no_provenance, a.provenance_full, &[&a.cmdb, &a.seqfile]);
    let out_path = a.output.as_deref().unwrap_or("-");
    let mut out = create(out_path, "output file")?;
    write_provenance(&prov, out_path, &mut out)?;
    let mut tbl = a
        .tblout
        .as_deref()
        .map(|p| create(p, "tabular output file"))
        .transpose()?;
    if let (Some(t), Some(p)) = (&mut tbl, a.tblout.as_deref()) {
        write_provenance(&prov, p, t)?;
    }
    let io_err = |e: io::Error| format!("write failed: {e}");
    let lay = Layout {
        textw: if a.notextw {
            0
        } else {
            a.textw.unwrap_or(120) as usize
        },
        show_acc: a.acc,
    };
    let mut text = String::new();
    header(&mut text, a);
    out.write_all(text.as_bytes()).map_err(io_err)?;

    let nmodels = models.len() as i64;
    let glocal = opts.mode == Mode::Glocal;
    let fmt = a.fmt.unwrap_or(1);
    let (mut nquery, mut nhits) = (0usize, 0usize);
    let mut clock = std::time::Instant::now();
    let mut cpu0 = report::process_cpu();
    let mut first = 0;
    loop {
        if first == seqs.len() {
            // as cmscan: the queries before a bad record are written, then it stops
            if let Some(e) = failed.take() {
                if let Some(t) = &mut tbl {
                    t.flush().map_err(io_err)?;
                }
                out.flush().map_err(io_err)?;
                return Err(e);
            }
            scanning.to(stream.text_read());
            (seqs, failed) = read_queries(&mut stream);
            first = 0;
            if seqs.is_empty() && failed.is_none() {
                break;
            }
            continue;
        }
        // a batch of queries
        let mut last = first;
        let mut res = 0;
        while last < seqs.len() && (last == first || res < BATCH_RESIDUES) {
            res += seqs[last].dsq.len().max(1) * models.len();
            last += 1;
            if last - first >= BATCH_QUERIES_PER_THREAD * nt {
                break;
            }
        }
        let batch = &seqs[first..last];
        let tasks: Vec<(usize, usize)> = (0..batch.len())
            .flat_map(|q| (0..models.len()).map(move |m| (q, m)))
            .collect();
        let found: Vec<_> = tasks
            .par_iter()
            .map(|&(q, m)| {
                let sq = std::slice::from_ref(&batch[q]);
                let mut o = opts.clone();
                o.z = Some(search_space(a, &batch[q], nmodels));
                let md = &models[m];
                cmsearch_cached(&md.cache, &md.raw, &md.c, sq, &o).map_err(|e| e.to_string())
            })
            .collect::<Result<_, String>>()?;
        let mut found = found.into_iter();
        for sq in batch {
            nquery += 1;
            let results: Vec<_> = found.by_ref().take(models.len()).collect();
            let qlen = sq.dsq.len() as i64;
            let (qh, tot) = cmscan::collect(
                results,
                &targets,
                qlen,
                a.oclan,
                glocal,
                opts.trunc || opts.anytrunc,
                a.hmmonly,
            );
            nhits += qh.nreported;
            let mut text = String::new();
            cmscan::query(&mut text, &sq.name, sq.dsq.len(), &sq.desc);
            cmscan::targets(&mut text, &qh, &targets, lay);
            text.push_str("\n\n");
            if !a.noali {
                cmscan::hit_alignments(&mut text, &qh, &targets, lay);
                text.push_str("\n\n");
            }
            if let Some(t) = &mut tbl {
                let mut s = String::new();
                match fmt {
                    2 => cmscan::tabular2(
                        &mut s,
                        &sq.name,
                        &qh,
                        &targets,
                        &clans.names,
                        nquery == 1,
                        a.oskip,
                    )?,
                    f => cmscan::tabular13(&mut s, f == 3, &sq.name, &qh, &targets, nquery == 1),
                }
                t.write_all(s.as_bytes()).map_err(io_err)?;
            }
            cmscan::statistics(&mut text, &tot);
            let cpu1 = report::process_cpu();
            report::cpu_time(
                &mut text,
                cpu1.0 - cpu0.0,
                cpu1.1 - cpu0.1,
                clock.elapsed().as_secs_f64(),
            );
            (cpu0, clock) = (cpu1, std::time::Instant::now());
            text.push_str("//\n");
            out.write_all(text.as_bytes()).map_err(io_err)?;
        }
        if let Some(t) = &mut tbl {
            t.flush().map_err(io_err)?;
        }
        first = last;
    }
    scanning.finish();
    step!(
        "scanned {} against {}: {} reported",
        plural(nquery, "query sequence"),
        plural(models.len(), "model"),
        plural(nhits, "hit")
    );
    let cmdline = std::env::args().collect::<Vec<_>>().join(" ") + " ";
    let cwd = std::env::current_dir().map_or("[unknown]".into(), |p| p.display().to_string());
    if let Some(t) = &mut tbl {
        let mut s = String::new();
        cmscan::tail(&mut s, &a.seqfile, &a.cmdb, &cmdline, &cwd, &ctime_utc());
        t.write_all(s.as_bytes()).map_err(io_err)?;
        t.flush().map_err(io_err)?;
    }
    out.write_all(b"[ok]\n").map_err(io_err)?;
    out.flush().map_err(io_err)?;
    Ok(())
}

/// The search space of one query, in residues (`pli->Z`): `-Z` in Mb, or the number of
/// models times the query's length, twice unless one strand is searched.
fn search_space(a: &CmscanArgs, sq: &Seq, nmodels: i64) -> i64 {
    match a.z {
        Some(z) => (z * 1_000_000.0) as i64,
        None => {
            let n = sq.dsq.len() as i64;
            nmodels * if a.toponly || a.bottomonly { n } else { 2 * n }
        }
    }
}

/// The run header (`output_header()` in cmscan.c): the options given, in Infernal's order
/// and words; the thread count is Infernal's ([`report::header_threads`]).
fn header(o: &mut String, a: &CmscanArgs) {
    use report::header_line as line;
    cmscan::banner(o);
    line(o, "query sequence file", &a.seqfile);
    line(o, "target CM database", &a.cmdb);
    if a.glocal {
        line(o, "CM configuration", "glocal");
    }
    if let Some(z) = a.z {
        line(o, "database size is set to", &format!("{z:.1} Mb"));
    }
    if let Some(p) = &a.output {
        line(o, "output directed to file", p);
    }
    if let Some(p) = &a.tblout {
        line(o, "tabular output of hits", p);
    }
    if let Some(f) = a.fmt {
        line(o, "tabular output format", &f.to_string());
    }
    if a.acc {
        line(o, "prefer accessions over names", "yes");
    }
    if a.noali {
        line(o, "show alignments in output", "no");
    }
    if a.notextw {
        line(o, "max ASCII text line length", "unlimited");
    }
    if let Some(w) = a.textw {
        line(o, "max ASCII text line length", &w.to_string());
    }
    if let Some(e) = a.e {
        line(
            o,
            "sequence reporting threshold",
            &format!("E-value <= {}", g(e, 0, 6)),
        );
    }
    if let Some(t) = a.t {
        line(
            o,
            "sequence reporting threshold",
            &format!("score >= {}", g(t, 0, 6)),
        );
    }
    if let Some(e) = a.inc_e {
        line(
            o,
            "sequence inclusion threshold",
            &format!("E-value <= {}", g(e, 0, 6)),
        );
    }
    if let Some(t) = a.inc_t {
        line(
            o,
            "sequence inclusion threshold",
            &format!("score >= {}", g(t, 0, 6)),
        );
    }
    if a.max {
        line(o, "Max sensitivity mode", "on [all heuristic filters off]");
    }
    if a.nohmm {
        line(o, "CM-only mode", "on [HMM filters off]");
    }
    if a.mid {
        line(o, "HMM MSV and Viterbi filters", "off");
    }
    if a.rfam {
        line(o, "Rfam pipeline mode", "on [strict filtering]");
    }
    if let Some(z) = a.fz {
        line(o, "Filters set as if DB size in Mb is", &format!("{z:.6}"));
    }
    if let Some(f) = a.fmid {
        line(o, "HMM Forward filter thresholds set to", &g(f, 0, 6));
    }
    if a.hmmonly {
        line(
            o,
            "HMM-only mode (for all models)",
            "on [CM will not be used]",
        );
    }
    if a.notrunc {
        line(o, "truncated sequence detection", "off");
    }
    if a.anytrunc {
        line(o, "allowing truncated sequences anywhere", "on");
    }
    if a.nonull3 {
        line(o, "null3 bias corrections", "off");
    }
    if a.toponly {
        line(o, "search top-strand only", "on");
    }
    if a.bottomonly {
        line(o, "search bottom-strand only", "on");
    }
    if let Some(p) = &a.clanin {
        line(o, "clan information read from file", p);
    }
    if a.oclan {
        line(o, "only mark overlaps within clans", "yes");
    }
    if a.oskip {
        line(o, "skipping overlaps in tbl output", "yes");
    }
    if let Some(p) = a.f6 {
        line(
            o,
            "CM CYK filter P threshold",
            &format!("<= {}", g(p, 0, 6)),
        );
    }
    super::cmsearch_cmd::hmmonly_header(
        o,
        a.hmmmax,
        [a.hmm_f1, a.hmm_f2, a.hmm_f3],
        a.hmmnobias,
        a.hmmnonull2,
        a.nohmmonly,
    );
    if !a.notrunc {
        if a.max {
            line(o, "truncated hit detection", "off [due to --max]");
        }
        if a.nohmm {
            line(o, "truncated hit detection", "off [due to --nohmm]");
        }
    }
    report::header_threads(o, a.cpu);
    report::header_end(o);
}
