//! `mmhm cmsearch`: Infernal's cmsearch, local or glocal (`-g`), with the default pipeline or
//! `--mid`, `--rfam`, `--nohmm` or `--max`, with hits truncated at the ends of the targets
//! (the HMM pipelines' default), anywhere (`--anytrunc`) or not at all (`--notrunc`, which
//! `--nohmm` and `--max` imply), and models searched with their filter HMM alone (those
//! without base pairs, or all with `--hmmonly`): its text report and `--tblout` as Infernal
//! 1.1.5 writes them.

use std::io::{self, Write};

use clap::Args;
use mmhm::Alphabet;
use mmhm::cfmt::g;
use mmhm::cm::report::{self, HmmOnlyStats, Layout, Stats};
use mmhm::cm::search::{
    HmmOnlyOpts, SearchCache, SearchOpts, Strategy, StreamOpts, cmsearch as search, cmsearch_stream,
};
use mmhm::cm::{CmReader, Mode, config::configure, tblout};
use mmhm::seqfile::{FastaStream, Seq, decode_threads, open_input, read_fasta_from};
use mmio::log::{Unit, step};

use super::{
    Through, create, ctime_utc, plural, positive, provenance, text_size, threads, write_provenance,
};

/// Bytes of the target's text read at a time.
const TEXT_BUF: usize = 1 << 20;

/// Whether the target is read in windows, twice (as cmsearch reads it): a file, unless
/// `MMHM_CMSEARCH_STREAM=never`. Stdin or a pipe can't be read again, so it is held whole.
fn streamed(path: &str) -> bool {
    path != "-"
        && std::fs::metadata(path).is_ok_and(|m| m.is_file())
        && std::env::var("MMHM_CMSEARCH_STREAM").map_or(true, |v| v != "never")
}

fn open_target(path: &str, nt: usize) -> Result<FastaStream, String> {
    let r = open_input(path, decode_threads(nt)).map_err(|e| e.to_string())?;
    Ok(FastaStream::with_buffer(r, path, Alphabet::Rna, TEXT_BUF))
}

/// The segments the target is read in, for `nt` threads ([`StreamOpts::for_threads`]), or
/// `MMHM_CMSEARCH_SEGMENT` windows a segment (for tests).
fn stream_opts(nt: usize) -> StreamOpts {
    let mut so = StreamOpts::for_threads(nt);
    if let Some(n) = std::env::var("MMHM_CMSEARCH_SEGMENT")
        .ok()
        .and_then(|v| v.parse::<usize>().ok())
    {
        so.seg_windows = n.max(1);
    }
    so
}

#[derive(Args)]
#[command(
    arg_required_else_help = true,
    // as Infernal's banner line, which tRNAscan-SE checks (`cmsearch -h | grep INFERNAL`)
    before_help = concat!("# mmhm ", env!("CARGO_PKG_VERSION"), ", reimplementing INFERNAL 1.1.5 (Sep 2023)")
)]
pub struct CmsearchArgs {
    /// Query covariance model(s), Infernal 1.1 format (calibrated: E-values need the ECM lines)
    pub cmfile: String,
    /// Target sequences, FASTA
    pub seqfile: String,

    /// Write the report to FILE, not stdout
    #[arg(short = 'o', value_name = "FILE", help_heading = "Output")]
    pub output: Option<String>,
    /// Save a table of hits to FILE
    #[arg(long, value_name = "FILE", help_heading = "Output")]
    pub tblout: Option<String>,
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
    /// Search space size in Mb, for E-values [default: both strands of the target]
    #[arg(short = 'Z', value_name = "X", help_heading = "Reporting thresholds",
          value_parser = positive)]
    pub z: Option<f64>,

    /// Glocal alignment of the model (default: local)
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
    /// Don't look for hits truncated at the ends of the targets (--nohmm and --max never do)
    #[arg(long, help_heading = "Pipeline")]
    pub notrunc: bool,
    /// Look for hits truncated anywhere in the targets too, not only at their ends
    #[arg(long, help_heading = "Pipeline",
          conflicts_with_all = ["glocal", "notrunc", "max", "nohmm"])]
    pub anytrunc: bool,
    /// Search with the filter HMM only, never the CM
    #[arg(long, help_heading = "HMM-only",
          conflicts_with_all = ["glocal", "max", "nohmm", "mid", "rfam", "fz", "f6", "anytrunc",
                                "nonull3", "nohmmonly"])]
    pub hmmonly: bool,
    /// Never search with the filter HMM alone, not even models without base pairs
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

    /// Worker threads; 0 runs on one [default: $LSB_DJOB_NUMPROC, else min(8, cores)]
    #[arg(long, value_name = "N")]
    pub cpu: Option<usize>,
}

impl CmsearchArgs {
    fn options(&self) -> Result<SearchOpts, String> {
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
            z: self.z.map(|z| (z * 1_000_000.0) as i64),
            top: !self.bottomonly,
            bottom: !self.toponly,
            null3: !self.nonull3,
            f6: self.f6,
            fz: self.fz,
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
        })
    }
}

pub fn cmsearch(a: &CmsearchArgs) -> Result<(), String> {
    let opts = a.options()?;
    let nt = threads(a.cpu);
    rayon::ThreadPoolBuilder::new()
        .num_threads(nt)
        .build_global()
        .map_err(|e| e.to_string())?;
    let prov = provenance(a.no_provenance, a.provenance_full, &[&a.cmfile, &a.seqfile]);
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

    let mut reader = CmReader::open(&a.cmfile).map_err(|e| e.to_string())?;
    // A file is read as cmsearch reads it: once to count its residues (the search space,
    // which sets the filters' thresholds and the E-values, is needed before any search, and
    // the whole file is checked before any output), then again for each model, a segment of
    // windows at a time while the segments before it are searched. From stdin, held whole.
    let stream = streamed(&a.seqfile);
    step!("reading the target sequences in {}", a.seqfile);
    let (held, nres): (Vec<Seq>, u64) = if stream {
        let mut reading = Through::new("reading", &a.seqfile);
        let (nseq, nres) = open_target(&a.seqfile, nt)?
            .count(|p| reading.to(p))
            .map_err(|e| e.to_string())?;
        reading.finish();
        if nseq == 0 {
            // as Infernal, which reads no sequence from it either
            return Err(format!(
                "Sequence file {} is empty or misformatted",
                a.seqfile
            ));
        }
        (Vec::new(), nres)
    } else {
        let reading = mmio::log::progress("reading", text_size(&a.seqfile), Unit::Bytes);
        let input = open_input(&a.seqfile, decode_threads(nt)).map_err(|e| e.to_string())?;
        let seqs = read_fasta_from(reading.reader(input), &a.seqfile, Alphabet::Rna)
            .map_err(|e| e.to_string())?;
        reading.finish();
        if seqs.is_empty() {
            return Err(format!(
                "Sequence file {} is empty or misformatted",
                a.seqfile
            ));
        }
        (seqs, 0)
    };

    // the bands stored with each model must be the ones --nohmm uses (--fbeta, --beta)
    let betas = match opts.strategy {
        Strategy::NoHmm => Some((1e-7, 1e-15)),
        _ => None,
    };
    let (mut nquery, mut nhits) = (0, 0);
    while let Some(cm) = reader.read().map_err(|e| format!("{}: {e}", a.cmfile))? {
        nquery += 1;
        let clock = std::time::Instant::now();
        let (user0, sys0) = report::process_cpu();
        step!("searching with {} (CLEN {}, W {})", cm.name, cm.clen, cm.w);
        let mut text = String::new();
        report::query(
            &mut text,
            &cm.name,
            cm.clen,
            cm.acc.as_deref(),
            cm.desc.as_deref(),
        );
        let c = configure(&cm, opts.mode, betas).map_err(|e| e.to_string())?;
        let found;
        let held_lens: Vec<usize>;
        let (res, seqs, lens) = if stream {
            let mut searching = Through::new("searching", &a.seqfile);
            let s = open_target(&a.seqfile, nt)?;
            found = cmsearch_stream(
                &SearchCache::default(),
                &cm,
                &c,
                s,
                nres,
                &opts,
                stream_opts(nt),
                &mut |p| searching.to(p),
            )
            .map_err(|e| e.to_string())?;
            searching.finish();
            (found.res, &found.seqs[..], &found.lens[..])
        } else {
            let res = search(&cm, &c, &held, &opts).map_err(|e| e.to_string())?;
            held_lens = held.iter().map(|s| s.dsq.len()).collect();
            (res, &held[..], &held_lens[..])
        };
        nhits += res.nreported;
        report::targets(&mut text, &res, &res.ali, seqs, lay);
        text.push_str("\n\n");
        if !a.noali {
            report::hit_alignments(&mut text, &res, &res.ali, seqs, lens, lay);
            text.push_str("\n\n");
        }
        if let Some(t) = &mut tbl {
            tblout::targets(t, &cm.name, cm.acc.as_deref(), &res, seqs, nquery == 1)
                .map_err(io_err)?;
            t.flush().map_err(io_err)?;
        }
        // cmsearch's tally by pass (acct[pass_idx].n_output, pos_output) summed, and the
        // truncated passes' share
        let (mut n_output, mut pos_output) = (0u64, 0u64);
        let (mut n_output_trunc, mut pos_output_trunc) = (0u64, 0u64);
        for h in &res.hits {
            if h.reported || h.included {
                let len = h.start.abs_diff(h.stop) + 1;
                n_output += 1;
                pos_output += len;
                if h.pass != 1 {
                    n_output_trunc += 1;
                    pos_output_trunc += len;
                }
            }
        }
        let (th, k) = (&res.th, &res.counts);
        let flt = |on: bool, n: u64, pos: i64, p: f64| on.then_some((n, pos as u64, p));
        if res.hmmonly {
            // pli_hmmonly_pass_statistics(): this model's pipeline searched no CM
            let h = &th.hmmonly;
            let stats = HmmOnlyStats {
                scan: false,
                always: a.hmmonly,
                match_cm: false,
                nmodels: 1,
                nnodes: cm.clen as u64,
                nseqs: res.nseqs,
                nres: res.nres_searched,
                ssv: (k.n_past_msv, k.pos_past_msv as u64, h.f1),
                msvbias: flt(h.do_bias, k.n_past_msvbias, k.pos_past_msvbias, h.f1),
                vit: flt(!h.do_max, k.n_past_vit, k.pos_past_vit, h.f2),
                fwd: flt(!h.do_max, k.n_past_fwd, k.pos_past_fwd, h.f3),
                n_output,
                pos_output,
            };
            report::hmmonly_statistics(&mut text, &stats);
        } else {
            let stats = Stats {
                clen: cm.clen,
                nseqs: res.nseqs,
                nres: res.nres_searched,
                nres_researched: res.nres_researched,
                trunc: opts.trunc || opts.anytrunc,
                ssv: flt(th.do_msv, k.n_past_msv, k.pos_past_msv, th.f1),
                vit: flt(th.do_vit, k.n_past_vit, k.pos_past_vit, th.f2),
                vitbias: flt(th.do_vitbias, k.n_past_vitbias, k.pos_past_vitbias, th.f2b),
                fwd: flt(th.do_fwd, k.n_past_fwd, k.pos_past_fwd, th.f3),
                fwdbias: flt(th.do_fwdbias, k.n_past_fwdbias, k.pos_past_fwdbias, th.f3b),
                gfwd: flt(th.do_gfwd, k.n_past_gfwd, k.pos_past_gfwd, th.f4),
                gfwdbias: flt(
                    th.do_gfwdbias,
                    k.n_past_gfwdbias,
                    k.pos_past_gfwdbias,
                    th.f4b,
                ),
                edef: flt(th.do_edef, k.n_past_edef, k.pos_past_edef, th.f5),
                cyk: th
                    .do_fcyk
                    .then_some((res.past_cyk, res.past_cyk_res, th.f6)),
                glocal: opts.mode == Mode::Glocal,
                n_output,
                pos_output,
                n_output_trunc,
                pos_output_trunc,
            };
            report::statistics(&mut text, &stats);
        }
        let (user1, sys1) = report::process_cpu();
        report::cpu_time(
            &mut text,
            user1 - user0,
            sys1 - sys0,
            clock.elapsed().as_secs_f64(),
        );
        text.push_str("//\n");
        out.write_all(text.as_bytes()).map_err(io_err)?;
    }
    if nquery == 0 {
        return Err(format!("{}: no models", a.cmfile));
    }
    step!(
        "searched with {}: {} reported",
        plural(nquery, "model"),
        plural(nhits, "hit")
    );
    let cmdline = std::env::args().collect::<Vec<_>>().join(" ") + " ";
    let cwd = std::env::current_dir().map_or("[unknown]".into(), |p| p.display().to_string());
    if let Some(t) = &mut tbl {
        tblout::tail(t, &a.cmfile, &a.seqfile, &cmdline, &cwd, &ctime_utc()).map_err(io_err)?;
        t.flush().map_err(io_err)?;
    }
    out.write_all(b"[ok]\n").map_err(io_err)?;
    out.flush().map_err(io_err)?;
    Ok(())
}

/// The run header (`output_header()` in cmsearch.c): the options given, in Infernal's order
/// and words; the thread count is Infernal's ([`report::header_threads`]).
fn header(o: &mut String, a: &CmsearchArgs) {
    use report::header_line as line;
    report::banner(o);
    line(o, "query CM file", &a.cmfile);
    line(o, "target sequence database", &a.seqfile);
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
    if let Some(p) = a.f6 {
        line(
            o,
            "CM CYK filter P threshold",
            &format!("<= {}", g(p, 0, 6)),
        );
    }
    hmmonly_header(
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

/// The HMM-only pipeline's lines of the run header, as cmsearch and cmscan write them (some
/// without a colon): `--hmmmax`, `--hmmF1` ... `--hmmF3`, `--hmmnobias`, `--hmmnonull2`,
/// `--nohmmonly`.
pub(crate) fn hmmonly_header(
    o: &mut String,
    hmmmax: bool,
    f: [Option<f64>; 3],
    nobias: bool,
    nonull2: bool,
    nohmmonly: bool,
) {
    use std::fmt::Write as _;
    if hmmmax {
        report::header_line(
            o,
            "max sensitivity mode   (HMM-only)",
            "on [all heuristic filters off]",
        );
    }
    for (x, what) in f.into_iter().zip(["MSV", "Vit", "Fwd"]) {
        if let Some(x) = x {
            let _ = writeln!(
                o,
                "# HMM {what} filter P threshold (HMM-only)  <= {}",
                g(x, 0, 6)
            );
        }
    }
    if nobias {
        o.push_str("# HMM MSV biased comp filter (HMM-only)  off\n");
    }
    if nonull2 {
        report::header_line(o, "null2 bias corrections (HMM-only)", "off");
    }
    if nohmmonly {
        report::header_line(o, "HMM-only mode for 0 basepair models", "no");
    }
}
