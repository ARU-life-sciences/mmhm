//! `mmhm cmsearch`: Infernal's cmsearch for the options phase A offers (`-g --notrunc` with
//! `--nohmm` or `--max`), its `--tblout` identical to Infernal 1.1.5's.

use std::io::{self, Write};

use clap::Args;
use mmhm::Alphabet;
use mmhm::cm::search::{SearchOpts, Strategy, cmsearch as search};
use mmhm::cm::{CmReader, Mode, config::configure, tblout};
use mmhm::seqfile::{decode_threads, open_input, read_fasta_from};
use mmio::log::{Unit, step};

use super::{
    create, ctime_utc, plural, positive, provenance, text_size, threads, write_provenance,
};

#[derive(Args)]
#[command(arg_required_else_help = true)]
pub struct CmsearchArgs {
    /// Query covariance model(s), Infernal 1.1 format (calibrated: E-values need the ECM lines)
    pub cmfile: String,
    /// Target sequences, FASTA
    pub seqfile: String,

    /// Write the per-model summary to FILE, not stdout
    #[arg(short = 'o', value_name = "FILE", help_heading = "Output")]
    pub output: Option<String>,
    /// Save a table of hits to FILE
    #[arg(long, value_name = "FILE", help_heading = "Output")]
    pub tblout: Option<String>,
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

    /// Glocal alignment of the model (needed: local mode is not offered yet)
    #[arg(short = 'g', help_heading = "Pipeline")]
    pub glocal: bool,
    /// No filters: Inside over every window, without bands
    #[arg(long, help_heading = "Pipeline", conflicts_with = "nohmm")]
    pub max: bool,
    /// No HMM filters: a banded CYK filter, then banded Inside
    #[arg(long, help_heading = "Pipeline")]
    pub nohmm: bool,
    /// No truncated hits (needed: they are not offered yet)
    #[arg(long, help_heading = "Pipeline")]
    pub notrunc: bool,
    /// P-value threshold of the CYK filter (--nohmm) [default: 1e-4]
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
        if !self.glocal {
            return Err(
                "local mode is not offered yet (it needs hit alignments for the model \
                        coordinates): use -g"
                    .into(),
            );
        }
        let strategy = if self.max {
            Strategy::Max
        } else if self.nohmm {
            Strategy::NoHmm
        } else {
            return Err(
                "Infernal's default pipeline (HMM filters) is not offered yet: use \
                        --nohmm or --max"
                    .into(),
            );
        };
        if !self.notrunc {
            return Err(
                "truncated hits (Infernal's default) are not offered yet: add --notrunc".into(),
            );
        }
        if self.f6.is_some() && strategy != Strategy::NoHmm {
            return Err("--F6 is the CYK filter's threshold, which only --nohmm runs".into());
        }
        let d = SearchOpts::default();
        Ok(SearchOpts {
            strategy,
            mode: Mode::Glocal,
            by_e: self.t.is_none(),
            e: self.e.unwrap_or(d.e),
            t: self.t.unwrap_or(d.t),
            inc_e: self.inc_e.unwrap_or(d.inc_e),
            inc_t: self.inc_t.unwrap_or(d.inc_t),
            z: self.z.map(|z| (z * 1_000_000.0) as i64),
            top: !self.bottomonly,
            bottom: !self.toponly,
            null3: !self.nonull3,
            f6: self.f6.unwrap_or(d.f6).min(1.0),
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

    let mut reader = CmReader::open(&a.cmfile).map_err(|e| e.to_string())?;
    step!("reading the target sequences in {}", a.seqfile);
    let reading = mmio::log::progress("reading", text_size(&a.seqfile), Unit::Bytes);
    let input = open_input(&a.seqfile, decode_threads(nt)).map_err(|e| e.to_string())?;
    let seqs = read_fasta_from(reading.reader(input), &a.seqfile, Alphabet::Rna)
        .map_err(|e| e.to_string())?;
    reading.finish();
    if seqs.is_empty() {
        // as Infernal, which reads no sequence from it either
        return Err(format!(
            "Sequence file {} is empty or misformatted",
            a.seqfile
        ));
    }

    // the bands stored with each model must be the ones --nohmm uses (--fbeta, --beta)
    let betas = match opts.strategy {
        Strategy::NoHmm => Some((1e-7, 1e-15)),
        Strategy::Max => None,
    };
    let (mut nquery, mut nhits) = (0, 0);
    while let Some(cm) = reader.read().map_err(|e| format!("{}: {e}", a.cmfile))? {
        nquery += 1;
        step!("searching with {} (CLEN {}, W {})", cm.name, cm.clen, cm.w);
        let c = configure(&cm, opts.mode, betas).map_err(|e| e.to_string())?;
        let res = search(&c, &seqs, &opts).map_err(|e| e.to_string())?;
        nhits += res.nreported;
        if let Some(t) = &mut tbl {
            tblout::targets(t, &cm.name, cm.acc.as_deref(), &res, &seqs, nquery == 1)
                .map_err(io_err)?;
        }
        writeln!(
            out,
            "{}\tclen={}\tW={}\tmaxW={}\ttargets={}\tresidues={}\tZ={}\tT={:.2}\tpast_cyk={}\tpast_cyk_res={}\thits={}\treported={}\tincluded={}",
            cm.name,
            cm.clen,
            c.w,
            res.max_w,
            res.nseqs,
            res.nres,
            res.z,
            res.t,
            res.past_cyk,
            res.past_cyk_res,
            res.hits.iter().filter(|h| !h.removed).count(),
            res.nreported,
            res.nincluded
        )
        .map_err(io_err)?;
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
    out.flush().map_err(io_err)?;
    Ok(())
}
