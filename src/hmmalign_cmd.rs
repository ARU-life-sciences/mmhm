//! `mmhm hmmalign`: HMMER 3.4's hmmalign, aligning sequences to one profile HMM and writing
//! the alignment as HMMER does (Stockholm by default, or any of Easel's other formats).

use std::io::{Read, Write};

use clap::Args;
use mmhm::align::msa::{self, Row};
use mmhm::align::write::{self, Format};
use mmhm::align::{self, Work};
use mmhm::seqfile::{decode_threads, open_input, read_fasta_from};
use mmhm::{Alphabet, Bg, HmmReader, Mode, OProfile, Profile};
use mmio::log::{Unit, detail, step};
use rayon::prelude::*;
use std::sync::Mutex;

use super::{create, provenance, text_size, threads};

#[derive(Args)]
#[command(arg_required_else_help = true)]
pub struct HmmalignArgs {
    /// Profile HMM, HMMER3 text format (exactly one model); `-` reads stdin
    pub hmmfile: String,
    /// Sequences to align, FASTA (plain or compressed); `-` reads stdin
    pub seqfile: String,

    /// Write the alignment to FILE, not stdout
    #[arg(short = 'o', value_name = "FILE")]
    pub output: Option<String>,
    /// Include the alignment in FILE (the one the HMM was built from): not offered yet
    #[arg(long, value_name = "FILE")]
    pub mapali: Option<String>,
    /// Trim terminal tails of nonaligned residues from the alignment
    #[arg(long)]
    pub trim: bool,
    /// Assert that the HMM and sequences are protein
    #[arg(long, overrides_with_all = ["dna", "rna"])]
    pub amino: bool,
    /// Assert that the HMM and sequences are DNA
    #[arg(long, overrides_with_all = ["amino", "rna"])]
    pub dna: bool,
    /// Assert that the HMM and sequences are RNA
    #[arg(long, overrides_with_all = ["amino", "dna"])]
    pub rna: bool,
    /// Assert that the sequence file is in format S (only fasta is read)
    #[arg(long, value_name = "S")]
    pub informat: Option<String>,
    /// Output alignment format: Stockholm, Pfam, A2M, PSIBLAST, SELEX, AFA, Clustal,
    /// Clustallike, PHYLIP or PHYLIPS
    #[arg(long, value_name = "S", default_value = "Stockholm")]
    pub outformat: String,
    /// Don't write the provenance line (#mm {json}, after `# STOCKHOLM 1.0`; Stockholm and
    /// Pfam only) into -o files (also MM_NO_PROVENANCE=1); use it for byte-for-byte
    /// comparisons with HMMER
    #[arg(long)]
    pub no_provenance: bool,
    /// Fingerprint whole input files in the provenance line, not just their ends
    #[arg(long)]
    pub provenance_full: bool,

    /// Worker threads; 0 runs on one [default: $LSB_DJOB_NUMPROC, else min(8, cores)]
    #[arg(long, value_name = "N")]
    pub cpu: Option<usize>,
}

/// Easel's sequence and alignment format names (`esl_sqio_EncodeFormat`), of which only FASTA
/// is read here.
const EASEL_FORMATS: &[&str] = &[
    "fasta",
    "embl",
    "genbank",
    "ddbj",
    "uniprot",
    "ncbi",
    "daemon",
    "hmmpgmd",
    "fmindex",
    "stockholm",
    "pfam",
    "a2m",
    "psiblast",
    "selex",
    "afa",
    "clustal",
    "clustallike",
    "phylip",
    "phylips",
];

pub fn hmmalign(a: &HmmalignArgs) -> Result<(), String> {
    if a.hmmfile == "-" && a.seqfile == "-" {
        return Err(
            "Either <hmmfile> or <seqfile> may be '-' (to read from stdin), but not both.".into(),
        );
    }
    if let Some(f) = &a.informat {
        let f = f.to_ascii_lowercase();
        if !EASEL_FORMATS.contains(&f.as_str()) {
            return Err(format!(
                "{} is not a recognized input sequence file format",
                a.informat.as_deref().unwrap_or_default()
            ));
        }
        if f != "fasta" {
            return Err(format!(
                "--informat {f}: mmhm hmmalign reads FASTA sequence files only"
            ));
        }
    }
    let fmt = Format::from_name(&a.outformat)
        .ok_or_else(|| format!("{} is not a recognized output MSA file format", a.outformat))?;
    if a.mapali.is_some() {
        return Err("--mapali is not offered by mmhm hmmalign yet".into());
    }
    let forced = if a.amino {
        Some(Alphabet::Amino)
    } else if a.dna {
        Some(Alphabet::Dna)
    } else if a.rna {
        Some(Alphabet::Rna)
    } else {
        None
    };
    let nt = threads(a.cpu);
    rayon::ThreadPoolBuilder::new()
        .num_threads(nt)
        .build_global()
        .map_err(|e| e.to_string())?;

    // the output first, as hmmalign opens it before reading anything
    let prov = provenance(
        a.no_provenance,
        a.provenance_full,
        &[&a.hmmfile, &a.seqfile],
    );
    let out_path = a.output.as_deref().unwrap_or("-");
    let comment = (fmt.takes_comments()
        && prov.wanted((out_path != "-").then(|| std::path::Path::new(out_path))))
    .then(|| prov.table_line());
    let mut out = create(out_path, "-o output file")?;

    // exactly one model
    let mut text = Vec::new();
    open_input(&a.hmmfile, 1)
        .and_then(|mut r| r.read_to_end(&mut text).map_err(Into::into))
        .map_err(|e| format!("failed to read HMM file {}: {e}", a.hmmfile))?;
    let mut reader = HmmReader::new(&text[..]);
    let bad = |e: mmhm::Error| format!("Bad file format in HMM file {}:\n{e}", a.hmmfile);
    let hmm = reader
        .read()
        .map_err(bad)?
        .ok_or_else(|| format!("Empty HMM file {}? No HMM data found.", a.hmmfile))?;
    if let Some(abc) = forced
        && hmm.alphabet != abc
    {
        return Err(format!(
            "HMM in {} is not in the expected {} alphabet",
            a.hmmfile,
            abc.name()
        ));
    }
    if !matches!(reader.read(), Ok(None)) {
        return Err(format!(
            "HMM file {} does not contain just one HMM",
            a.hmmfile
        ));
    }
    let abc = hmm.alphabet;
    if let Some((line, tok)) = align::check_model_text(&text, abc.k()) {
        return Err(format!(
            "HMM file {} line {line}: probability field {tok} is above {} (a probability \
             below 1.6e-38): HMMER's hmmalign computes with it as a subnormal float, which \
             mmhm doesn't reproduce",
            a.hmmfile,
            align::MAX_NEGLOG
        ));
    }
    drop(text);

    step!("reading the sequences in {}", a.seqfile);
    let reading = mmio::log::progress("reading", text_size(&a.seqfile), Unit::Bytes);
    let input = open_input(&a.seqfile, decode_threads(nt)).map_err(|e| e.to_string())?;
    let seqs =
        read_fasta_from(reading.reader(input), &a.seqfile, abc).map_err(|e| e.to_string())?;
    reading.finish();
    if seqs.is_empty() {
        // HMMER: an empty file is misformatted; whitespace alone makes it abort
        return Err(format!(
            "Sequence file {} is empty or misformatted",
            a.seqfile
        ));
    }

    step!(
        "aligning {} sequence{} to {} (M {})",
        seqs.len(),
        if seqs.len() == 1 { "" } else { "s" },
        hmm.name,
        hmm.m
    );
    let bg = Bg::new(abc);
    let gm = Profile::config(&hmm, &bg, seqs[0].dsq.len(), Mode::UniLocal);
    let om = OProfile::convert(&gm);
    let aligning = mmio::log::progress("aligning", Some(seqs.len() as u64), Unit::Count("seqs"));
    // One profile copy and one pair of DP matrices per worker thread, made when the thread first
    // needs them and kept for the run (map_init would make them afresh for every piece of work
    // rayon splits off, and fault in new matrices each time)
    let slots: Vec<Mutex<Option<(OProfile, Work)>>> = (0..rayon::current_num_threads())
        .map(|_| Mutex::new(None))
        .collect();
    let traces: Vec<_> = seqs
        .par_iter()
        .map(|s| {
            let slot = &slots[rayon::current_thread_index().unwrap_or(0) % slots.len()];
            let mut slot = slot.lock().unwrap_or_else(|e| e.into_inner());
            let (om, work) = slot.get_or_insert_with(|| (om.clone(), Work::new()));
            let r = align::trace(&gm, om, &s.dsq, work);
            aligning.add(1);
            r
        })
        .collect();
    drop(slots);
    aligning.finish();
    let mut trs = Vec::with_capacity(traces.len());
    let mut ngeneric = 0;
    for (s, r) in seqs.iter().zip(traces) {
        // HMMER aborts on the first of these (an uncaught exception in fwdback.c)
        let (tr, generic) = r.map_err(|e| format!("sequence {}: {}", s.name, e.0))?;
        ngeneric += generic as usize;
        trs.push(tr);
    }
    if ngeneric > 0 {
        detail!(
            "{ngeneric} sequence{} by the generic route (the striped posterior decoding \
             overflowed, as in HMMER)",
            if ngeneric == 1 { "" } else { "s" }
        );
    }

    let rows: Vec<Row> = seqs
        .iter()
        .map(|s| Row {
            name: &s.name,
            desc: &s.desc,
            dsq: &s.dsq,
        })
        .collect();
    let ali = msa::build(&rows, &trs, hmm.m, abc, hmm.mm.as_deref(), a.trim);
    drop(trs);
    step!("writing the alignment ({} columns)", ali.alen);
    let io_err = |e: std::io::Error| format!("write failed: {e}");
    write::write(&mut out, &ali, fmt, comment.as_deref()).map_err(io_err)?;
    out.flush().map_err(io_err)
}
