//! # mmhm: HMMER 3.4 and Infernal 1.1.5 searches in Rust
//!
//! mmhm is a library and command-line tool that searches sequences with profile hidden Markov
//! models (HMMER 3's `.hmm` files) and covariance models (Infernal 1.1's `.cm` files). It
//! reimplements hmmsearch, hmmscan, nhmmer, nhmmscan, hmmpress, hmmbuild, hmmfetch and hmmalign
//! from HMMER 3.4, and cmsearch and cmscan from Infernal 1.1.5, in pure Rust with no C. The
//! output is the reference programs' output byte for byte: the same hits, scores, E-values,
//! tables and reports, checked against HMMER and Infernal on the test suite and on genomes.
//!
//! The library holds what the commands are built from: readers for models ([`HmmReader`],
//! [`cm::CmReader`]) and sequences ([`seqfile`]), one search function per program (table
//! below), the results ([`tophits::Hit`], [`domaindef::Domain`], [`cm::search::CmHit`]), and
//! writers for HMMER's and Infernal's tables and reports.
//!
//! ```toml
//! [dependencies]
//! mmhm = { version = "0.1", default-features = false }
//! ```
//!
//! The default `cli` feature builds the `mmhm` command and pulls in clap and mm-io; the
//! library needs neither, so leave it out with `default-features = false`.
//!
//! # A first search
//!
//! hmmsearch's job: one model against a FASTA file of proteins, then the hits and the
//! `--tblout` table. These are the model and the 45 globins of HMMER's tutorial, and the
//! numbers are hmmsearch's.
//!
//! ```
//! use mmhm::pipeline::{Options, search::search};
//! use mmhm::{HmmReader, cfmt, evd, seqfile, tblout};
//!
//! # fn main() -> mmhm::Result<()> {
//! # let (hmm_path, fasta_path) = ("tests/data/models/globins4.hmm", "tests/data/seqs/globins45.fa");
//! let hmm = HmmReader::open(hmm_path)?.read()?.expect("the file has a model");
//! let seqs = seqfile::read_fasta(fasta_path, hmm.alphabet)?;
//! let res = search(&hmm, &seqs, &Options::default())?;
//!
//! // hits are sorted best first; scores are in bits, P-values are natural logs
//! let best = &res.hits.hits[0];
//! assert_eq!(best.name, "MYG_ESCGI");
//! assert_eq!(cfmt::f(best.score as f64, 6, 1), " 215.6");
//! assert_eq!(cfmt::g(evd::evalue(best.lnp, res.z), 9, 2), "  8.7e-67");
//! assert_eq!(res.hits.nreported, 45);
//!
//! // hmmsearch --tblout
//! let mut tbl = Vec::new();
//! let query = tblout::Query { name: &hmm.name, acc: hmm.acc.as_deref() };
//! tblout::targets(&mut tbl, &query, &res, true)?;
//! let tbl = String::from_utf8(tbl).unwrap();
//! assert!(tbl.lines().nth(3).unwrap().starts_with("MYG_ESCGI "));
//! # Ok(()) }
//! ```
//!
//! # HMMER and Infernal programs, mmhm commands and this library
//!
//! | Program | Command | Library |
//! |---|---|---|
//! | hmmsearch | `mmhm hmmsearch` | [`pipeline::search::search`], or a [`pipeline::search::Searcher`] fed in batches |
//! | hmmscan | `mmhm hmmscan` | [`pipeline::scan::scan`], or a [`pipeline::scan::ScanDb`] kept for many queries |
//! | nhmmer | `mmhm nhmmer` | [`pipeline::ltstream::nhmmer_stream`] over a file, or [`pipeline::longtarget::nhmmer`]; both take [`pipeline::longtarget::LongOptions`] |
//! | nhmmscan | `mmhm nhmmscan` | [`pipeline::nhmmscan::nhmmscan`], or a [`pipeline::nhmmscan::ScanDb`] |
//! | hmmpress | `mmhm hmmpress` | [`press::press`] writes the cache; [`press::load_models`] reads it |
//! | hmmbuild | `mmhm hmmbuild` | [`build`] |
//! | hmmfetch | `mmhm hmmfetch` | [`HmmReader`] and [`build::write`] |
//! | hmmalign | `mmhm hmmalign` | [`align`] |
//! | cmsearch | `mmhm cmsearch` | [`cm::search::cmsearch`] after [`cm::config::configure`] |
//! | cmscan | `mmhm cmscan` | [`cm::cmscan`] |
//!
//! The output writers are in [`tblout`] (`--tblout`, `--domtblout`), [`cm::tblout`] and
//! [`cm::report`] (Infernal's tables and main output) and [`cm::cmscan`].
//!
//! # Conventions
//!
//! - **Coordinates** are HMMER's and Infernal's: 1-based and inclusive, on sequences and on
//!   models. A hit on the reverse strand of DNA has its start greater than its end, as
//!   nhmmer and cmsearch print it.
//! - **Scores** are in bits. P-values are kept as natural logarithms (`lnp`), as HMMER keeps
//!   them; [`evd::evalue`] turns one into an E-value for a search space `Z`.
//! - **Sequences** are digital: [`seqfile::Seq::dsq`] holds residue codes of an [`Alphabet`],
//!   one byte per residue, unpadded.
//! - **Threads**: searches run on the current rayon thread pool. Run them inside
//!   `rayon::ThreadPoolBuilder::new().num_threads(n).build()?.install(|| ...)` to choose the
//!   number. The results are the same at any number of threads: those of the reference
//!   program run serially (`--cpu 0`).
//! - **Exactness**: float results match HMMER's SSE build bit for bit. The flush-to-zero
//!   and denormals-are-zero modes HMMER switches on are emulated in software, without touching
//!   the processor's floating-point state; `docs/design.md` in the repository explains how.
//! - **Errors** are [`Error`]: an I/O error, a malformed model file with its 1-based line, or
//!   other invalid input, with messages worded like the reference program's. [`Result`] is
//!   `std::result::Result<T, Error>`.
//! - **Panics** are bugs, except where an item's `# Panics` section says otherwise.
//!
//! # Cookbook
//!
//! The examples read small files from the repository's `tests/data`; each runs in well under
//! a second.
//!
//! ## Read every model in a file
//!
//! [`HmmReader`] reads HMMER3 text files, `HMMER3/a` to `HMMER3/f`, one model at a time.
//!
//! ```
//! use mmhm::{Alphabet, HmmReader};
//!
//! # let path = "tests/data/models/mixed_protein.hmm";
//! let mut names = Vec::new();
//! for hmm in HmmReader::open(path)? {
//!     let hmm = hmm?;
//!     assert_eq!(hmm.alphabet, Alphabet::Amino);
//!     names.push((hmm.name, hmm.m));
//! }
//! assert_eq!(names.len(), 8);
//! assert_eq!(names[0], ("globins4".to_string(), 149));
//! # Ok::<(), mmhm::Error>(())
//! ```
//!
//! ## Read sequences
//!
//! [`seqfile::read_fasta`] parses FASTA as HMMER's sequence reader (Easel) does, plain, gzip,
//! BGZF or zstd, into digital sequences; [`seqfile::FastaStream`] reads a file in pieces
//! instead, for genomes that should not be held in memory at once.
//!
//! ```
//! use mmhm::{Alphabet, seqfile};
//!
//! # let path = "tests/data/seqs/globins45.fa";
//! let seqs = seqfile::read_fasta(path, Alphabet::Amino)?;
//! assert_eq!(seqs.len(), 45);
//! assert_eq!(seqs[0].name, "MYG_ESCGI");
//! // residues are codes in the alphabet's order: V L S ...
//! assert_eq!(&seqs[0].dsq[..3], &[17, 9, 15]);
//! assert_eq!(Alphabet::Amino.symbols()[seqs[0].dsq[0] as usize], b'V');
//! # Ok::<(), mmhm::Error>(())
//! ```
//!
//! ## Scan a sequence against a database of models (hmmscan)
//!
//! [`pipeline::scan::scan`] searches every sequence against every model; the search space `Z`
//! is the number of models, as in hmmscan. For many queries, keep a
//! [`pipeline::scan::ScanDb`] instead: it configures each model once, and
//! [`pipeline::scan::ScanDb::open`] reads the [`press`] cache when there is one.
//!
//! ```
//! use mmhm::HmmReader;
//! use mmhm::pipeline::{Options, scan::scan};
//! use mmhm::seqfile::read_fasta;
//!
//! # let (db_path, seq_path) = ("tests/data/models/mixed_protein.hmm", "tests/data/seqs/globins45.fa");
//! let models = HmmReader::open(db_path)?.read_all()?; // 8 models
//! let seqs = read_fasta(seq_path, models[0].alphabet)?;
//! let out = scan(&models, &seqs[..1], &Options::default())?; // MYG_ESCGI
//! let res = &out.results[0];
//! assert_eq!(res.z, 8.0);
//! let top = &res.hits.hits[0]; // hits are models here
//! assert_eq!(top.name, "globins4");
//! assert_eq!(format!("{:.1e}", top.lnp.exp() * res.z), "1.6e-67");
//! # Ok::<(), mmhm::Error>(())
//! ```
//!
//! ## Search DNA (nhmmer, nhmmscan)
//!
//! nhmmer searches both strands of long targets in overlapping windows.
//! [`pipeline::ltstream::nhmmer_stream`] reads a FASTA file once for any number of models,
//! a piece at a time, as `mmhm nhmmer` does with a genome; [`pipeline::longtarget::nhmmer`]
//! takes sequences already in memory. A hit on the reverse strand has its start after its end.
//!
//! ```
//! use mmhm::HmmReader;
//! use mmhm::pipeline::longtarget::{LongOptions, evalue};
//! use mmhm::pipeline::ltstream::nhmmer_stream;
//!
//! # let (db_path, target) = ("tests/data/models/MADE1.hmm", "tests/data/seqs/scan_query.fa");
//! let hmms = HmmReader::open(db_path)?.read_all()?;
//! let res = nhmmer_stream(&hmms, target, hmms[0].alphabet, &LongOptions::default())?;
//! let made1 = res.into_iter().next().unwrap()?; // one result per model
//! assert_eq!(made1.counts.nres, 2 * 119_525); // both strands of 8 sequences
//! let top = &made1.hits[0];
//! assert_eq!(top.name, "humanchr1_frag_piece_b_revcomp"); // the target sequence
//! assert_eq!((top.dcl[0].iali, top.dcl[0].jali), (7611, 7535)); // reverse strand
//! assert!(top.reported && evalue(top) < 1e-5);
//! # Ok::<(), mmhm::Error>(())
//! ```
//!
//! nhmmscan's database is a [`pipeline::nhmmscan::ScanDb`], kept for any number of queries;
//! its example scans part of a DNA sequence against five models.
//!
//! ## Keep a model cache (hmmpress)
//!
//! [`press::press`] writes `DB.mmhm` next to a model file: the models in a binary form that
//! loads faster than the text, with the profiles hmmscan searches with. [`press::load_models`]
//! then reads the cache, and parses the text when the cache is missing or out of date
//! ([`press::LoadedFrom`] says which).
//!
//! ```
//! use mmhm::press::{self, LoadedFrom};
//!
//! let dir = std::env::temp_dir().join(format!("mmhm-doc-guide-press-{}", std::process::id()));
//! # let _ = std::fs::remove_dir_all(&dir);
//! std::fs::create_dir_all(&dir)?;
//! let db = dir.join("globins4.hmm");
//! std::fs::copy("tests/data/models/globins4.hmm", &db)?;
//! let db = db.to_str().unwrap();
//!
//! press::press(db, false)?;
//! let (models, from) = press::load_models(db, true)?;
//! assert_eq!((models[0].name.as_str(), from), ("globins4", LoadedFrom::Cache));
//! std::fs::remove_dir_all(&dir)?;
//! # Ok::<(), mmhm::Error>(())
//! ```
//!
//! ## Score one sequence with one model
//!
//! Below the searches are HMMER's building blocks: a model is configured into a
//! [`Profile`], then an [`OProfile`] for the DP kernels in [`dp`]. This is one sequence's
//! Forward score before the null2 correction, which is hmmsearch's score plus its bias column.
//!
//! ```
//! use mmhm::dp::fwdback::{FMatrix, forward};
//! use mmhm::{Bg, HmmReader, Mode, OProfile, Profile, seqfile};
//!
//! # let (hmm_path, fasta) = ("tests/data/models/globins4.hmm", "tests/data/seqs/globins45.fa");
//! let hmm = HmmReader::open(hmm_path)?.read()?.expect("a model");
//! let seq = &seqfile::read_fasta(fasta, hmm.alphabet)?[0]; // MYG_ESCGI
//! let mut bg = Bg::new(hmm.alphabet);
//! let gm = Profile::config(&hmm, &bg, 100, Mode::Local);
//! let mut om = OProfile::convert(&gm);
//! let l = seq.dsq.len();
//! bg.set_length(l);
//! om.reconfig_length(l);
//! let fwd = forward(&om, &seq.dsq, &mut FMatrix::new(), false).expect("in range");
//! let bits = (fwd - bg.null_one(l)) / std::f32::consts::LN_2;
//! // hmmsearch: score 215.6 plus bias 2.9
//! assert!((bits - 218.5).abs() < 0.1);
//! # Ok::<(), mmhm::Error>(())
//! ```
//!
//! ## Build a model and align sequences to it
//!
//! hmmbuild and hmmalign: a model from a Stockholm alignment, with hmmbuild's defaults and
//! calibration, written as HMMER 3 text; then three sequences aligned to it. The model's
//! statistics and the alignment are those of HMMER 3.4's programs on the same input.
//!
//! ```
//! use mmhm::align::msa::{self, Row};
//! use mmhm::align::write::{self, Format};
//! use mmhm::align::{self, Work};
//! use mmhm::build::msa::MsaFile;
//! use mmhm::build::{BuildOpts, Builder, write::hmm_ascii};
//! use mmhm::{Alphabet, Bg, Mode, OProfile, Profile, seqfile};
//!
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! // hmmbuild --dna
//! let sto = b"# STOCKHOLM 1.0\n#=GF ID tiny\n\
//!     seq1 ACGTACGTACGTAC\nseq2 ACGTTCGTACG-AC\nseq3 ACGAACGTAC-TAC\nseq4 ACGTACCTACGTAC\n//\n";
//! let mut afp = MsaFile::from_bytes(sto.to_vec(), None, None, Some(Alphabet::Dna))?;
//! let mut msa = afp.read()?.expect("one alignment");
//! let mut builder = Builder::new(afp.abc, &BuildOpts::default());
//! let hmm = builder.build(&mut msa, "Wed Dec 30 12:00:00 2026")?;
//! let text = hmm_ascii(&hmm)?;
//! assert!(text.starts_with("HMMER3/f [3.4 | Aug 2023]\nNAME  tiny\nLENG  14\nMAXL  75\n"));
//! assert!(text.contains("\nSTATS LOCAL MSV       -6.8516  0.79052\n"));
//!
//! // hmmalign
//! let fasta = b">s1\nACGTACGTACGTAC\n>s2 second sequence\nACGTACTTTGTACGTAC\n>s3\nCGTACGTAC\n";
//! let seqs = seqfile::parse_fasta(fasta, hmm.alphabet)?;
//! let bg = Bg::new(hmm.alphabet);
//! let gm = Profile::config(&hmm, &bg, seqs[0].dsq.len(), Mode::UniLocal);
//! let mut om = OProfile::convert(&gm);
//! let mut work = Work::new();
//! let mut traces = Vec::new();
//! for s in &seqs {
//!     traces.push(align::trace(&gm, &mut om, &s.dsq, &mut work)?.0);
//! }
//! let rows: Vec<Row> =
//!     seqs.iter().map(|s| Row { name: &s.name, desc: &s.desc, dsq: &s.dsq }).collect();
//! let ali = msa::build(&rows, &traces, hmm.m, hmm.alphabet, hmm.mm.as_deref(), false);
//! let mut out = Vec::new();
//! write::write(&mut out, &ali, Format::Stockholm, None)?;
//! let want = [
//!     "# STOCKHOLM 1.0",
//!     "",
//!     "#=GS s2 DE second sequence",
//!     "",
//!     "s1           .ACGTAC...GTACGTAC",
//!     "#=GR s1 PP   .79****...*****997",
//!     "s2           a-CGTACtttGTACGTAC",
//!     "#=GR s2 PP   5.6666544467888876",
//!     "s3           .-----C...GTACGTAC",
//!     "#=GR s3 PP   ......4...55666554",
//!     "#=GC PP_cons .778886...77888876",
//!     "#=GC RF      .xxxxxx...xxxxxxxx",
//!     "//\n",
//! ];
//! assert_eq!(String::from_utf8(out)?, want.join("\n"));
//! # Ok(()) }
//! ```
//!
//! ## Search with a covariance model (cmsearch)
//!
//! A model from an Infernal `.cm` file, configured, then searched against RNA. These
//! [`cm::search::SearchOpts`] give cmsearch's defaults (local alignment, the HMM filter
//! pipeline, hits truncated at the ends of targets); `SearchOpts::default()` alone is
//! `cmsearch -g --nohmm --notrunc`.
//!
//! ```
//! use mmhm::Alphabet;
//! use mmhm::cm::search::{SearchOpts, Strategy, cmsearch};
//! use mmhm::cm::{Mode, config::configure, read_cms, tblout};
//! use mmhm::seqfile::read_fasta;
//!
//! # fn main() -> mmhm::Result<()> {
//! # let (cm_path, fa_path) = ("tests/data/cm/tRNA5.c.cm", "tests/data/cm/targets.fa");
//! let cm = read_cms(cm_path)?.remove(0);
//! let opts = SearchOpts {
//!     strategy: Strategy::Default,
//!     mode: Mode::Local,
//!     trunc: true,
//!     ..SearchOpts::default()
//! };
//! let c = configure(&cm, opts.mode, None)?;
//! let seqs = read_fasta(fa_path, Alphabet::Rna)?;
//! let res = cmsearch(&cm, &c, &seqs, &opts)?;
//!
//! // res.order lists the hits best first
//! let best = &res.hits[res.order[0]];
//! assert_eq!(seqs[best.seq].name, "trna_flank");
//! assert_eq!((best.start, best.stop), (301, 373));
//! assert!(best.included && best.evalue < 1e-10);
//!
//! // cmsearch --tblout
//! let mut out = Vec::new();
//! tblout::targets(&mut out, &cm.name, cm.acc.as_deref(), &res, &seqs, true)?;
//! let text = String::from_utf8(out).unwrap();
//! assert!(text.lines().nth(2).unwrap().starts_with("trna_flank "));
//! # Ok(()) }
//! ```
//!
//! cmscan searches one query with every model, then puts the results together with
//! [`cm::cmscan::collect`]; its example prints cmscan's hit list for two tRNA models.
//!
//! # Minimum Rust version and stability
//!
//! mmhm builds with Rust 1.89 or later. Under 0.x, a minor version (0.2) may change the API;
//! the CHANGELOG says what changed. Some items are public but left out of these docs: they
//! are there for mmhm's own command, tests and benchmarks, and may change in any release.

#![warn(missing_docs)]
#![warn(rustdoc::broken_intra_doc_links)]

pub mod align;
pub mod alphabet;
pub mod bg;
pub mod build;
pub mod cfmt;
pub mod cm;
pub mod domaindef;
pub mod dp;
pub mod error;
pub mod evd;
pub mod float;
pub mod hmm;
pub mod hmmfile;
pub mod logsum;
pub mod oprofile;
pub mod pipeline;
pub mod press;
pub mod profile;
pub mod rng;
pub mod seqfile;
// sampled-ensemble domain definition, used by the searches; public for the binary and
// tests, not API (the module is hidden in its own file too)
#[doc(hidden)]
pub mod spensemble;
pub mod tblout;
pub mod tophits;
pub mod trace;

pub use alphabet::Alphabet;
pub use bg::Bg;
pub use error::{Error, Result};
pub use hmm::Hmm;
pub use hmmfile::HmmReader;
pub use oprofile::OProfile;
pub use profile::{Mode, Profile};
