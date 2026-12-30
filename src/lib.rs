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
//! | nhmmer | `mmhm nhmmer` | [`pipeline::longtarget::nhmmer`] with [`pipeline::longtarget::LongOptions`] |
//! | nhmmscan | `mmhm nhmmscan` | [`pipeline::nhmmscan::nhmmscan`], or a [`pipeline::nhmmscan::ScanDb`] |
//! | hmmpress | `mmhm hmmpress` | [`press::press`] writes the cache; [`press::load_models`] reads it |
//! | hmmbuild | `mmhm hmmbuild` | [`build`] |
//! | hmmfetch | `mmhm hmmfetch` | [`HmmReader`] and [`build::write`] |
//! | hmmalign | `mmhm hmmalign` | [`align`] |
//! | cmsearch | `mmhm cmsearch` | [`cm::search::cmsearch`] after [`cm::configure`] |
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
