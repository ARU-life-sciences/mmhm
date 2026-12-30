//! hmmscan (`p7_SCAN_MODELS`): each query sequence against every model of a database.
//!
//! [`scan`] searches sequences against models in memory. [`ScanDb`] holds a configured
//! database for many blocks of queries: [`ScanDb::read`] parses a `.hmm` file and
//! [`ScanDb::open`] reads its cache ([`crate::press`]) when fresh. [`ScanDb::scan`] gives a
//! [`QueryResult`] per sequence, the hits' targets being models.
//!
//! The pipeline is hmmsearch's ([`super::search`]) with the loops swapped. HMMER reads the
//! database's pressed files again for each query; here every model is parsed from the `.hmm`
//! text once, configured as hmmpress configures it (`p7_ProfileConfig` local multihit, then
//! `p7_oprofile_Convert`; the length-dependent parts are set again for each sequence, as
//! hmmscan does) and kept, striped, for the whole run.
//!
//! The query sequences come in blocks. Each block is searched on rayon's pool in tasks of
//! (models × sequences): a task holds a run of consecutive models for itself, with a workspace
//! of its own, and takes each model in turn through every sequence of its part of the block.
//! A small database is copied so that more tasks run at once, each copy taking a part of the
//! block. The hits of a sequence are joined in model order, so the result is hmmscan's serial
//! loop's (`--cpu 0`), whatever the threads: Z counts the models so far while hits are found
//! (`p7_pli_NewModel`), then all of them.
//!
//! A large pressed database is not held: its models are read from the cache a batch at a time
//! for each block of queries ([`Streaming`]).

mod stream;
pub use stream::Streaming;

use std::borrow::Cow;
use std::sync::Mutex;

use rayon::prelude::*;

use super::search::{Counts, Model, QueryResult, ScanSide, Work, finish};
use super::{Cutoff, Options, Thresh, Thresholds};
use crate::alphabet::Alphabet;
use crate::bg::Bg;
use crate::dp::Filters;
use crate::error::{Error, Result};
use crate::hmm::{EvParams, Hmm};
use crate::hmmfile::HmmReader;
use crate::oprofile::OProfile;
use crate::press::{self, CacheFile, LoadedFrom, Opened, Scratch, scan_profile};
use crate::seqfile::Seq;
use crate::tophits::Hit;

/// One model of the database, configured for hmmscan: what the pipeline needs of it and
/// nothing else (the probabilities it was made from are dropped).
#[derive(Clone)]
pub struct ScanModel {
    /// The model's name.
    pub name: String,
    /// The model's accession, if it has one.
    pub acc: Option<String>,
    /// The model's description, if it has one.
    pub desc: Option<String>,
    /// The model's length in nodes (match states).
    pub m: usize,
    ev: EvParams,
    /// The thresholds with this model's cutoffs, if they are asked for and it has them.
    th: Thresholds,
    /// The cutoffs asked for are missing: hmmscan fails when a sequence passes the bias filter.
    missing_cutoff: Option<&'static str>,
    /// The bias filter's composition (`COMPO`; -1s if the file has none, as HMMER leaves it).
    compo: Vec<f32>,
    om: OProfile,
    filters: Filters,
}

impl ScanModel {
    /// Configures `hmm` for scanning with `opts`: hmmscan's striped profile (local multihit),
    /// its filters, and the thresholds with the model's cutoffs if `opts.cutoff` asks for them.
    ///
    /// A model without the cutoffs asked for is accepted here; the scan fails once a sequence
    /// passes its bias filter, as hmmscan does.
    ///
    /// # Errors
    ///
    /// [`Error::Input`] when the model has no E-value parameters (no `STATS LOCAL` lines).
    pub fn new(hmm: &Hmm, opts: &Options) -> Result<ScanModel> {
        ScanModel::configure(Cow::Borrowed(hmm), opts)
    }

    /// [`new`](Self::new), taking what it keeps of `hmm` (names, composition) rather than
    /// copying it when `hmm` is owned.
    fn configure(hmm: Cow<'_, Hmm>, opts: &Options) -> Result<ScanModel> {
        let om = hmm.evparams.is_some().then(|| scan_profile(&hmm));
        ScanModel::with_profile(hmm, om, opts, None)
    }

    /// [`configure`](Self::configure) with `hmm`'s striped profile made already
    /// ([`scan_profile`], or read from a cache); `hmm`'s probabilities aren't read, so they may
    /// be left out. Once the filters are built from it, the profile's byte and word scores go
    /// back to `scratch` if there is one (else are dropped).
    fn with_profile(
        hmm: Cow<'_, Hmm>,
        om: Option<OProfile>,
        opts: &Options,
        scratch: Option<&mut Scratch>,
    ) -> Result<ScanModel> {
        let Some(ev) = hmm.evparams else {
            return Err(Error::Input(format!(
                "model {} has no STATS LOCAL lines",
                hmm.name
            )));
        };
        let (th, missing_cutoff) = match Thresholds::new(opts, &hmm) {
            Ok(th) => (th, None),
            Err(_) => (
                Thresholds::new(&no_cutoffs(opts), &hmm)?,
                opts.cutoff.map(label),
            ),
        };
        let Some(mut om) = om else {
            return Err(Error::Input(format!(
                "model {}: no striped profile",
                hmm.name
            )));
        };
        let filters = Filters::new(&om);
        // What the protein pipeline never reads, dropped (a database is held whole): the
        // Forward parameters as floats (the kernels read them as vectors, `rf4`, `tf4`), and,
        // when the filters run on vectors of their own, the byte and word scores.
        om.rfv = Vec::new();
        om.tfv = Vec::new();
        if filters.vectorized() {
            match scratch {
                Some(s) => s.reclaim(&mut om),
                None => {
                    om.rbv = Vec::new();
                    om.sbv = Vec::new();
                    om.rwv = Vec::new();
                    om.twv = Vec::new();
                }
            }
        }
        let (m, k) = (hmm.m, hmm.alphabet.k());
        let (name, acc, desc, compo) = match hmm {
            Cow::Owned(h) => (h.name, h.acc, h.desc, h.compo),
            Cow::Borrowed(h) => (
                h.name.clone(),
                h.acc.clone(),
                h.desc.clone(),
                h.compo.clone(),
            ),
        };
        Ok(ScanModel {
            name,
            acc,
            desc,
            m,
            ev,
            th,
            missing_cutoff,
            compo: compo.unwrap_or_else(|| vec![-1.0; k]),
            filters,
            om,
        })
    }

    /// For checks that two loads of a database agree: everything this model holds (names,
    /// parameters, thresholds, composition as bits, profile) and its filters' MSV and Viterbi
    /// scores for each of `seqs` (digital residues, unpadded).
    // public for tests/scan.rs (cache against text); not API
    #[doc(hidden)]
    pub fn fingerprint(&self, seqs: &[Vec<u8>]) -> String {
        let mut f = self.filters.clone();
        let scores: Vec<_> = seqs
            .iter()
            .map(|d| (f.msv(&self.om, d), f.vit(&self.om, d)))
            .collect();
        let compo: Vec<u32> = self.compo.iter().map(|x| x.to_bits()).collect();
        format!(
            "{} {:?} {:?} {} {:?} {:?} {:?} {:?} {:?} {:?}",
            self.name,
            self.acc,
            self.desc,
            self.m,
            self.ev,
            self.th,
            self.missing_cutoff,
            compo,
            self.om,
            scores
        )
    }

    /// Bytes held, roughly: the striped vectors, and the filters' (about as many again as the
    /// byte and word scores).
    fn bytes(&self) -> usize {
        let om = &self.om;
        let words = 2 * (om.m.div_ceil(8) * 8) * (om.abc.kp() + 8);
        let bytes = 2 * om.m.div_ceil(16) * 16 * om.abc.kp();
        16 * (om.rf4.len() + om.tf4.len()) + 2 * (words + bytes)
    }
}

fn label(c: Cutoff) -> &'static str {
    match c {
        Cutoff::Ga => "GA",
        Cutoff::Nc => "NC",
        Cutoff::Tc => "TC",
    }
}

fn no_cutoffs(opts: &Options) -> Options {
    Options {
        cutoff: None,
        ..opts.clone()
    }
}

/// A sequence's hits, counts and failure in one task.
struct ChunkOut {
    /// Per sequence of the task's part of the block.
    hits: Vec<Vec<Hit>>,
    counts: Vec<Counts>,
    /// The sequences before this one were searched against all the task's models; this one
    /// failed (`err`), or it is the end of the part.
    limit: usize,
    err: Option<Error>,
}

/// A thread's workspace: the pipeline's, and the background (whose bias filter is set for
/// each model in turn).
struct Ws {
    work: Work,
    bg: Bg,
}

/// The results of a block of query sequences.
pub struct Scanned {
    /// The first sequences' results, in order: all of them, or those before the one that failed.
    pub results: Vec<QueryResult>,
    /// The failure of the next sequence, `seqs[results.len()]`, which ends the run (hmmscan's
    /// `p7_Fail`) before its results are written.
    pub err: Option<Error>,
}

/// hmmscan's database: every model configured, in file order (or, streamed, read from its cache
/// as each block of queries is searched).
///
/// The database keeps one workspace per thread between calls to [`scan`](Self::scan), and
/// copies a small database's models to keep every thread busy (up to 1 GiB of copies).
///
/// # Examples
///
/// ```
/// use mmhm::pipeline::Options;
/// use mmhm::pipeline::scan::ScanDb;
/// use mmhm::seqfile::read_fasta;
///
/// # let db_path = "tests/data/models/mixed_protein.hmm";
/// # let seq_path = "tests/data/seqs/globins45.fa";
/// let mut db = ScanDb::read(db_path, &Options::default())?;
/// assert_eq!(db.len(), 8);
/// let seqs = read_fasta(seq_path, db.alphabet)?;
/// let out = db.scan(&seqs[..2]); // a block of two query sequences
/// assert!(out.err.is_none());
/// assert_eq!(out.results[0].hits.hits[0].name, "globins4"); // the target is a model
/// # Ok::<(), mmhm::Error>(())
/// ```
pub struct ScanDb {
    /// The models' alphabet.
    pub alphabet: Alphabet,
    /// `sets[0]` is the database; more sets are copies of it, made for a small database.
    /// Empty when streamed.
    sets: Vec<Vec<ScanModel>>,
    /// The thresholds applied once all models are seen (`p7_tophits_Threshold`): the options',
    /// or with `--cut_*`, none (each hit was flagged by its own model's cutoffs).
    base: Thresholds,
    seed: u32,
    pool: Mutex<Vec<Ws>>,
    /// The cache the models are read from, when they aren't held.
    streamed: Option<Box<stream::Source>>,
}

/// Models read and configured at a time when loading.
const LOAD_BATCH: usize = 512;

/// Runs of models per thread in a block (tasks; Pfam-A x 2,000 ORFs on 16 threads: 8.9 s with
/// 8, 5.3 s with 32, 5.9 s with 128).
const TASKS_PER_THREAD: usize = 32;

/// Copies of a small database are made only while they all fit in this many bytes.
const COPY_BYTES: usize = 1 << 30;

impl ScanDb {
    /// A database of `models`, all of alphabet `alphabet` (not checked), configured with `opts`.
    ///
    /// # Errors
    ///
    /// [`Error::Input`] when `models` is empty.
    pub fn new(models: Vec<ScanModel>, alphabet: Alphabet, opts: &Options) -> Result<ScanDb> {
        let Some(first) = models.first() else {
            return Err(Error::Input("no models".into()));
        };
        let mut base = first.th.clone();
        if opts.cutoff.is_some() {
            // p7_pipeline_Create: every threshold set to 0 and by score; the model's own are
            // applied as its hits are found
            base.use_bit_cutoffs = true;
            (base.rep, base.domrep, base.inc, base.incdom) = (
                Thresh::T(0.0),
                Thresh::T(0.0),
                Thresh::T(0.0),
                Thresh::T(0.0),
            );
        } else {
            let o = no_cutoffs(opts);
            (base.rep, base.domrep, base.inc, base.incdom) = (o.rep, o.domrep, o.inc, o.incdom);
            base.use_bit_cutoffs = false;
        }
        Ok(ScanDb {
            alphabet,
            sets: vec![models],
            base,
            seed: opts.seed,
            pool: Mutex::new(Vec::new()),
            streamed: None,
        })
    }

    /// Reads every model of a HMMER3 text file and configures it, in batches parsed and
    /// configured in parallel on rayon's pool.
    ///
    /// # Errors
    ///
    /// [`Error::Input`] (its message starting with `path`) when the file can't be opened or has
    /// a format error anywhere, has no models, or has models of more than one alphabet (as
    /// hmmpress fails), or when a model has no E-value parameters.
    pub fn read(path: &str, opts: &Options) -> Result<ScanDb> {
        let ctx = |e: Error| Error::Input(format!("{path}: {e}"));
        let mut reader = HmmReader::open(path).map_err(ctx)?;
        let mut models: Vec<ScanModel> = Vec::new();
        let mut abc = None;
        // a thread reads the file a batch ahead (and parses each batch on the pool) while the
        // batch before is configured on the pool
        let (tx, rx) = std::sync::mpsc::sync_channel::<Result<Vec<Hmm>>>(1);
        std::thread::scope(|s| {
            s.spawn(move || {
                loop {
                    let mut batch = Vec::new();
                    let r = reader.read_batch(LOAD_BATCH, &mut batch);
                    let end = batch.is_empty();
                    if !end && tx.send(Ok(batch)).is_err() {
                        return;
                    }
                    if let Err(e) = r {
                        let _ = tx.send(Err(e));
                        return;
                    }
                    if end {
                        return;
                    }
                }
            });
            for batch in rx {
                let batch = batch.map_err(ctx)?;
                let a = *abc.get_or_insert(batch[0].alphabet);
                if batch.iter().any(|h| h.alphabet != a) {
                    return Err(Error::Input(format!(
                        "HMM file {path} contains different alphabets"
                    )));
                }
                let conf: Vec<ScanModel> = batch
                    .into_par_iter()
                    .map(|h| ScanModel::configure(Cow::Owned(h), opts))
                    .collect::<Result<_>>()?;
                models.extend(conf);
            }
            Ok(())
        })?;
        let Some(abc) = abc else {
            return Err(Error::Input(format!("{path}: no models")));
        };
        ScanDb::new(models, abc, opts)
    }

    /// [`read`](Self::read), or with `use_cache` from the database's cache ([`crate::press`])
    /// when it is fresh.
    ///
    /// From a cache, the striped profiles are taken as they are (only the filters' own vectors
    /// are built), or for a cache without them, its models configured. A cache that is out of
    /// date, cut short or damaged anywhere is not used: the text is parsed, and the second value
    /// says so ([`LoadedFrom::StaleCache`]). A cache of more than 512 MiB is streamed rather
    /// than held, as the `MMHM_SCAN_STREAM` environment variable allows
    /// ([`Streaming::from_env`]).
    ///
    /// # Errors
    ///
    /// As [`read`](Self::read) when the text is parsed; from a fresh cache, [`Error::Input`]
    /// when a model has no E-value parameters.
    pub fn open(path: &str, opts: &Options, use_cache: bool) -> Result<(ScanDb, LoadedFrom)> {
        ScanDb::open_with(path, opts, use_cache, Streaming::from_env())
    }

    /// [`open`](Self::open), streaming the cache as `streaming` says.
    ///
    /// # Errors
    ///
    /// As [`open`](Self::open).
    pub fn open_with(
        path: &str,
        opts: &Options,
        use_cache: bool,
        streaming: Streaming,
    ) -> Result<(ScanDb, LoadedFrom)> {
        let mut from = LoadedFrom::Text;
        if use_cache {
            match CacheFile::open(path) {
                Opened::Missing => {}
                Opened::Stale => from = LoadedFrom::StaleCache,
                Opened::Fresh(c) => {
                    let got = match streaming.batch_bytes(&c) {
                        Some(b) => stream::open(c, opts, b),
                        None => ScanDb::from_cache(c, opts),
                    };
                    match got {
                        Some(db) => return Ok((db?, LoadedFrom::Cache)),
                        None => from = LoadedFrom::StaleCache,
                    }
                }
            }
        }
        Ok((ScanDb::read(path, opts)?, from))
    }

    /// Every model of a fresh cache, configured; `None` if any record is damaged.
    fn from_cache(c: CacheFile, opts: &Options) -> Option<Result<ScanDb>> {
        let (abc, striped) = (c.alphabet, c.striped);
        // (a task's scratch buffers serve each model in turn)
        let got = press::read_cache_with(c, Scratch::default, |s, r| {
            let (hmm, om) = press::decode(r, !striped, striped, s)?;
            if hmm.alphabet != abc {
                return Err(Error::Input("alphabets differ".into()));
            }
            Ok(match om {
                Some(om) => ScanModel::with_profile(Cow::Owned(hmm), Some(om), opts, Some(s)),
                None => ScanModel::configure(Cow::Owned(hmm), opts),
            })
        })?;
        // (a model that can't be configured fails as it would from the text)
        Some(
            got.into_iter()
                .collect::<Result<Vec<_>>>()
                .and_then(|models| ScanDb::new(models, abc, opts)),
        )
    }

    /// The models, in file order (none when streamed: they are read as they are searched).
    pub fn models(&self) -> &[ScanModel] {
        &self.sets[0]
    }

    /// The number of models (Z, unless `-Z` sets it).
    pub fn len(&self) -> usize {
        match &self.streamed {
            Some(s) => s.len(),
            None => self.sets[0].len(),
        }
    }

    /// Whether the database has no models (never true: [`new`](Self::new) refuses that).
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Whether the models are read from the cache for each block rather than held.
    pub fn streamed(&self) -> bool {
        self.streamed.is_some()
    }

    /// The blocks of queries to search at a time, if the database wants larger ones than the
    /// caller's (sequences, residues): a streamed one reads the cache once for each block.
    pub fn block_size(&self) -> Option<(usize, usize)> {
        self.streamed
            .as_ref()
            .map(|_| (stream::BLOCK_SEQS, stream::BLOCK_RES))
    }

    /// How many copies of the database the block is split over: one, unless there are too
    /// few models to keep every thread busy and copies are cheap.
    fn copies_wanted(&self, nt: usize, nq: usize) -> usize {
        let nm = self.len();
        let want_tasks = nt * 4;
        if nt == 1 || nq < 2 || nm >= want_tasks {
            return 1;
        }
        let bytes: usize = self.sets[0]
            .iter()
            .map(ScanModel::bytes)
            .sum::<usize>()
            .max(1);
        want_tasks
            .div_ceil(nm)
            .min(nq)
            .min(nt)
            .min((COPY_BYTES / bytes).max(1))
    }

    /// Searches each of `seqs` against every model, on the current rayon pool: a
    /// [`QueryResult`] per sequence, in order, up to the first that fails ([`Scanned`]).
    ///
    /// A sequence fails, as hmmscan stops, when it is longer than 100,000 residues, when it
    /// passes the bias filter of a model without the cutoffs asked for (`--cut_*`), or when a
    /// numerical overflow happens where HMMER aborts.
    ///
    /// # Panics
    ///
    /// If an earlier scan of this database panicked while holding its workspace pool.
    pub fn scan(&mut self, seqs: &[Seq]) -> Scanned {
        let nq = seqs.len();
        if nq == 0 {
            return Scanned {
                results: Vec::new(),
                err: None,
            };
        }
        if let Some(src) = &self.streamed {
            return stream::scan(self, src, seqs);
        }
        let nt = rayon::current_num_threads();
        let ncopies = self.copies_wanted(nt, nq);
        while self.sets.len() < ncopies {
            let c = self.sets[0].clone();
            self.sets.push(c);
        }
        // the block's parts, one per copy
        let part = nq.div_ceil(ncopies);
        let parts: Vec<std::ops::Range<usize>> = (0..nq)
            .step_by(part)
            .map(|s| s..(s + part).min(nq))
            .collect();
        // each copy's models cut into runs of about equal nodes, many per thread: the work
        // isn't the nodes (models with many hits cost more), and idle threads steal runs
        let nchunks = if nt == 1 {
            1
        } else {
            (nt * TASKS_PER_THREAD).div_ceil(parts.len())
        };
        let sizes: Vec<usize> = self.sets[0].iter().map(|sm| sm.m).collect();
        let bounds = chunk_bounds(&sizes, nchunks);

        let mut tasks: Vec<(usize, usize, &mut [ScanModel], &[Seq])> = Vec::new();
        for (c, set) in self.sets.iter_mut().take(parts.len()).enumerate() {
            let mut rest: &mut [ScanModel] = set;
            let mut at = 0;
            for &end in &bounds {
                let (chunk, r) = rest.split_at_mut(end - at);
                tasks.push((c, at, chunk, &seqs[parts[c].clone()]));
                rest = r;
                at = end;
            }
        }
        let (base, pool, abc, seed) = (&self.base, &self.pool, self.alphabet, self.seed);
        let run = |(c, first, models, part): (usize, usize, &mut [ScanModel], &[Seq])| {
            let mut ws = pool.lock().unwrap().pop().unwrap_or_else(|| Ws {
                work: Work::new(seed),
                bg: Bg::new(abc),
            });
            let out = run_chunk(models, first, part, &mut ws, base);
            pool.lock().unwrap().push(ws);
            (c, out)
        };
        let outs: Vec<(usize, ChunkOut)> = if nt == 1 || tasks.len() == 1 {
            tasks.into_iter().map(run).collect()
        } else {
            tasks.into_par_iter().map(run).collect()
        };

        // join each part's tasks (in model order), up to the first failure
        let mut by_part: Vec<Vec<ChunkOut>> = (0..parts.len()).map(|_| Vec::new()).collect();
        for (c, o) in outs {
            by_part[c].push(o);
        }
        let mut results = Vec::with_capacity(nq);
        for chunks in &mut by_part {
            let limit = chunks.iter().map(|o| o.limit).min().unwrap_or(0);
            let done: Vec<(Vec<Hit>, Counts)> = (0..limit)
                .map(|k| {
                    let mut hits = Vec::new();
                    let mut cnt = Counts::default();
                    for o in chunks.iter_mut() {
                        hits.append(&mut o.hits[k]);
                        add_counts(&mut cnt, &o.counts[k]);
                    }
                    (hits, cnt)
                })
                .collect();
            results.extend(
                done.into_par_iter()
                    .map(|(hits, cnt)| finish(base, hits, cnt))
                    .collect::<Vec<_>>(),
            );
            if let Some(o) = chunks
                .iter_mut()
                .find(|o| o.limit == limit && o.err.is_some())
            {
                return Scanned {
                    results,
                    err: o.err.take(),
                };
            }
        }
        Scanned { results, err: None }
    }
}

/// Ends of `n` (at most one per model) runs of consecutive models with about the same number
/// of nodes each; `sizes` are the models' nodes.
fn chunk_bounds(sizes: &[usize], n: usize) -> Vec<usize> {
    let nm = sizes.len();
    let n = n.clamp(1, nm.max(1));
    let total: usize = sizes.iter().sum();
    let mut bounds = Vec::with_capacity(n);
    let mut acc = 0;
    for (i, &m) in sizes.iter().enumerate() {
        acc += m;
        // the end of run j comes once (j + 1) / n of the nodes are in, or when there are only
        // as many models left as runs
        let j = bounds.len();
        if j + 1 < n && (acc * n >= (j + 1) * total || nm - (i + 1) == n - (j + 1)) {
            bounds.push(i + 1);
        }
    }
    bounds.push(nm);
    bounds
}

fn add_counts(a: &mut Counts, b: &Counts) {
    a.nseqs += b.nseqs;
    a.nres += b.nres;
    a.n_past_msv += b.n_past_msv;
    a.n_past_bias += b.n_past_bias;
    a.n_past_vit += b.n_past_vit;
    a.n_past_fwd += b.n_past_fwd;
}

/// One task: models `first..` (`models`) against every sequence of `seqs`, model by model. A
/// sequence that fails is not searched further; neither are those after it (hmmscan would
/// never reach them), but those before it are, as they may come first.
fn run_chunk(
    models: &mut [ScanModel],
    first: usize,
    seqs: &[Seq],
    ws: &mut Ws,
    base: &Thresholds,
) -> ChunkOut {
    let nq = seqs.len();
    let w = &mut ws.work;
    w.counts.clear();
    w.counts.resize(nq.max(1), Counts::default());
    let mut hits: Vec<Vec<Hit>> = (0..nq).map(|_| Vec::new()).collect();
    let (limit, err) = search_models(models, first, seqs, ws, base, |k, h| hits[k].push(h));
    ChunkOut {
        hits,
        counts: std::mem::take(&mut ws.work.counts),
        limit,
        err,
    }
}

/// [`run_chunk`]'s search: each hit goes to `found` with its sequence's place in `seqs` (a
/// model's hits in turn, so a sequence's come in model order), the stage counts to
/// `ws.work.counts` (sized for `seqs` by the caller). Returns the place of the sequence that
/// failed and its failure, or `seqs.len()`.
fn search_models(
    models: &mut [ScanModel],
    first: usize,
    seqs: &[Seq],
    ws: &mut Ws,
    base: &Thresholds,
    mut found: impl FnMut(usize, Hit),
) -> (usize, Option<Error>) {
    let w = &mut ws.work;
    w.hits.clear();
    w.hit_k.clear();
    let (mut limit, mut err) = (seqs.len(), None);
    for (i, sm) in models.iter_mut().enumerate() {
        if limit == 0 {
            break;
        }
        // p7_pli_NewModel
        if base.do_biasfilter {
            ws.bg.set_filter(sm.m, &sm.compo);
        }
        let mut model = Model {
            om: &mut sm.om,
            filters: &mut sm.filters,
            bg: &mut ws.bg,
            ev: sm.ev,
            th: &sm.th,
            name: &sm.name,
            m: sm.m,
            scan: Some(ScanSide {
                idx: first + i,
                acc: sm.acc.as_deref(),
                desc: sm.desc.as_deref(),
                missing_cutoff: sm.missing_cutoff,
            }),
        };
        let r = model.add_all(w, &seqs[..limit], 0);
        for (h, k) in w.hits.drain(..).zip(w.hit_k.drain(..)) {
            found(k, h);
        }
        if let Err((k, e)) = r {
            limit = k;
            err = Some(e);
        }
    }
    (limit, err)
}

/// Scans `seqs` against `models` on the current rayon pool: hmmscan, as [`ScanDb::scan`] for a
/// database made of them.
///
/// # Errors
///
/// [`Error::Input`] when `models` is empty or a model has no E-value parameters. A sequence
/// that fails is not an error here: it ends [`Scanned::results`] and is in [`Scanned::err`].
///
/// # Examples
///
/// ```
/// use mmhm::HmmReader;
/// use mmhm::pipeline::Options;
/// use mmhm::pipeline::scan::scan;
/// use mmhm::seqfile::read_fasta;
///
/// # let db_path = "tests/data/models/mixed_protein.hmm";
/// # let seq_path = "tests/data/seqs/globins45.fa";
/// let models = HmmReader::open(db_path)?.read_all()?; // 8 models
/// let seqs = read_fasta(seq_path, models[0].alphabet)?;
/// let out = scan(&models, &seqs[..1], &Options::default())?; // MYG_ESCGI
/// assert!(out.err.is_none());
/// let res = &out.results[0];
/// assert_eq!(res.z, 8.0); // Z: the models searched
/// let top = &res.hits.hits[0];
/// assert_eq!(top.name, "globins4");
/// assert_eq!(format!("{:.1e}", top.lnp.exp() * res.z), "1.6e-67");
/// # Ok::<(), mmhm::Error>(())
/// ```
pub fn scan(models: &[Hmm], seqs: &[Seq], opts: &Options) -> Result<Scanned> {
    let conf: Vec<ScanModel> = models
        .par_iter()
        .map(|h| ScanModel::new(h, opts))
        .collect::<Result<_>>()?;
    let abc = models
        .first()
        .ok_or_else(|| Error::Input("no models".into()))?
        .alphabet;
    let mut db = ScanDb::new(conf, abc, opts)?;
    Ok(db.scan(seqs))
}

#[cfg(test)]
mod tests {
    use super::chunk_bounds;

    /// Regression (2026-12-09): with nearly as many runs asked for as models, the guard that
    /// kept a model for each run left blocked every cut after the first model under the
    /// average, and all 248 models of a Pfam part ran as one task on one thread (29.5 s
    /// instead of 4 s at --cpu 16).
    #[test]
    fn chunk_bounds_gives_the_runs_asked_for() {
        let shapes: [Vec<usize>; 5] = [
            vec![50; 7],
            (1..=248).map(|i| 20 + (i * 37) % 900).collect(),
            vec![10, 2000, 10, 10, 10, 3000, 5],
            vec![5000, 1, 1, 1, 1, 1, 1],
            vec![1, 1, 1, 1, 1, 1, 5000],
        ];
        for sizes in &shapes {
            let nm = sizes.len();
            for n in 1..=nm + 3 {
                let b = chunk_bounds(sizes, n);
                assert_eq!(b.len(), n.min(nm), "{n} runs of {nm} models: {b:?}");
                assert_eq!(*b.last().unwrap(), nm);
                assert!(b[0] > 0 && b.windows(2).all(|w| w[0] < w[1]), "{b:?}");
            }
        }
        // runs of about equal nodes
        assert_eq!(chunk_bounds(&[100; 8], 4), vec![2, 4, 6, 8]);
    }
}
