//! hmmscan against a pressed database too large to hold (Pfam-A's models take 1.5 GB
//! configured; HMMER reads them from its pressed files one at a time). Its models are read
//! from the cache ([`press`]) a batch at a time for each block of query sequences, the next
//! batch read and configured while the ones before are searched, each run of models dropped
//! once it has been.
//!
//! A block is searched as [`ScanDb::scan`] searches it against the whole database, in tasks of
//! (consecutive models, every sequence of the block), so the results are the same: a
//! sequence's hits are joined in model order, its stage counts summed (in the workspaces,
//! which each task adds to), and a failure ends the sequences from it on (tasks that start
//! after one search no further). Blocks are larger than when the models are held, as each
//! block reads the cache once more.
//!
//! The cache is read once whole when it is opened, each record's checksum checked (and that
//! each model has its E-value parameters), so that a damaged cache still means the text is
//! parsed, with the warning, before any output.

use std::borrow::Cow;
use std::ops::Range;
use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};

use rayon::prelude::*;

use super::{
    ScanDb, ScanModel, Scanned, TASKS_PER_THREAD, Ws, add_counts, chunk_bounds, search_models,
};
use crate::bg::Bg;
use crate::error::{Error, Result};
use crate::pipeline::Options;
use crate::pipeline::search::{Counts, Work, finish};
use crate::press::{self, CacheFile, Scratch};
use crate::seqfile::Seq;
use crate::tophits::Hit;

/// When hmmscan reads a pressed database's models from its cache for each block of queries
/// rather than holding them all ([`ScanDb::open_with`]). Only a cache with striped profiles
/// (as `mmhm hmmpress` writes them) is streamed; a database read from its text is held.
///
/// Streaming holds the models of about two batches of cache records at a time (batches of
/// 32 MiB of records by default) instead of the whole database (Pfam-A's models take 1.5 GB
/// configured), and reads the cache once per block of queries. The results are the same either
/// way.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Streaming {
    /// Hold every model.
    Never,
    /// Stream a cache of more than 512 MiB (Pfam-A's is 2.1 GB).
    Auto,
    /// Stream any cache, in batches of about this many bytes of records (at least one model).
    Always(usize),
}

/// [`Streaming::Auto`] streams a cache larger than this (512 MiB; Pfam-A's is 2.1 GB).
pub const AUTO_BYTES: u64 = 512 << 20;

/// The records read at a time: about this many bytes (two batches are held at once, the one
/// searched and the next).
pub const BATCH_BYTES: usize = 32 << 20;

/// Query sequences searched at a time against a streamed database ...
pub(super) const BLOCK_SEQS: usize = 1 << 14;
/// ... or holding this many residues.
pub(super) const BLOCK_RES: usize = 1 << 22;

impl Streaming {
    /// From `MMHM_SCAN_STREAM`: `never` (or `0`), `always` (or `1`), else
    /// [`Auto`](Self::Auto).
    pub fn from_env() -> Streaming {
        match std::env::var("MMHM_SCAN_STREAM").as_deref() {
            Ok("never" | "0") => Streaming::Never,
            Ok("always" | "1") => Streaming::Always(BATCH_BYTES),
            _ => Streaming::Auto,
        }
    }

    /// The batch size to stream `c` in, or `None` to hold its models.
    pub(super) fn batch_bytes(self, c: &CacheFile) -> Option<usize> {
        if !c.striped || c.len() == 0 {
            return None;
        }
        match self {
            Streaming::Never => None,
            Streaming::Auto => (c.bytes(0, c.len()) > AUTO_BYTES).then_some(BATCH_BYTES),
            Streaming::Always(b) => Some(b),
        }
    }
}

/// A streamed database's cache and its batches of records.
pub(super) struct Source {
    cache: CacheFile,
    batches: Vec<Range<usize>>,
    /// The bytes of models read and not yet searched, at most (two batches).
    budget: u64,
    opts: Options,
}

impl Source {
    pub(super) fn len(&self) -> usize {
        self.cache.len()
    }

    /// Batch `b`'s models, configured (on rayon's pool).
    fn load(&self, b: usize) -> Result<Vec<ScanModel>> {
        load(&self.cache, self.batches[b].clone(), &self.opts)
    }
}

/// Records read at a time by one task of [`press::read_records_with`] for records `r`: enough
/// tasks for every thread, and about 1 MB at most (each worker keeps a buffer that size, and
/// the allocator's per-thread arenas keep it after: 64 of Pfam-A's records to a task, 5 MB,
/// held 210 MB at 16 threads).
fn run_len(c: &CacheFile, r: &Range<usize>) -> usize {
    let per_thread = r.len() / (4 * rayon::current_num_threads());
    let per_mb = (r.len() as u64 * (1 << 20)) / c.bytes(r.start, r.end).max(1);
    per_thread.min(per_mb as usize).clamp(1, 64)
}

/// Records `r` of `c`, configured. A failure means the cache changed since it was checked.
fn load(c: &CacheFile, r: Range<usize>, opts: &Options) -> Result<Vec<ScanModel>> {
    let run = run_len(c, &r);
    press::read_records_with(c, r, run, Scratch::default, |s, rec| {
        let (hmm, om) = press::decode(rec, false, true, s)?;
        ScanModel::with_profile(Cow::Owned(hmm), om, opts, Some(s))
    })
    .ok_or_else(|| {
        Error::Input(
            "the database's cache changed while hmmscan read it; rerun mmhm hmmpress -f".into(),
        )
    })
}

/// The database of fresh cache `c`, streamed in batches of about `batch` bytes; `None` if a
/// record is damaged (the caller parses the text).
pub(super) fn open(c: CacheFile, opts: &Options, batch: usize) -> Option<Result<ScanDb>> {
    let (n, abc) = (c.len(), c.alphabet);
    // what a load of the whole cache would find: damage, models of another alphabet, a model
    // without E-value parameters (the first such fails, as it would held)
    let unconf = press::read_records_with(
        &c,
        0..n,
        run_len(&c, &(0..n)),
        Scratch::default,
        |s, rec| {
            let (hmm, _) = press::decode(rec, false, false, s)?;
            if hmm.alphabet != abc {
                return Err(Error::Input("alphabets differ".into()));
            }
            Ok(hmm.evparams.is_none().then_some(hmm.name))
        },
    )?;
    if let Some(name) = unconf.into_iter().flatten().next() {
        return Some(Err(Error::Input(format!(
            "model {name} has no STATS LOCAL lines"
        ))));
    }
    let mut batches = Vec::new();
    let mut a = 0;
    while a < n {
        let mut b = a + 1;
        while b < n && c.bytes(a, b + 1) <= batch as u64 {
            b += 1;
        }
        batches.push(a..b);
        a = b;
    }
    // the first model sets the thresholds as it does held
    let first = match load(&c, 0..1, opts) {
        Ok(m) => m,
        Err(_) => return None,
    };
    let mut db = match ScanDb::new(first, abc, opts) {
        Ok(db) => db,
        Err(e) => return Some(Err(e)),
    };
    db.sets[0].clear();
    db.streamed = Some(Box::new(Source {
        cache: c,
        batches,
        budget: 2 * batch as u64,
        opts: opts.clone(),
    }));
    Some(Ok(db))
}

/// A task's hits (with their sequence's place), and the place of the sequence it failed at
/// (`err`), or `usize::MAX`.
struct RunOut {
    first: usize,
    hits: Vec<(usize, Hit)>,
    fail: usize,
    err: Option<Error>,
}

/// A workspace's stage counts emptied for a block of `nq` sequences.
fn reset(w: &mut Work, nq: usize) {
    w.counts.clear();
    w.counts.resize(nq.max(1), Counts::default());
}

/// [`ScanDb::scan`] for a streamed database: `seqs` (at least one) against each batch in turn.
/// A batch's runs of models are tasks of their own, started as soon as it is read: no task
/// waits for the batch before to finish (at 16 threads the slowest task of each batch held
/// the others up, 5-12% of the time), but a batch is read only once the models still to be
/// searched leave room for it (`budget`), the reader helping with the search meanwhile.
pub(super) fn scan(db: &ScanDb, src: &Source, seqs: &[Seq]) -> Scanned {
    let nq = seqs.len();
    let nt = rayon::current_num_threads();
    let (base, pool, abc, seed) = (&db.base, &db.pool, db.alphabet, db.seed);
    for ws in pool.lock().unwrap().iter_mut() {
        reset(&mut ws.work, nq);
    }
    let new_ws = || {
        let mut work = Work::new(seed);
        reset(&mut work, nq);
        Ws {
            work,
            bg: Bg::new(abc),
        }
    };
    // the lowest place a task has failed at: tasks that start later search no further (the
    // failing sequence itself still by every model, so that the first in order reports it)
    let cut = AtomicUsize::new(usize::MAX);
    // bytes of the models read and not yet searched
    let held = AtomicU64::new(0);
    let outs: Mutex<Vec<RunOut>> = Mutex::new(Vec::new());
    let mut load_err = None;
    rayon::scope(|s| {
        for (b, r) in src.batches.iter().enumerate() {
            let want = src.cache.bytes(r.start, r.end);
            loop {
                let h = held.load(Ordering::Acquire);
                if h == 0 || h + want <= src.budget {
                    break;
                }
                if rayon::yield_now() != Some(rayon::Yield::Executed) {
                    std::thread::yield_now();
                }
            }
            if cut.load(Ordering::Acquire) == 0 {
                break;
            }
            let models = match src.load(b) {
                Ok(m) => m,
                Err(e) => {
                    load_err = Some(e);
                    break;
                }
            };
            // runs of about equal nodes, many per thread (as held)
            let nchunks = if nt == 1 { 1 } else { nt * TASKS_PER_THREAD };
            let sizes: Vec<usize> = models.iter().map(|sm| sm.m).collect();
            let bounds = chunk_bounds(&sizes, nchunks);
            let mut models = models.into_iter();
            let mut at = 0;
            for &end in &bounds {
                let mut chunk: Vec<ScanModel> = models.by_ref().take(end - at).collect();
                let first = r.start + at;
                let bytes = src.cache.bytes(first, r.start + end);
                held.fetch_add(bytes, Ordering::AcqRel);
                let (held, cut, outs, new_ws) = (&held, &cut, &outs, &new_ws);
                s.spawn(move |_| {
                    let upto = cut.load(Ordering::Acquire).saturating_add(1).min(nq);
                    let mut ws = pool.lock().unwrap().pop().unwrap_or_else(new_ws);
                    let mut hits = Vec::new();
                    let (stop, err) =
                        search_models(&mut chunk, first, &seqs[..upto], &mut ws, base, |k, h| {
                            hits.push((k, h))
                        });
                    pool.lock().unwrap().push(ws);
                    drop(chunk);
                    held.fetch_sub(bytes, Ordering::AcqRel);
                    let fail = match err {
                        Some(_) => {
                            cut.fetch_min(stop, Ordering::AcqRel);
                            stop
                        }
                        None => usize::MAX,
                    };
                    outs.lock().unwrap().push(RunOut {
                        first,
                        hits,
                        fail,
                        err,
                    });
                });
                at = end;
            }
        }
    });
    if let Some(e) = load_err {
        return Scanned {
            results: Vec::new(),
            err: Some(e),
        };
    }
    // in model order: the first failure at the lowest place wins, and only the hits of the
    // sequences before it count (every task searched those, with all its models)
    let mut outs = outs.into_inner().unwrap();
    outs.sort_unstable_by_key(|o| o.first);
    let (mut limit, mut err) = (nq, None);
    for o in &mut outs {
        if o.fail < limit {
            limit = o.fail;
            err = o.err.take();
        }
    }
    let mut hits: Vec<Vec<Hit>> = (0..limit).map(|_| Vec::new()).collect();
    for o in outs {
        for (k, h) in o.hits {
            if k < limit {
                hits[k].push(h);
            }
        }
    }
    let mut counts = vec![Counts::default(); limit];
    for ws in pool.lock().unwrap().iter() {
        for (c, w) in counts.iter_mut().zip(&ws.work.counts) {
            add_counts(c, w);
        }
    }
    let results = hits
        .into_par_iter()
        .zip(counts)
        .map(|(h, c)| finish(base, h, c))
        .collect();
    Scanned { results, err }
}
