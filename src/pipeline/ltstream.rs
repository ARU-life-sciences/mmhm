//! nhmmer over a target read a segment at a time, for every query of a batch at once.
//!
//! [`nhmmer_stream`] searches several DNA models against a FASTA file, reading the file once,
//! and gives each model's [`LongResult`] as [`nhmmer`](super::longtarget::nhmmer) on the whole
//! file would. This is how `mmhm nhmmer` searches a genome.
//!
//! nhmmer reads a target sequence in blocks (`esl_sqio_ReadWindow`): new residues
//! `jB+1 ..= (j+1)B` with up to `max_length` residues of the previous block before them. The
//! new-residue ranges don't depend on the query, so the target is cut into segments of whole
//! blocks (with the tail of the previous segment's sequence kept as context), and each query
//! makes its own blocks of each segment exactly as it makes them of whole sequences. Every
//! block's filters, then every query's Forward and domain definition, run on the thread pool;
//! hits come out in each query's block order, so the results are those of
//! [`nhmmer`](super::longtarget::nhmmer) on the whole target, with the memory of a few segments
//! instead of the genome. The bottom strand of a segment is complemented once, for every query.
//!
//! # Examples
//!
//! ```
//! use mmhm::HmmReader;
//! use mmhm::pipeline::longtarget::LongOptions;
//! use mmhm::pipeline::ltstream::nhmmer_stream;
//!
//! # let (db_path, target) = ("tests/data/models/MADE1.hmm", "tests/data/seqs/scan_query.fa");
//! let hmms = HmmReader::open(db_path)?.read_all()?; // one model
//! let res = nhmmer_stream(&hmms, target, hmms[0].alphabet, &LongOptions::default())?;
//! let made1 = res.into_iter().next().unwrap()?; // MADE1's result
//! assert_eq!(made1.counts.nseqs, 8);
//! assert_eq!(made1.counts.nres, 2 * 119_525); // both strands
//! let top = &made1.hits[0]; // the best hit, on a reverse strand: iali > jali
//! assert_eq!(top.name, "humanchr1_frag_piece_b_revcomp"); // the target sequence
//! assert_eq!((top.dcl[0].iali, top.dcl[0].jali), (7611, 7535));
//! assert!(top.reported);
//! # Ok::<(), mmhm::Error>(())
//! ```

use std::sync::{Arc, mpsc};

use rayon::prelude::*;

use super::longtarget::{
    Call, Filtered, Generations, Job, LongCounts, LongOptions, LongQuery, LongResult, MatLender,
    Strands, WINDOW_BATCH, Work, finish, pair_windows,
};
use super::matpool::{MatBudget, MatPool, matrix_need};
use crate::alphabet::Alphabet;
use crate::error::{Error, Result};
use crate::hmm::Hmm;
use crate::seqfile::{Event, FastaStream, Seq};
use crate::tophits::Hit;

/// New residues per segment, in blocks of [`BLOCK_LENGTH`](super::longtarget::BLOCK_LENGTH):
/// what [`nhmmer_stream`] passes to [`nhmmer_segments`].
pub const SEG_BLOCKS: usize = 64;
/// Bytes of FASTA text digitised at a time.
const TEXT: usize = 1 << 22;

/// A stretch of one target sequence: residues `top_off + 1 ..= top_off + top.len()` (1-based),
/// of which those from `new_start` on are new here; the ones before are context, the end of
/// the previous stretch.
// public for crate::cm::search (the Infernal side's segment reader); not API
#[doc(hidden)]
pub struct Piece {
    pub seq: usize,
    pub top_off: usize,
    pub new_start: usize,
    pub top: Vec<u8>,
    /// `top` reverse complemented (empty if only the top strand is searched).
    pub rc: Vec<u8>,
    /// The sequence ends here.
    pub last: bool,
}

impl Piece {
    /// The residues of a block of this stretch, reverse complemented for the bottom strand.
    pub fn block(&self, c: &Call) -> &[u8] {
        let (s, e) = (c.start - 1 - self.top_off, c.end - self.top_off);
        if c.bottom {
            let n = self.top.len();
            &self.rc[n - e..n - s]
        } else {
            &self.top[s..e]
        }
    }
}

/// Whole blocks of one or more sequences.
#[derive(Default)]
// public for crate::cm::search (the Infernal side's segment reader); not API
#[doc(hidden)]
pub struct Segment {
    pub pieces: Vec<Piece>,
    /// Sequences that start in this segment, in order: (name, description).
    pub new_seqs: Vec<(String, String)>,
    /// How far through the target's text the reader had got when it cut this segment
    /// ([`FastaStream::text_read`]).
    pub text_end: u64,
}

/// Cuts a FASTA target into segments.
// public for crate::cm::search (the Infernal side's segment reader); not API
#[doc(hidden)]
pub struct SegmentReader {
    s: FastaStream,
    comp: [u8; 256],
    both: bool,
    block: usize,
    /// New residues per segment, in blocks.
    seg_blocks: usize,
    /// Context kept before a stretch: the longest `max_length` of the batch.
    ctx: usize,
    nseq: usize,
    /// The current sequence, if one is open.
    seq: Option<usize>,
    /// Its residues not yet in a segment, after `cur_ctx` residues of context.
    cur: Vec<u8>,
    cur_off: usize,
    cur_ctx: usize,
    ended: bool,
    eof: bool,
    /// Bytes of FASTA text digitised at a time.
    text: usize,
}

impl SegmentReader {
    /// A reader of `s` in segments of `seg_blocks` blocks of `block` new residues, each with
    /// up to `ctx` residues of context before it, complemented when `strands` asks for the
    /// bottom strand.
    pub fn new(
        s: FastaStream,
        abc: Alphabet,
        block: usize,
        seg_blocks: usize,
        ctx: usize,
        strands: Strands,
    ) -> Self {
        let mut comp = [0u8; 256];
        if abc.is_nucleic() {
            for (x, c) in comp.iter_mut().enumerate().take(abc.kp()) {
                *c = abc.complement(x as u8).unwrap();
            }
        }
        SegmentReader {
            s,
            comp,
            both: strands != Strands::Top,
            block,
            seg_blocks: seg_blocks.max(1),
            ctx,
            nseq: 0,
            seq: None,
            cur: Vec::new(),
            cur_off: 0,
            cur_ctx: 0,
            ended: false,
            eof: false,
            text: TEXT,
        }
    }

    /// Digitises at most `bytes` of FASTA text at a time (default 4 MiB): no more than a few
    /// segments' worth, when they are small, or each segment moves what is left over.
    pub fn text_chunk(mut self, bytes: usize) -> Self {
        self.text = bytes.max(1);
        self
    }

    /// The next segment, or `None` at the end of the target.
    ///
    /// # Errors
    ///
    /// When the target can't be read or has an illegal residue.
    pub fn next_segment(&mut self) -> Result<Option<Segment>> {
        let budget = self.seg_blocks * self.block;
        let mut seg = Segment::default();
        let mut new_res = 0;
        while new_res < budget && !self.eof {
            if self.seq.is_none() {
                self.cur.clear();
                match self.s.next(&mut self.cur, self.text)? {
                    Event::Seq { name, desc } => {
                        seg.new_seqs.push((name, desc));
                        self.seq = Some(self.nseq);
                        self.nseq += 1;
                        (self.cur_off, self.cur_ctx, self.ended) = (0, 0, false);
                    }
                    Event::Eof => {
                        self.eof = true;
                        break;
                    }
                    Event::Residues { .. } => unreachable!("residues outside a record"),
                }
            }
            let want = budget - new_res;
            while !self.ended && self.cur.len() - self.cur_ctx < want {
                match self.s.next(&mut self.cur, self.text)? {
                    Event::Residues { last } => self.ended = last,
                    e => unreachable!("{e:?} inside a record"),
                }
            }
            let avail = self.cur.len() - self.cur_ctx;
            let take = if self.ended {
                avail
            } else {
                want / self.block * self.block
            };
            if take == 0 && !self.ended {
                break;
            }
            let last = self.ended;
            let n = self.cur_ctx + take;
            let top = self.cur[..n].to_vec();
            let rc = if self.both {
                rev_comp(&top, &self.comp)
            } else {
                Vec::new()
            };
            seg.pieces.push(Piece {
                seq: self.seq.unwrap(),
                top_off: self.cur_off,
                new_start: self.cur_off + self.cur_ctx + 1,
                top,
                rc,
                last,
            });
            new_res += take;
            if last {
                self.seq = None;
            } else {
                // the end of this stretch is the next one's context
                let keep_from = n.saturating_sub(self.ctx);
                self.cur.drain(..keep_from);
                self.cur_off += keep_from;
                self.cur_ctx = n - keep_from;
            }
        }
        if seg.pieces.is_empty() && seg.new_seqs.is_empty() {
            return Ok(None);
        }
        seg.text_end = self.s.text_read();
        Ok(Some(seg))
    }
}

/// Reverse complement, in parallel pieces.
fn rev_comp(top: &[u8], comp: &[u8; 256]) -> Vec<u8> {
    const CH: usize = 1 << 20;
    let n = top.len();
    let mut rc = vec![0u8; n];
    rc.par_chunks_mut(CH).enumerate().for_each(|(i, out)| {
        let base = i * CH;
        for (j, o) in out.iter_mut().enumerate() {
            *o = comp[top[n - 1 - (base + j)] as usize];
        }
    });
    rc
}

/// One window's hits, and whether it passed Forward.
type Scored = (Vec<Hit>, bool);

/// One query's progress through the target.
struct QState<'a> {
    q: LongQuery<'a>,
    gens: Generations,
    g0: usize,
    /// Block reading of the current sequence: (sequence, residues read, residues of the last
    /// block with its context), as `calls` keeps them.
    rd: (usize, usize, usize),
    calls: Vec<(usize, Call)>,
    filtered: Vec<Filtered>,
    /// Windows (call, job) scored in any order, after those scored in order.
    rest: Vec<(usize, usize)>,
    hits: Vec<Hit>,
    counts: LongCounts,
    err: Option<Error>,
}

impl<'a> QState<'a> {
    /// This query's blocks of a segment: (piece, block), in nhmmer's order.
    fn make_calls(&mut self, seg: &Segment) {
        self.calls.clear();
        let (ml, b, strands) = (self.q.max_length, self.q.o.block_length, self.q.o.strands);
        for (pi, p) in seg.pieces.iter().enumerate() {
            if self.rd.0 != p.seq {
                self.rd = (p.seq, 0, 0);
            }
            let (mut end, mut prev_n) = (self.rd.1, self.rd.2);
            debug_assert_eq!(end + 1, p.new_start);
            let l = p.top_off + p.top.len();
            while end < l {
                let ctx = if end == 0 { 0 } else { ml.min(prev_n) };
                let read = b.min(l - end);
                let start = end - ctx + 1;
                end += read;
                prev_n = ctx + read;
                for bottom in [false, true] {
                    if (bottom && strands == Strands::Top)
                        || (!bottom && strands == Strands::Bottom)
                    {
                        continue;
                    }
                    let c = Call {
                        seq: p.seq,
                        start,
                        end,
                        ctx,
                        bottom,
                    };
                    self.calls.push((pi, c));
                }
            }
            self.rd.1 = end;
            self.rd.2 = prev_n;
        }
    }

    /// Forward and domain definition, as `nhmmer` does for a whole target, for the blocks it
    /// scores in order: from the first block with windows until the emissions reach their
    /// fixed point. The windows after those (`rest`) don't depend on each other.
    fn score_serial(
        &mut self,
        seg: &Segment,
        meta: &[Seq],
        lender: &Option<Arc<dyn MatLender>>,
    ) -> Result<()> {
        let QState {
            q,
            gens,
            g0,
            calls,
            filtered,
            rest,
            hits,
            counts,
            ..
        } = self;
        for ((_, c), f) in calls.iter().zip(filtered.iter()) {
            counts.nres += c.w() as u64;
            counts.past_msv += f.past_msv;
            counts.past_bias += f.past_bias;
            counts.past_vit = counts.past_vit.wrapping_add(f.past_vit);
        }
        let todo: Vec<usize> = (0..calls.len())
            .filter(|&i| !filtered[i].jobs.is_empty())
            .collect();
        let mut next = 0;
        if q.th.do_null2 && next < todo.len() && !gens.is_fixed(*g0) {
            let mut ws = work(q, lender);
            while next < todo.len() && !gens.is_fixed(*g0) {
                let i = todo[next];
                let (pi, c) = &calls[i];
                let dsq = seg.pieces[*pi].block(c);
                let g = gens.get(*g0);
                let jobs = &filtered[i].jobs;
                let s = q.score_call(&mut ws, g, meta, c, c.seq, dsq, jobs, hits, None)?;
                *g0 += s.rescored as usize;
                counts.past_fwd = counts.past_fwd.wrapping_add(s.past_fwd);
                next += 1;
            }
        }
        gens.get(*g0);
        rest.clear();
        for &i in &todo[next..] {
            rest.extend((0..filtered[i].jobs.len()).map(|j| (i, j)));
        }
        Ok(())
    }

    /// The windows of `rest`, scored, into the hits and the counts (what `score_call` counts:
    /// a window that passed Forward has its overlap with the one before it taken off, if that
    /// one passed too).
    fn add_rest(&mut self, scored: Vec<Result<(Vec<Hit>, bool)>>) {
        let mut prev = (usize::MAX, false);
        for (&(i, j), r) in self.rest.iter().zip(scored) {
            let (h, pass) = match r {
                Ok(x) => x,
                Err(e) => {
                    self.err = Some(e);
                    return;
                }
            };
            self.hits.extend(h);
            if pass {
                let job = &self.filtered[i].jobs[j];
                let ovl = if prev == (i, true) { job.ovl as u64 } else { 0 };
                self.counts.past_fwd = self
                    .counts
                    .past_fwd
                    .wrapping_add(job.len as u64)
                    .wrapping_sub(ovl);
            }
            prev = (i, pass);
        }
    }
}

/// A workspace for `q` whose domain definition borrows its matrices from `lender`, if any.
fn work(q: &LongQuery, lender: &Option<Arc<dyn MatLender>>) -> Work {
    let mut ws = q.work();
    ws.lender = lender.clone();
    ws
}

/// The workspace for query `i`: the cached one if it is that query's, else a new one (the old
/// one dropped first, so that its matrices are the thread's spare for the new one).
fn work_for(cache: &mut Option<(usize, Work)>, i: usize, make: impl FnOnce() -> Work) -> &mut Work {
    if cache.as_ref().is_none_or(|(qi, _)| *qi != i) {
        *cache = None;
        *cache = Some((i, make()));
    }
    &mut cache.as_mut().unwrap().1
}

/// Searches each query against the target file, reading the file once, on the current rayon
/// pool: the results of [`nhmmer`](super::longtarget::nhmmer) for each query, in order (an
/// error for a query that fails), or the error that stopped the target being read.
///
/// The file is FASTA, plain or compressed (gzip, BGZF or zstd; `-` for stdin), read as
/// residues of `abc`. Memory is that of a few segments of the target, not the whole target.
///
/// # Errors
///
/// The outer error when the target can't be opened or read, or has an illegal residue
/// ([`Error::Io`] or [`Error::Input`]). A query that fails (as [`nhmmer`] fails) has its own
/// error in the list and leaves the others' results unchanged.
///
/// [`nhmmer`]: super::longtarget::nhmmer
pub fn nhmmer_stream(
    hmms: &[Hmm],
    target: &str,
    abc: Alphabet,
    o: &LongOptions,
) -> Result<Vec<Result<LongResult>>> {
    let threads = crate::seqfile::decode_threads(rayon::current_num_threads());
    let stream = FastaStream::open_threads(target, abc, threads)?;
    nhmmer_segments(hmms, stream, abc, o, SEG_BLOCKS)
}

/// [`nhmmer_stream`] on an open target, in segments of `seg_blocks` blocks.
///
/// # Errors
///
/// As [`nhmmer_stream`], once the target is open.
pub fn nhmmer_segments(
    hmms: &[Hmm],
    stream: FastaStream,
    abc: Alphabet,
    o: &LongOptions,
    seg_blocks: usize,
) -> Result<Vec<Result<LongResult>>> {
    segments_with(
        hmms,
        stream,
        abc,
        o,
        seg_blocks,
        MatBudget::nhmmer(),
        &mut |_| {},
    )
}

/// [`nhmmer_segments`], calling `done` with how far through the target's text (in bytes, as
/// read from the file) the reader had got when it cut each segment, once every query has
/// searched that segment: for a progress line (the target is read a segment or two ahead of
/// the search).
///
/// # Errors
///
/// As [`nhmmer_stream`], once the target is open.
pub fn nhmmer_segments_progress(
    hmms: &[Hmm],
    stream: FastaStream,
    abc: Alphabet,
    o: &LongOptions,
    seg_blocks: usize,
    done: &mut dyn FnMut(u64),
) -> Result<Vec<Result<LongResult>>> {
    segments_with(hmms, stream, abc, o, seg_blocks, MatBudget::nhmmer(), done)
}

/// [`nhmmer_segments`] with domain definition's matrices shared as `mem` says (`None`: each
/// thread keeps its own), calling `done` as [`nhmmer_segments_progress`] does.
pub(crate) fn segments_with(
    hmms: &[Hmm],
    stream: FastaStream,
    abc: Alphabet,
    o: &LongOptions,
    seg_blocks: usize,
    mem: Option<MatBudget>,
    done: &mut dyn FnMut(u64),
) -> Result<Vec<Result<LongResult>>> {
    let built: Vec<Result<LongQuery>> = hmms.par_iter().map(|h| LongQuery::new(h, o)).collect();
    let mut errs: Vec<Option<Error>> = Vec::with_capacity(hmms.len());
    let mut states: Vec<QState> = Vec::new();
    let mut slot: Vec<Option<usize>> = Vec::with_capacity(hmms.len());
    for b in built {
        match b {
            Ok(q) => {
                slot.push(Some(states.len()));
                errs.push(None);
                let gens = q.generations();
                states.push(QState {
                    q,
                    gens,
                    g0: 0,
                    rd: (usize::MAX, 0, 0),
                    calls: Vec::new(),
                    filtered: Vec::new(),
                    rest: Vec::new(),
                    hits: Vec::new(),
                    counts: LongCounts::default(),
                    err: None,
                });
            }
            Err(e) => {
                slot.push(None);
                errs.push(Some(e));
            }
        }
    }
    let ctx = states.iter().map(|s| s.q.max_length).max().unwrap_or(0);
    // domain definition's matrices, under a budget of sets for a full-length hit of the
    // longest model, shared by the threads
    let unit = states
        .iter()
        .map(|s| matrix_need(s.q.hmm.m, s.q.hmm.m))
        .max();
    let lender = mem.map(|b| MatPool::for_unit(unit.unwrap_or(0), b.sets, b.own));
    let lender = &lender;
    let mut reader = SegmentReader::new(stream, abc, o.block_length, seg_blocks, ctx, o.strands);

    // the next segment is read while this one is searched
    let (tx, rx) = mpsc::sync_channel::<Result<Segment>>(1);
    let mut meta: Vec<Seq> = Vec::new();
    let mut lens: Vec<usize> = Vec::new();
    let mut read_err = None;
    std::thread::scope(|sc| {
        sc.spawn(move || {
            loop {
                match reader.next_segment() {
                    Ok(Some(seg)) => {
                        if tx.send(Ok(seg)).is_err() {
                            return;
                        }
                    }
                    Ok(None) => return,
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        return;
                    }
                }
            }
        });
        for seg in rx {
            let seg = match seg {
                Ok(s) => s,
                Err(e) => {
                    read_err = Some(e);
                    break;
                }
            };
            for (name, desc) in &seg.new_seqs {
                meta.push(Seq {
                    name: name.clone(),
                    desc: desc.clone(),
                    dsq: Vec::new(),
                });
                lens.push(0);
            }
            for p in &seg.pieces {
                if p.last {
                    lens[p.seq] = p.top_off + p.top.len();
                }
            }
            // Every block of every query goes through the filters at once; then each query
            // scores its blocks in order until its emissions are at their fixed point; then
            // every window left, of every query, at once. Tasks are flat lists (no nested
            // parallel loops), so a thread holds one workspace at a time.
            let live: Vec<usize> = (0..states.len())
                .filter(|&i| states[i].err.is_none())
                .collect();
            for &i in &live {
                states[i].make_calls(&seg);
            }
            let tasks: Vec<(usize, usize)> = live
                .iter()
                .flat_map(|&i| (0..states[i].calls.len()).map(move |c| (i, c)))
                .collect();
            let st = &states;
            let filtered: Vec<Filtered> = tasks
                .par_iter()
                .map_init(
                    || None,
                    |cache, &(i, c)| {
                        let ws = work_for(cache, i, || st[i].q.work());
                        let (pi, call) = &st[i].calls[c];
                        st[i].q.filter_call(ws, seg.pieces[*pi].block(call), None)
                    },
                )
                .collect();
            let mut it = filtered.into_iter();
            for &i in &live {
                let n = states[i].calls.len();
                states[i].filtered = it.by_ref().take(n).collect();
            }
            let meta = &meta;
            states
                .par_iter_mut()
                .filter(|s| s.err.is_none())
                .for_each(|s| {
                    if let Err(e) = s.score_serial(&seg, meta, lender) {
                        s.err = Some(e);
                    }
                });
            let live: Vec<usize> = live
                .into_iter()
                .filter(|&i| states[i].err.is_none())
                .collect();
            // in batches of one query's windows, for the paired parser kernels
            // (`MMHM_NOPAIR`: one window at a time)
            let batch = pair_windows();
            let bsz = if batch { WINDOW_BATCH } else { 1 };
            let tasks: Vec<(usize, usize, usize)> = live
                .iter()
                .flat_map(|&i| {
                    let n = states[i].rest.len();
                    (0..n).step_by(bsz).map(move |w| (i, w, (w + bsz).min(n)))
                })
                .collect();
            let st = &states;
            let scored: Vec<Result<Vec<Scored>>> = tasks
                .par_iter()
                .map_init(
                    || None,
                    |cache, &(i, w0, w1)| {
                        let s = &st[i];
                        let g = s.gens.at(s.g0);
                        let ws = work_for(cache, i, || {
                            let mut ws = work(&s.q, lender);
                            ws.om.set_rfv(g.rfv);
                            ws
                        });
                        let wins: Vec<(&Call, &[u8], &Job)> = s.rest[w0..w1]
                            .iter()
                            .map(|&(ci, j)| {
                                let (pi, c) = &s.calls[ci];
                                (c, seg.pieces[*pi].block(c), &s.filtered[ci].jobs[j])
                            })
                            .collect();
                        let mut out = Vec::with_capacity(wins.len());
                        if batch {
                            s.q.score_windows(ws, g, meta, &wins, &mut out)?;
                        } else {
                            for (c, dsq, job) in wins {
                                let mut hits = Vec::new();
                                let pass = s.q.score_window(ws, g, meta, c, dsq, job, &mut hits)?;
                                out.push((hits, pass));
                            }
                        }
                        Ok(out)
                    },
                )
                .collect();
            // back to one result per window; a failed batch ends its query's list there
            // (`add_rest` stops at the first error, and earlier batches are whole)
            let mut it = scored.into_iter();
            for &i in &live {
                let n = states[i].rest.len().div_ceil(bsz);
                let mut part: Vec<Result<Scored>> = Vec::new();
                // every one of this query's batches is taken, even after an error
                for r in it.by_ref().take(n) {
                    if part.last().is_some_and(|x| x.is_err()) {
                        continue;
                    }
                    match r {
                        Ok(v) => part.extend(v.into_iter().map(Ok)),
                        Err(e) => part.push(Err(e)),
                    }
                }
                states[i].add_rest(part);
            }
            done(seg.text_end);
        }
    });
    if let Some(e) = read_err {
        return Err(e);
    }
    let nseqs = meta.len() as u64;
    let mut out_states: Vec<Option<Result<LongResult>>> = states
        .into_par_iter()
        .map(|mut st| {
            if let Some(e) = st.err.take() {
                return Some(Err(e));
            }
            for h in &mut st.hits {
                h.l = lens[h.seqidx];
            }
            st.counts.nseqs = nseqs;
            st.counts.n_hits = st.hits.len() as u64;
            let hits = std::mem::take(&mut st.hits);
            Some(Ok(finish(&st.q, hits, st.counts)))
        })
        .collect();
    let mut out = Vec::with_capacity(hmms.len());
    for (s, e) in slot.into_iter().zip(errs) {
        out.push(match (s, e) {
            (Some(i), _) => out_states[i].take().unwrap(),
            (None, Some(e)) => Err(e),
            (None, None) => unreachable!(),
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::HmmReader;
    use crate::pipeline::longtarget::nhmmer;
    use crate::seqfile::read_fasta;

    fn data(p: &str) -> String {
        format!("{}/tests/data/{p}", env!("CARGO_MANIFEST_DIR"))
    }

    /// A multi-record target cut from the test chromosome: records shorter than, equal to and
    /// longer than a block, an empty one, and lines of several widths.
    fn target(block: usize) -> String {
        let chr = read_fasta(&data("seqs/dna_target.fa"), Alphabet::Dna).unwrap();
        let sym = b"ACGTRYMKSWHBVDN";
        let txt: Vec<u8> = chr[0].dsq.iter().map(|&x| sym[x as usize]).collect();
        let cuts = [
            0,
            block - 1,
            block,
            block + 1,
            0,
            3 * block,
            70_001,
            17,
            2 * block + 5,
            txt.len(),
        ];
        let mut out = String::new();
        let mut at = 0;
        for (i, &n) in cuts.iter().enumerate() {
            let n = n.min(txt.len() - at);
            out += &format!(">s{i} piece {i}\n");
            let w = [60, 80, 1000, 7][i % 4];
            for line in txt[at..at + n].chunks(w) {
                out += std::str::from_utf8(line).unwrap();
                out += "\n";
            }
            at += n;
            if at == txt.len() {
                break;
            }
        }
        out
    }

    /// The streamed search gives what the in-memory one gives, whatever the segment size, the
    /// block size, the strands and the number of threads.
    #[test]
    fn segments_match_the_whole_target() {
        let mut hmms = HmmReader::open(data("models/mixed_dna.hmm"))
            .unwrap()
            .read_all()
            .unwrap();
        hmms.extend(
            HmmReader::open(data("models/MADE1.hmm"))
                .unwrap()
                .read_all()
                .unwrap(),
        );
        let mut checked = 0;
        for (block, strands, max) in [
            (50_000, Strands::Both, false),
            (20_011, Strands::Both, true),
            (20_011, Strands::Top, false),
            (33_333, Strands::Bottom, false),
        ] {
            let text = target(block);
            let seqs = crate::seqfile::parse_fasta(text.as_bytes(), Alphabet::Dna).unwrap();
            let o = LongOptions {
                block_length: block,
                strands,
                max,
                rep: crate::pipeline::Thresh::E(100.0),
                ..LongOptions::default()
            };
            let want: Vec<String> = hmms
                .iter()
                .map(|h| match nhmmer(h, &seqs, &o) {
                    Ok(r) => format!("{r:?}"),
                    Err(e) => e.to_string(),
                })
                .collect();
            assert!(want.iter().any(|w| w.contains("Hit {")), "no hits at all");
            // each thread with its own matrices (nhmmer's default); a budget of two sets
            // with small needs on the threads' own; and none, every window borrowing (the
            // threads take turns with one set)
            let two = MatBudget {
                sets: Some(2.0),
                own: crate::pipeline::matpool::BUDGET_PER_THREAD,
            };
            let none = MatBudget {
                sets: Some(0.0),
                own: 0,
            };
            for (nt, mem) in [(1, None), (4, None), (4, Some(two)), (4, Some(none))] {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(nt)
                    .build()
                    .unwrap();
                for seg_blocks in [1, 2, 3, 64] {
                    let stream = FastaStream::new(
                        Box::new(std::io::Cursor::new(text.clone().into_bytes())),
                        "t",
                        Alphabet::Dna,
                    );
                    // the positions reported as segments are searched: rising, one a
                    // segment, the last at the end of the text
                    let mut at: Vec<u64> = Vec::new();
                    let got: Vec<String> = pool
                        .install(|| {
                            segments_with(
                                &hmms,
                                stream,
                                Alphabet::Dna,
                                &o,
                                seg_blocks,
                                mem,
                                &mut |p| at.push(p),
                            )
                        })
                        .unwrap()
                        .into_iter()
                        .map(|r| match r {
                            Ok(r) => format!("{r:?}"),
                            Err(e) => e.to_string(),
                        })
                        .collect();
                    for (i, (w, g)) in want.iter().zip(&got).enumerate() {
                        assert!(
                            w == g,
                            "block {block} {strands:?} max {max} seg {seg_blocks} nt {nt} \
                             {mem:?}: query {i}"
                        );
                        checked += 1;
                    }
                    assert!(
                        at.windows(2).all(|w| w[0] < w[1])
                            && at.last() == Some(&(text.len() as u64)),
                        "seg {seg_blocks}: {at:?} of {}",
                        text.len()
                    );
                    if seg_blocks == 1 {
                        assert!(at.len() > 2, "{at:?}: the target is one segment");
                    }
                }
            }
        }
        assert_eq!(checked, 4 * 4 * 4 * hmms.len());
    }
}
