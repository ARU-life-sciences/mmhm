//! nhmmscan (`nhmmscan.c`): each query sequence against every DNA/RNA model of a database, on
//! both strands, with nhmmer's long-target pipeline ([`LongQuery`]) and its loops swapped.
//!
//! For each query sequence and each model, in database order, nhmmscan reads the model afresh
//! from the pressed files and runs the whole sequence (not blocks of it) through
//! `p7_Pipeline_LongTarget`: first reverse complemented, then as read. So the profile's
//! Forward emissions start each (sequence, model) pair at generation 0 and drift only between
//! its two strands (see [`super::longtarget`]). Each model's hits get
//! `lnP += log(searched / max_length)` (`searched`: the sequence's length times the strands),
//! and once every model is done, every hit gets `lnP += log(models)`; then come HMMER's sort
//! by model name and position, duplicate removal, sort by E-value and thresholds.
//!
//! What nhmmscan ignores is ignored here too: `--w_length` and `--w_beta` (the window length
//! is the model's `MAXL`), and `-Z` (E-values count models). Under `--max` its F1 is 0.3, not
//! nhmmer's 0.02. HMMER needs the models pressed, which needs unique names and accessions;
//! here they are read from the text file, and duplicate names are handled as HMMER's code
//! would handle them.
//!
//! Every model is held in memory, configured once; the sequences are searched a batch at a
//! time, all of a batch's (sequence, model, strand) filter runs at once, then the scoring,
//! which follows each pair's generations as nhmmscan's serial loop (`--cpu 0`) does, so the
//! hits are the same whatever the number of threads.

use rayon::prelude::*;

use std::sync::{Arc, Condvar, Mutex};

use super::longtarget::{
    Call, DdefMats, Filtered, Gen, Generations, Job, LongOptions, LongQuery, MatLender, Stages,
    Strands, WINDOW_BATCH, Work, pair_windows, remove_duplicates,
};
use super::{Cutoff, Thresholds};
use crate::error::{Error, Result};
use crate::float::{ftz, log};
use crate::hmm::Hmm;
use crate::seqfile::Seq;
use crate::tophits::Hit;

/// One model of the database, configured for the long-target pipeline.
pub struct ScanModel<'a> {
    pub q: LongQuery<'a>,
    gens: Generations,
    /// HMMER's error for a cutoff option the model has no cutoffs for. nhmmscan only notices
    /// when it reads the rest of the profile, once a window of some sequence passes SSV.
    missing_cutoff: Option<String>,
}

/// The database: every model, configured once.
pub struct ScanDb<'a> {
    pub models: Vec<ScanModel<'a>>,
    pub o: LongOptions,
    /// The memory domain definition's matrices may take ([`MatPool`]), as a number of sets
    /// for a full-length hit of the longest model that has windows (a region as long as the
    /// model), and at least 64 MiB a thread; `None` for the default, max(2, threads / 4)
    /// (`MMHM_SCAN_SETS` overrides it). 0 runs the windows that need matrices one at a time.
    pub mem_sets: Option<f64>,
}

/// What nhmmscan's pipeline statistics count for one query sequence (summed over models).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ScanCounts {
    pub nmodels: u64,
    /// Residues searched: the sequence's length times the strands searched.
    pub nres: u64,
    pub past_msv: u64,
    pub past_bias: u64,
    pub past_vit: u64,
    pub past_fwd: u64,
    /// Hits before duplicates are removed.
    pub n_hits: u64,
}

/// The hits of one query sequence against every model, with E-values, duplicates removed
/// (flagged), sorted and thresholded. A hit's `name`, `acc` and `desc` are its model's, and
/// `l` the model's length (the table's `modlen`).
#[derive(Clone, Debug)]
pub struct ScanResult {
    pub hits: Vec<Hit>,
    /// `p7_IS_DUPLICATE` per hit.
    pub dup: Vec<bool>,
    pub nreported: usize,
    pub nincluded: usize,
    pub counts: ScanCounts,
}

/// HMMER's error for models without `MAXL` (nhmmscan checks the first; every one is checked
/// here).
fn no_maxl() -> Error {
    Error::Input(
        "No MAXL field in model(s); is this an old model format?\n\
         nhmmer/hmmscan require HMMER 3.1 models or later."
            .into(),
    )
}

impl<'a> ScanDb<'a> {
    /// Configures every model (on the current rayon pool). `o` as nhmmer's options; see the
    /// module notes for the ones nhmmscan treats differently.
    pub fn new(hmms: &'a [Hmm], o: &LongOptions) -> Result<ScanDb<'a>> {
        let mut o = o.clone();
        o.w_length = None;
        o.w_beta = None;
        o.z = None;
        if o.max {
            // p7_pipeline_Create: --max sets F1 to 0.3 on long targets (nhmmer resets it)
            o.f1 = Some(0.3);
        }
        if hmms.iter().any(|h| h.max_length.is_none()) {
            return Err(no_maxl());
        }
        if let Some(h) = hmms.iter().find(|h| h.alphabet != hmms[0].alphabet) {
            return Err(Error::Input(format!(
                "model {} has a different alphabet from the first model",
                h.name
            )));
        }
        let models = hmms
            .par_iter()
            .map(|h| {
                let missing = o.cutoff.and_then(|c| {
                    let (cut, what) = match c {
                        Cutoff::Ga => (h.cutoffs.ga, "GA"),
                        Cutoff::Nc => (h.cutoffs.nc, "NC"),
                        Cutoff::Tc => (h.cutoffs.tc, "TC"),
                    };
                    cut.is_none()
                        .then(|| format!("{what} bit thresholds unavailable on model {}", h.name))
                });
                let q = if missing.is_some() {
                    let o2 = LongOptions {
                        cutoff: None,
                        ..o.clone()
                    };
                    LongQuery::new(h, &o2)?
                } else {
                    LongQuery::new(h, &o)?
                };
                let gens = q.generations();
                Ok(ScanModel {
                    q,
                    gens,
                    missing_cutoff: missing,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(ScanDb {
            models,
            o,
            mem_sets: None,
        })
    }

    /// The strands searched, in nhmmscan's order: the reverse complement first.
    fn strands(&self) -> &'static [bool] {
        match self.o.strands {
            Strands::Both => &[true, false],
            Strands::Top => &[false],
            Strands::Bottom => &[true],
        }
    }

    /// Searches each sequence against every model, on the current rayon pool: a result per
    /// sequence (an error for one that fails, as nhmmscan would on reaching it).
    pub fn search(&self, seqs: &[Seq]) -> Vec<Result<ScanResult>> {
        let sched = if pair_windows() {
            Sched::Batched
        } else {
            Sched::OneByOne
        };
        self.search_with(seqs, sched)
    }

    /// [`search`](Self::search) with the windows scored as `sched` says; the hits are the
    /// same every way.
    pub fn search_with(&self, seqs: &[Seq], sched: Sched) -> Vec<Result<ScanResult>> {
        let whole = sched == Sched::WholeCalls;
        let batch = sched == Sched::Batched;
        let nm = self.models.len();
        let strands = self.strands();
        let ns = strands.len();

        // the reverse complements, once per sequence
        let rcs: Vec<Vec<u8>> = seqs
            .par_iter()
            .map(|s| {
                if strands.contains(&true) {
                    let abc = self.models.first().map(|m| m.q.hmm.alphabet);
                    match abc {
                        Some(a) => s
                            .dsq
                            .iter()
                            .rev()
                            .map(|&x| a.complement(x).unwrap_or(x))
                            .collect(),
                        None => Vec::new(),
                    }
                } else {
                    Vec::new()
                }
            })
            .collect();
        // call ci = (s * nm + m) * ns + k: sequence s, model m, strand k
        let lay = Layout {
            seqs,
            rcs: &rcs,
            nm,
            strands,
        };
        let ncalls = seqs.len() * nm * ns;

        // 1. the filters of every call, the costliest first
        let live: Vec<usize> = (0..ncalls).filter(|&ci| !lay.dsq(ci).is_empty()).collect();
        let call_cost =
            |&ci: &usize| lay.dsq(ci).len() as u64 * self.models[lay.model(ci)].q.hmm.m as u64;
        let done: Vec<(usize, Filtered, bool)> = costliest_first(&live, call_cost)
            .par_bridge()
            .map_init(
                || None,
                |cache: &mut Option<(usize, State, Work)>, &ci| {
                    let m = lay.model(ci);
                    let sm = &self.models[m];
                    let ws = work_for(cache, m, (0, false), || sm.q.work(), |_| {});
                    if sm.missing_cutoff.is_some() {
                        let mut st = Stages::default();
                        let f = sm.q.filter_call(ws, lay.dsq(ci), Some(&mut st));
                        (ci, f, !st.ssv.is_empty())
                    } else {
                        (ci, sm.q.filter_call(ws, lay.dsq(ci), None), false)
                    }
                },
            )
            .collect();
        let mut filtered: Vec<Filtered> = vec![Filtered::default(); ncalls];
        let mut ssv_hit = vec![false; ncalls];
        for (ci, f, h) in done {
            filtered[ci] = f;
            ssv_hit[ci] = h;
        }

        // domain definition's matrices: a budget of `mem_sets` sets for a full-length hit of
        // the longest model with windows (a region as long as the model, or as its longest
        // window if shorter), and at least BUDGET_PER_THREAD a thread
        let unit = (0..ncalls)
            .map(|ci| {
                let m = self.models[lay.model(ci)].q.hmm.m;
                matrix_need(m, m.min(max_len(&filtered[ci].jobs)))
            })
            .max()
            .unwrap_or(0);
        let threads = rayon::current_num_threads();
        let sets = self.mem_sets.unwrap_or_else(|| {
            std::env::var("MMHM_SCAN_SETS")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or_else(|| default_sets(threads))
        });
        let budget = if sets > 0.0 {
            ((unit as f64 * sets) as u64).max(threads as u64 * BUDGET_PER_THREAD)
        } else {
            0
        };
        let pool = Arc::new(MatPool::new(budget));
        let lender: Arc<dyn MatLender> = pool;

        // 2. Each pair's calls, in order, while its emissions are not at a fixed point (with
        // null2 off they never move): a call's windows one at a time until the first that
        // rescores an envelope. That leaves the profile at the next generation for the rest of
        // the call, and every revert after it installs that generation again (the emissions
        // captured at the call's start don't change), so the windows after it don't depend on
        // each other; they, and the calls once the emissions are fixed, are scored in step 3.
        let npairs = seqs.len() * nm;
        let needs_serial = |p: usize| {
            let sm = &self.models[p % nm];
            (whole || (sm.q.th.do_null2 && !sm.gens.is_fixed(0)))
                && (0..ns).any(|k| !filtered[p * ns + k].jobs.is_empty())
        };
        let serial: Vec<usize> = (0..npairs).filter(|&p| needs_serial(p)).collect();
        let pair_cost = |p: usize| -> u64 {
            (0..ns)
                .map(|k| window_cost(&self.models[p % nm], &filtered[p * ns + k].jobs))
                .sum()
        };
        let serial_out: Vec<(usize, PairOut)> = costliest_first(&serial, |&p| pair_cost(p))
            .par_bridge()
            .map(|&p| {
                (
                    p,
                    self.score_pair_serial(p, &lay, &filtered, whole, &lender),
                )
            })
            .collect();
        let mut pairs: Vec<PairOut> = (0..npairs).map(|_| PairOut::new(ns)).collect();
        for (p, o) in serial_out {
            pairs[p] = o;
        }
        for (p, po) in pairs.iter_mut().enumerate() {
            if serial.binary_search(&p).is_err() {
                for k in 0..ns {
                    if !filtered[p * ns + k].jobs.is_empty() {
                        po.deferred.push(Deferred {
                            k,
                            from: 0,
                            state: (0, false),
                        });
                    }
                }
            }
        }

        // 3. the remaining windows, in batches of one model in one state
        let mut groups: std::collections::BTreeMap<(usize, State), Vec<(usize, usize)>> =
            Default::default();
        for (p, po) in pairs.iter().enumerate() {
            if po.err.is_some() {
                continue;
            }
            for d in &po.deferred {
                let ci = p * ns + d.k;
                let v = groups.entry((p % nm, d.state)).or_default();
                v.extend((d.from..filtered[ci].jobs.len()).map(|j| (ci, j)));
            }
        }
        // up to WINDOW_BATCH windows a batch, fewer for a big model (no more than TASK_COST),
        // so that one model's windows spread over the threads; the costliest batches first
        let bsz = if batch { WINDOW_BATCH } else { 1 };
        let mut tasks: Vec<Batch> = Vec::new();
        for (&(m, st), v) in &groups {
            let sm = &self.models[m];
            let mut rest = &v[..];
            while !rest.is_empty() {
                let mut n = 1;
                let mut cost = window_cost(sm, &[filtered[rest[0].0].jobs[rest[0].1]]);
                while n < rest.len().min(bsz) {
                    let (ci, j) = rest[n];
                    let c = window_cost(sm, &[filtered[ci].jobs[j]]);
                    if cost + c > TASK_COST {
                        break;
                    }
                    cost += c;
                    n += 1;
                }
                tasks.push((m, st, &rest[..n]));
                rest = &rest[n..];
            }
        }
        let ids: Vec<usize> = (0..tasks.len()).collect();
        let task_cost = |&t: &usize| {
            let (m, _, chunk) = tasks[t];
            chunk
                .iter()
                .map(|&(ci, j)| window_cost(&self.models[m], &[filtered[ci].jobs[j]]))
                .sum::<u64>()
        };
        let mut scored: Vec<(usize, Result<Vec<WinOut>>)> = costliest_first(&ids, task_cost)
            .par_bridge()
            .map_init(
                || None,
                |cache: &mut Option<(usize, State, Work)>, &t| {
                    let (m, st, chunk) = tasks[t];
                    let sm = &self.models[m];
                    let gn = gen_state(&sm.gens, st);
                    let new_ws = || {
                        let mut ws = sm.q.work();
                        ws.lender = Some(lender.clone());
                        ws
                    };
                    let ws = work_for(cache, m, st, new_ws, |ws| ws.om.set_rfv(gn.rfv));
                    let calls: Vec<Call> = chunk.iter().map(|&(ci, _)| lay.call(ci)).collect();
                    let wins: Vec<(&Call, &[u8], &Job)> = chunk
                        .iter()
                        .zip(&calls)
                        .map(|(&(ci, j), c)| (c, lay.dsq(ci), &filtered[ci].jobs[j]))
                        .collect();
                    let mut out = Vec::with_capacity(wins.len());
                    let r = if batch {
                        sm.q.score_windows(ws, gn, seqs, &wins, &mut out)
                    } else {
                        wins.iter().try_for_each(|&(c, dsq, job)| {
                            let mut hits = Vec::new();
                            let pass = sm.q.score_window(ws, gn, seqs, c, dsq, job, &mut hits)?;
                            out.push((hits, pass));
                            Ok(())
                        })
                    };
                    (t, r.map(|_| out))
                },
            )
            .collect();
        scored.sort_unstable_by_key(|&(t, _)| t);
        // every window's hits, by call and job, or the error its batch failed with (taken in
        // batch order, whatever order they ran in)
        let mut win: Vec<Vec<Option<WinOut>>> =
            filtered.iter().map(|f| vec![None; f.jobs.len()]).collect();
        for ((_, _, chunk), (_, r)) in tasks.iter().zip(scored) {
            match r {
                Ok(v) => {
                    for (&(ci, j), x) in chunk.iter().zip(v) {
                        win[ci][j] = Some(x);
                    }
                }
                Err(e) => {
                    // (Error isn't Clone: the pairs of the batch get its message)
                    let msg = e.to_string();
                    for &(ci, _) in chunk.iter() {
                        let po = &mut pairs[ci / ns];
                        if po.err.is_none() {
                            po.err = Some(Error::Input(msg.clone()));
                        }
                    }
                }
            }
        }

        // 4. each sequence's hits, model by model, then nhmmscan's post-processing
        let mut out = Vec::with_capacity(seqs.len());
        for (s, sq) in seqs.iter().enumerate() {
            let mut counts = ScanCounts {
                nmodels: nm as u64,
                nres: (sq.dsq.len() * ns) as u64,
                ..ScanCounts::default()
            };
            let mut hits: Vec<Hit> = Vec::new();
            let mut err = None;
            for (m, sm) in self.models.iter().enumerate() {
                let p = s * nm + m;
                if let Some(e) = &sm.missing_cutoff
                    && (0..ns).any(|k| ssv_hit[p * ns + k])
                {
                    err = Some(Error::Input(e.clone()));
                    break;
                }
                let po = &mut pairs[p];
                if let Some(e) = po.err.take() {
                    err = Some(e);
                    break;
                }
                counts.past_fwd = counts.past_fwd.wrapping_add(po.past_fwd);
                let first = hits.len();
                for k in 0..ns {
                    let ci = p * ns + k;
                    let f = &filtered[ci];
                    counts.past_msv += f.past_msv;
                    counts.past_bias += f.past_bias;
                    counts.past_vit = counts.past_vit.wrapping_add(f.past_vit);
                    hits.append(&mut po.hits[k]);
                    if let Some(d) = po.deferred.iter().find(|d| d.k == k) {
                        // what score_call counts: a window that passed Forward has its overlap
                        // with the one before it taken off, if that one passed too
                        let mut prev_pass = po.last_pass[k];
                        for (j, w) in win[ci].iter_mut().enumerate().skip(d.from) {
                            let (h, pass) = w.take().expect("window scored");
                            hits.extend(h);
                            if pass {
                                let job = &f.jobs[j];
                                let ovl = if prev_pass { job.ovl as u64 } else { 0 };
                                counts.past_fwd = counts
                                    .past_fwd
                                    .wrapping_add(job.len as u64)
                                    .wrapping_sub(ovl);
                            }
                            prev_pass = pass;
                        }
                    }
                }
                // serial_loop: lnP += log((float) seq_len / (float) om->max_length)
                let seq_len = (sq.dsq.len() * ns) as i32;
                let adj = log(ftz(seq_len as f32 / sm.q.max_length as i32 as f32) as f64);
                let hmm = sm.q.hmm;
                for h in &mut hits[first..] {
                    h.lnp += adj;
                    h.dcl[0].lnp = h.lnp;
                    h.sortkey = -h.lnp;
                    h.name.clone_from(&hmm.name);
                    h.acc.clone_from(&hmm.acc);
                    h.desc.clone_from(&hmm.desc);
                    h.seqidx = 0;
                    h.l = hmm.m;
                }
            }
            if let Some(e) = err {
                out.push(Err(e));
                continue;
            }
            counts.n_hits = hits.len() as u64;
            out.push(Ok(self.finish(hits, counts)));
        }
        out
    }

    /// One pair's calls in order while its emissions are not at a fixed point: each call's
    /// windows one at a time (`score_call` on one window gives what it gives that window in
    /// the whole call, up to the first rescored envelope) until one rescores an envelope;
    /// the windows after that, and the calls once the emissions are fixed, are left for the
    /// batches, with the state they are to be scored in.
    /// With `whole`, every call is scored whole, in order, and nothing is left. (A pair's
    /// generation moves at most once a call, so it stays below 3: `Generations` holds those.)
    fn score_pair_serial(
        &self,
        p: usize,
        lay: &Layout,
        filtered: &[Filtered],
        whole: bool,
        lender: &Arc<dyn MatLender>,
    ) -> PairOut {
        let sm = &self.models[p % lay.nm];
        let mut ws = sm.q.work();
        ws.lender = Some(lender.clone());
        self.score_pair_in(&mut ws, p, lay, filtered, whole)
    }

    /// [`score_pair_serial`](Self::score_pair_serial) in workspace `ws`.
    fn score_pair_in(
        &self,
        ws: &mut Work,
        p: usize,
        lay: &Layout,
        filtered: &[Filtered],
        whole: bool,
    ) -> PairOut {
        let ns = lay.strands.len();
        let sm = &self.models[p % lay.nm];
        let mut po = PairOut::new(ns);
        let mut g = 0;
        for k in 0..ns {
            let ci = p * ns + k;
            let f = &filtered[ci];
            if f.jobs.is_empty() {
                continue;
            }
            if whole {
                let c = lay.call(ci);
                let r = sm.q.score_call(
                    ws,
                    sm.gens.at(g),
                    lay.seqs,
                    &c,
                    c.seq,
                    lay.dsq(ci),
                    &f.jobs,
                    &mut po.hits[k],
                    None,
                );
                match r {
                    Ok(s) => {
                        g += s.rescored as usize;
                        po.past_fwd = po.past_fwd.wrapping_add(s.past_fwd);
                    }
                    Err(e) => {
                        po.err = Some(e);
                        return po;
                    }
                }
                continue;
            }
            if sm.gens.is_fixed(g) {
                po.deferred.push(Deferred {
                    k,
                    from: 0,
                    state: (g, false),
                });
                continue;
            }
            let c = lay.call(ci);
            let mut rescored = false;
            let mut j = 0;
            while j < f.jobs.len() && !rescored {
                let r = sm.q.score_call(
                    ws,
                    sm.gens.at(g),
                    lay.seqs,
                    &c,
                    c.seq,
                    lay.dsq(ci),
                    &f.jobs[j..=j],
                    &mut po.hits[k],
                    None,
                );
                let s = match r {
                    Ok(s) => s,
                    Err(e) => {
                        po.err = Some(e);
                        return po;
                    }
                };
                // one window: it passed Forward if it counted its length
                let pass = s.past_fwd > 0;
                let ovl = if pass && po.last_pass[k] {
                    f.jobs[j].ovl as u64
                } else {
                    0
                };
                po.past_fwd = po.past_fwd.wrapping_add(s.past_fwd).wrapping_sub(ovl);
                po.last_pass[k] = pass;
                rescored = s.rescored;
                j += 1;
            }
            if j < f.jobs.len() {
                po.deferred.push(Deferred {
                    k,
                    from: j,
                    state: (g, true),
                });
            }
            g += rescored as usize;
        }
        po
    }

    /// nhmmscan's post-processing of one sequence's hits: `lnP += log(models)`, then
    /// `p7_tophits_SortByModelnameAndAlipos`, `p7_tophits_RemoveDuplicates`,
    /// `p7_tophits_SortBySortkey` and `p7_tophits_Threshold`.
    fn finish(&self, hits: Vec<Hit>, counts: ScanCounts) -> ScanResult {
        let adj = log(counts.nmodels as f32 as f64);
        let v: Vec<(Hit, bool)> = hits
            .into_iter()
            .map(|mut h| {
                h.lnp += adj;
                h.dcl[0].lnp = h.lnp;
                h.sortkey = -h.lnp;
                (h, false)
            })
            .collect();
        let use_bit_cutoffs = self.o.cutoff.is_some();

        // by model name, strand (+ first), start, then longer first; `found` keeps the order
        // the hits were found in, which HMMER's sorts (glibc's stable qsort) start from
        let mut found: Vec<usize> = (0..v.len()).collect();
        found.sort_by(|&i, &j| {
            use std::cmp::Ordering::*;
            let (a, b) = (&v[i].0, &v[j].0);
            let key = |h: &Hit| {
                let (s, e) = (h.dcl[0].iali as i64, h.dcl[0].jali as i64);
                if s < e { (1, s, e) } else { (-1, e, s) }
            };
            match a.name.as_bytes().cmp(b.name.as_bytes()) {
                Equal => {}
                o => return o,
            }
            let (ka, kb) = (key(a), key(b));
            if ka.0 != kb.0 {
                return if ka.0 == 1 { Less } else { Greater };
            }
            ka.1.cmp(&kb.1).then(kb.2.cmp(&ka.2))
        });
        let mut slots: Vec<Option<(Hit, bool)>> = v.into_iter().map(Some).collect();
        let mut v: Vec<(Hit, bool)> = found.iter().map(|&i| slots[i].take().unwrap()).collect();
        remove_duplicates(&mut v, use_bit_cutoffs);

        // p7_tophits_SortBySortkey, from the order the hits were found in
        let mut v: Vec<(usize, (Hit, bool))> = found.into_iter().zip(v).collect();
        v.sort_by_key(|(i, _)| *i);
        let mut v: Vec<(Hit, bool)> = v.into_iter().map(|(_, h)| h).collect();
        v.sort_by(|(a, _), (b, _)| {
            use std::cmp::Ordering::*;
            if a.sortkey < b.sortkey {
                return Greater;
            }
            if a.sortkey > b.sortkey {
                return Less;
            }
            match a.name.as_bytes().cmp(b.name.as_bytes()) {
                Equal => {}
                c => return c,
            }
            let dir = |h: &Hit| h.dcl[0].iali < h.dcl[0].jali;
            match (dir(a), dir(b)) {
                (true, false) => Less,
                (false, true) => Greater,
                _ => a.dcl[0].iali.cmp(&b.dcl[0].iali),
            }
        });

        // p7_tophits_Threshold, long targets: E-values are already over the whole search
        if !use_bit_cutoffs && let Some(sm) = self.models.first() {
            let th: &Thresholds = &sm.q.th;
            for (h, dup) in &mut v {
                if !*dup && th.target_reportable(h.score, h.lnp, 1.0) {
                    h.reported = true;
                    h.included = th.target_includable(h.score, h.lnp, 1.0);
                    h.dcl[0].is_reported = h.reported;
                    h.dcl[0].is_included = h.included;
                }
            }
        }
        let nreported = v.iter().filter(|(h, _)| h.reported).count();
        let nincluded = v.iter().filter(|(h, _)| h.included).count();
        let (hits, dup) = v.into_iter().unzip();
        ScanResult {
            hits,
            dup,
            nreported,
            nincluded,
            counts,
        }
    }
}

/// Searches every sequence against every model (on the current rayon pool), giving what
/// nhmmscan's serial loop (`--cpu 0`) gives, whatever the number of threads.
pub fn nhmmscan(hmms: &[Hmm], seqs: &[Seq], o: &LongOptions) -> Result<Vec<ScanResult>> {
    ScanDb::new(hmms, o)?.search(seqs).into_iter().collect()
}

/// Where call `ci = (s * nm + m) * ns + k` is: sequence `s`, model `m`, strand `k` (of
/// `strands`, true for the reverse complement).
struct Layout<'s> {
    seqs: &'s [Seq],
    rcs: &'s [Vec<u8>],
    nm: usize,
    strands: &'static [bool],
}

impl<'s> Layout<'s> {
    fn seq(&self, ci: usize) -> usize {
        ci / (self.nm * self.strands.len())
    }

    fn model(&self, ci: usize) -> usize {
        (ci / self.strands.len()) % self.nm
    }

    fn bottom(&self, ci: usize) -> bool {
        self.strands[ci % self.strands.len()]
    }

    /// The call: the whole sequence, one strand.
    fn call(&self, ci: usize) -> Call {
        let s = self.seq(ci);
        Call {
            seq: s,
            start: 1,
            end: self.seqs[s].dsq.len(),
            ctx: 0,
            bottom: self.bottom(ci),
        }
    }

    /// The residues the call searches.
    fn dsq(&self, ci: usize) -> &'s [u8] {
        let s = self.seq(ci);
        if self.bottom(ci) {
            &self.rcs[s]
        } else {
            &self.seqs[s].dsq
        }
    }
}

/// The most work (window residues times model length) in one batch of windows: a window of a
/// big model is about this much (9,000 residues of an M = 5,800 oatkDB family is 5 x 10^7),
/// a small model's batch stays at WINDOW_BATCH windows.
const TASK_COST: u64 = 1 << 25;

/// The least memory budget for domain definition's matrices, per thread: models of a few
/// hundred nodes (repeats, tRNAs) can have regions many times their length, which shouldn't
/// wait on each other.
const BUDGET_PER_THREAD: u64 = 64 << 20;

/// The default memory budget for domain definition's matrices, in sets for a full-length hit
/// of the longest model ([`ScanDb::mem_sets`]).
fn default_sets(threads: usize) -> f64 {
    (threads / 4).max(2) as f64
}

/// The most the matrices of envelopes rescored together grow in one window's domain
/// definition: a batch holds at most 2^20 DP vectors, about 3 x that in each of its Forward
/// and Backward matrices (`domaindef::longtarget`'s LONG_CELLS).
const ENVM_GROWTH: u64 = 2 * 3 * (1 << 20) * 16;

/// The most domain definition's matrices ([`DdefMats`]) can need for regions of up to
/// `maxlen` residues of a model of `m` nodes: an envelope lies inside its region, so its full
/// Forward and Backward have at most `maxlen + 1` rows; and the envelope batches, which hold
/// several shorter envelopes. (A region lies inside its window, so a window's length bounds
/// it too.)
fn matrix_need(m: usize, maxlen: usize) -> u64 {
    let rows = maxlen as u64 + 1;
    let full = 2 * (rows * 3 * crate::oprofile::nqf(m) as u64 * 16 + rows * 24);
    full + (6 * full).min(ENVM_GROWTH)
}

/// The longest of windows `jobs`.
fn max_len<'j>(jobs: impl IntoIterator<Item = &'j Job>) -> usize {
    jobs.into_iter().map(|j| j.len).max().unwrap_or(0)
}

/// Domain definition's matrices, lent to the threads under a byte budget ([`MatLender`]). A
/// model of thousands of nodes needs about 1 GB of them for one long region, and a thread that
/// has used them would otherwise keep them, so that every thread came to hold that much. Here
/// a window (or a batch of windows), once its regions are known, takes a set, reserving the
/// most it can grow to for its longest region ([`matrix_need`]), and gives it back when its
/// domains are entered; the parser Forward and Backward, the bulk of the work, run outside it.
/// Idle sets count at their size and are freed when a reservation needs the room. A taker
/// waits while the budget is spent by others, but always gets a set when no other is out. The
/// output doesn't depend on which set a window gets, or on when it runs.
struct MatPool {
    budget: u64,
    st: Mutex<PoolState>,
    cv: Condvar,
}

#[derive(Default)]
struct PoolState {
    /// What the lent sets have reserved plus what the idle ones hold.
    counted: u64,
    lent: usize,
    /// Idle sets and their sizes.
    idle: Vec<(DdefMats, u64)>,
}

impl MatPool {
    fn new(budget: u64) -> MatPool {
        MatPool {
            budget,
            st: Mutex::new(PoolState::default()),
            cv: Condvar::new(),
        }
    }

    /// A set for a window or windows needing at most `need` bytes, and what it reserved.
    fn take_bytes(&self, need: u64) -> (DdefMats, u64) {
        let mut s = self.st.lock().unwrap_or_else(|e| e.into_inner());
        loop {
            // the idle set that fits best: the smallest that holds `need`, else the largest
            let pick = (0..s.idle.len())
                .filter(|&i| s.idle[i].1 >= need)
                .min_by_key(|&i| s.idle[i].1)
                .or_else(|| (0..s.idle.len()).max_by_key(|&i| s.idle[i].1));
            let have = pick.map_or(0, |i| s.idle[i].1);
            let reserve = need.max(have);
            let idle_bytes: u64 = s.idle.iter().map(|x| x.1).sum();
            let lent_reserved = s.counted - idle_bytes;
            if s.lent == 0 || lent_reserved + reserve <= self.budget {
                let set = pick.map_or_else(DdefMats::default, |i| s.idle.swap_remove(i).0);
                s.counted = s.counted - have + reserve;
                s.lent += 1;
                trim(&mut s, self.budget);
                return (set, reserve);
            }
            s = self.cv.wait(s).unwrap_or_else(|e| e.into_inner());
        }
    }

    /// Gives back a set that reserved `reserved` bytes.
    fn give_bytes(&self, set: DdefMats, reserved: u64) {
        let bytes = set.bytes();
        let mut s = self.st.lock().unwrap_or_else(|e| e.into_inner());
        s.counted = s.counted + bytes - reserved;
        s.lent -= 1;
        s.idle.push((set, bytes));
        trim(&mut s, self.budget);
        drop(s);
        self.cv.notify_all();
    }
}

impl MatLender for MatPool {
    fn take(&self, m: usize, rows: usize) -> (DdefMats, u64) {
        self.take_bytes(matrix_need(m, rows))
    }

    fn give(&self, set: DdefMats, reserved: u64) {
        self.give_bytes(set, reserved)
    }
}

/// Frees idle sets, the smallest first, while the pool counts more than `budget`.
fn trim(s: &mut PoolState, budget: u64) {
    while s.counted > budget && !s.idle.is_empty() {
        let i = (0..s.idle.len()).min_by_key(|&i| s.idle[i].1).unwrap();
        let (_, b) = s.idle.swap_remove(i);
        s.counted -= b;
    }
}

/// The work in scoring windows `jobs` of model `sm`: residues times model length.
fn window_cost(sm: &ScanModel, jobs: &[Job]) -> u64 {
    jobs.iter().map(|j| j.len as u64).sum::<u64>() * sm.q.hmm.m as u64
}

/// `items` in the order the workers should take them, costliest first: for `par_bridge`,
/// whose workers take one item at a time, in this order (greedy longest-first scheduling;
/// `par_iter` would give one thread a block of the costliest).
fn costliest_first<T>(items: &[T], cost: impl Fn(&T) -> u64) -> std::vec::IntoIter<&T> {
    let mut v: Vec<(u64, &T)> = items.iter().map(|x| (cost(x), x)).collect();
    v.sort_by_key(|&(c, _)| std::cmp::Reverse(c));
    v.into_iter()
        .map(|(_, x)| x)
        .collect::<Vec<_>>()
        .into_iter()
}

/// How [`ScanDb::search_with`] scores the windows that pass the filters.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Sched {
    /// Each (sequence, model) pair's windows one at a time, in order, while its Forward
    /// emissions can still move; the rest in batches for the paired parser kernels.
    Batched,
    /// As `Batched`, but the rest one at a time (`MMHM_NOPAIR`).
    OneByOne,
    /// Every call scored whole, in order (HMMER's order; for tests).
    WholeCalls,
}

/// One window's hits, and whether it passed Forward.
type WinOut = (Vec<Hit>, bool);

/// The state a window is scored in: generation `g` of the Forward emissions, either as a call
/// starts there (`false`: the profile holds generation `g`), or after the call has rescored
/// an envelope (`true`: the profile holds generation `g + 1`, while reverts rebuild it from
/// the emissions captured from generation `g`, giving `g + 1` again).
type State = (usize, bool);

/// The generation a window in state `st` is scored with ([`State`]).
fn gen_state(gens: &Generations, st: State) -> Gen<'_> {
    let g = gens.at(st.0);
    if st.1 {
        Gen {
            rfv: g.next,
            em: g.em,
            next: g.next,
        }
    } else {
        g
    }
}

/// A batch of windows of one model in one state: (model, state, (call, job)s).
type Batch<'t> = (usize, State, &'t [(usize, usize)]);

/// Windows `from..` of strand `k` of a pair, left for the batches, in state `state`.
struct Deferred {
    k: usize,
    from: usize,
    state: State,
}

/// One (sequence, model) pair's scoring: hits per strand from the windows scored in order,
/// whether the last of those passed Forward (for the residue counts), the windows left for
/// the batches, and its first error.
struct PairOut {
    hits: Vec<Vec<Hit>>,
    last_pass: Vec<bool>,
    deferred: Vec<Deferred>,
    past_fwd: u64,
    err: Option<Error>,
}

impl PairOut {
    fn new(ns: usize) -> PairOut {
        PairOut {
            hits: vec![Vec::new(); ns],
            last_pass: vec![false; ns],
            deferred: Vec::new(),
            past_fwd: 0,
            err: None,
        }
    }
}

/// The thread's workspace for model `m` in state `st`: the cached one if it is that, else a
/// new one (the old one dropped first, so that its matrices are the thread's spare).
fn work_for(
    cache: &mut Option<(usize, State, Work)>,
    m: usize,
    st: State,
    make: impl FnOnce() -> Work,
    prep: impl FnOnce(&mut Work),
) -> &mut Work {
    if cache
        .as_ref()
        .is_none_or(|(cm, cs, _)| (*cm, *cs) != (m, st))
    {
        *cache = None;
        let mut ws = make();
        prep(&mut ws);
        *cache = Some((m, st, ws));
    }
    &mut cache.as_mut().unwrap().2
}
