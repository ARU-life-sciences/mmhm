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

use super::longtarget::{
    Call, Filtered, Generations, Job, LongOptions, LongQuery, Stages, Strands, WINDOW_BATCH, Work,
    pair_windows, remove_duplicates,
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
}

/// What nhmmscan's pipeline statistics count for one query sequence (summed over models).
#[derive(Clone, Copy, Debug, Default)]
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
        Ok(ScanDb { models, o })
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
        self.search_with(seqs, pair_windows())
    }

    /// [`search`](Self::search), with the windows past the fixed point scored in batches for
    /// the paired parser kernels (`batch`), or one at a time (`MMHM_NOPAIR`); the hits are the
    /// same either way.
    pub fn search_with(&self, seqs: &[Seq], batch: bool) -> Vec<Result<ScanResult>> {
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
        let mut order: Vec<usize> = (0..ncalls).filter(|&ci| !lay.dsq(ci).is_empty()).collect();
        order.sort_by_key(|&ci| {
            std::cmp::Reverse(lay.dsq(ci).len() as u64 * self.models[lay.model(ci)].q.hmm.m as u64)
        });
        let done: Vec<(usize, Filtered, bool)> = order
            .par_iter()
            .map_init(
                || None,
                |cache: &mut Option<(usize, usize, Work)>, &ci| {
                    let m = lay.model(ci);
                    let sm = &self.models[m];
                    let ws = work_for(cache, m, 0, || sm.q.work(), |_| {});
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

        // 2. each pair's calls scored in order until its emissions are at their fixed point
        // (with null2 off they never move); the windows after that are scored in step 3
        let npairs = seqs.len() * nm;
        let needs_serial = |p: usize| {
            let sm = &self.models[p % nm];
            sm.q.th.do_null2
                && !sm.gens.is_fixed(0)
                && (0..ns).any(|k| !filtered[p * ns + k].jobs.is_empty())
        };
        let serial: Vec<usize> = (0..npairs).filter(|&p| needs_serial(p)).collect();
        let serial_out: Vec<(usize, PairOut)> = serial
            .par_iter()
            .map(|&p| (p, self.score_pair_serial(p, &lay, &filtered)))
            .collect();
        let mut pairs: Vec<PairOut> = (0..npairs).map(|_| PairOut::new(ns)).collect();
        for (p, o) in serial_out {
            pairs[p] = o;
        }
        for (p, po) in pairs.iter_mut().enumerate() {
            if serial.binary_search(&p).is_err() {
                for k in 0..ns {
                    if !filtered[p * ns + k].jobs.is_empty() {
                        po.deferred.push((k, 0));
                    }
                }
            }
        }

        // 3. the remaining windows, in batches of one model at one generation
        let mut groups: std::collections::BTreeMap<(usize, usize), Vec<(usize, usize)>> =
            Default::default();
        for (p, po) in pairs.iter().enumerate() {
            if po.err.is_some() {
                continue;
            }
            for &(k, g) in &po.deferred {
                let ci = p * ns + k;
                let v = groups.entry((p % nm, g)).or_default();
                v.extend((0..filtered[ci].jobs.len()).map(|j| (ci, j)));
            }
        }
        let bsz = if batch { WINDOW_BATCH } else { 1 };
        let tasks: Vec<Batch> = groups
            .iter()
            .flat_map(|(&(m, g), v)| v.chunks(bsz).map(move |c| (m, g, c)))
            .collect();
        let scored: Vec<Result<Vec<WinOut>>> = tasks
            .par_iter()
            .map_init(
                || None,
                |cache: &mut Option<(usize, usize, Work)>, &(m, g, chunk)| {
                    let sm = &self.models[m];
                    let gn = sm.gens.at(g);
                    let ws = work_for(cache, m, g, || sm.q.work(), |ws| ws.om.set_rfv(gn.rfv));
                    let calls: Vec<Call> = chunk.iter().map(|&(ci, _)| lay.call(ci)).collect();
                    let wins: Vec<(&Call, &[u8], &Job)> = chunk
                        .iter()
                        .zip(&calls)
                        .map(|(&(ci, j), c)| (c, lay.dsq(ci), &filtered[ci].jobs[j]))
                        .collect();
                    let mut out = Vec::with_capacity(wins.len());
                    if batch {
                        sm.q.score_windows(ws, gn, seqs, &wins, &mut out)?;
                    } else {
                        for (c, dsq, job) in wins {
                            let mut hits = Vec::new();
                            let pass = sm.q.score_window(ws, gn, seqs, c, dsq, job, &mut hits)?;
                            out.push((hits, pass));
                        }
                    }
                    Ok(out)
                },
            )
            .collect();
        // every window's hits, by call and job, or the error its batch failed with
        let mut win: Vec<Vec<Option<WinOut>>> =
            filtered.iter().map(|f| vec![None; f.jobs.len()]).collect();
        for ((_, _, chunk), r) in tasks.iter().zip(scored) {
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
                    if po.deferred.iter().any(|&(kk, _)| kk == k) {
                        // what score_call counts: a window that passed Forward has its overlap
                        // with the one before it taken off, if that one passed too
                        let mut prev_pass = false;
                        for (j, w) in win[ci].iter_mut().enumerate() {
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

    /// One pair's calls scored in order (`score_call`) while its emissions are not at their
    /// fixed point; the calls after that are left for the batches.
    fn score_pair_serial(&self, p: usize, lay: &Layout, filtered: &[Filtered]) -> PairOut {
        let ns = lay.strands.len();
        let sm = &self.models[p % lay.nm];
        let mut po = PairOut::new(ns);
        let mut ws: Option<Work> = None;
        let mut g = 0;
        for k in 0..ns {
            let ci = p * ns + k;
            let f = &filtered[ci];
            if f.jobs.is_empty() {
                continue;
            }
            if !sm.gens.is_fixed(g) {
                let ws = ws.get_or_insert_with(|| sm.q.work());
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
            } else {
                po.deferred.push((k, g));
            }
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

/// One window's hits, and whether it passed Forward.
type WinOut = (Vec<Hit>, bool);

/// A batch of windows of one model at one generation: (model, generation, (call, job)s).
type Batch<'t> = (usize, usize, &'t [(usize, usize)]);

/// One (sequence, model) pair's scoring: hits per strand from the calls scored in order,
/// the calls left for the batches (strand, generation), and its first error.
struct PairOut {
    hits: Vec<Vec<Hit>>,
    deferred: Vec<(usize, usize)>,
    past_fwd: u64,
    err: Option<Error>,
}

impl PairOut {
    fn new(ns: usize) -> PairOut {
        PairOut {
            hits: vec![Vec::new(); ns],
            deferred: Vec::new(),
            past_fwd: 0,
            err: None,
        }
    }
}

/// The thread's workspace for model `m` at generation `g`: the cached one if it is that,
/// else a new one (the old one dropped first, so that its matrices are the thread's spare).
fn work_for(
    cache: &mut Option<(usize, usize, Work)>,
    m: usize,
    g: usize,
    make: impl FnOnce() -> Work,
    prep: impl FnOnce(&mut Work),
) -> &mut Work {
    if cache
        .as_ref()
        .is_none_or(|(cm, cg, _)| (*cm, *cg) != (m, g))
    {
        *cache = None;
        let mut ws = make();
        prep(&mut ws);
        *cache = Some((m, g, ws));
    }
    &mut cache.as_mut().unwrap().2
}
