//! hmmsearch (`p7_Pipeline`): one query model against protein (or other short) target
//! sequences.
//!
//! [`search`] runs a whole search on the current rayon pool and [`search_serial`] on the
//! calling thread; [`Searcher`] takes the targets one at a time or a slice at a time, for
//! callers that read them as they go. Each target goes through HMMER's filters (MSV, the
//! composition bias filter, Viterbi, Forward), then Backward, domain definition
//! ([`crate::domaindef`]) and scoring. The result, a [`QueryResult`], is HMMER's sorted and
//! thresholded hit list with its search spaces and filter counts; [`crate::tblout::targets`]
//! and [`crate::tblout::domains`] write it as `--tblout` and `--domtblout`.
//!
//! Targets longer than 100,000 residues are an error, as in HMMER: nhmmer
//! ([`super::longtarget`]) searches long DNA targets.
//!
//! # Examples
//!
//! ```
//! use mmhm::HmmReader;
//! use mmhm::pipeline::Options;
//! use mmhm::pipeline::search::search;
//! use mmhm::seqfile::read_fasta;
//!
//! # let (hmm_path, seq_path) = ("tests/data/models/globins4.hmm", "tests/data/seqs/globins45.fa");
//! let hmm = HmmReader::open(hmm_path)?.read()?.expect("one model");
//! let seqs = read_fasta(seq_path, hmm.alphabet)?;
//! let res = search(&hmm, &seqs, &Options::default())?;
//! for h in res.hits.hits.iter().filter(|h| h.reported) {
//!     let evalue = h.lnp.exp() * res.z;
//!     println!("{} {:.1} bits, E = {evalue:.2e}, {} domain(s)", h.name, h.score, h.nreported);
//! }
//! assert_eq!(res.hits.nreported, 45);
//! # Ok::<(), mmhm::Error>(())
//! ```

use super::{Options, Thresholds};
use crate::bg::Bg;
use crate::domaindef::DomainDef;
use crate::dp::Filters;
use crate::dp::fwdback::{BckJob, DpRange, FMatrix, FwdJob, Xf, backward_batch, forward_batch};
use crate::error::{Error, Result};
use crate::evd::{exp_logsurv, exp_surv, gumbel_surv};
use crate::float::{ftz, log, to_f32};
use crate::hmm::{EvParams, Hmm};
use crate::logsum::flogsum;
use crate::oprofile::{OProfile, oxs};
use crate::profile::{Mode, Profile, xs};
use crate::seqfile::Seq;
use crate::tophits::{Hit, TopHits};

/// `eslCONST_LOG2` (0.69314718055994529, the same double).
const LOG2: f64 = std::f64::consts::LN_2;

/// How many targets reached and passed each stage of the pipeline (`P7_PIPELINE`'s `nseqs`,
/// `nres` and `n_past_*`).
///
/// hmmsearch counts per query model; hmmscan per query sequence, a target being a model.
#[derive(Clone, Copy, Debug, Default)]
pub struct Counts {
    /// Targets searched: sequences (hmmsearch) or models (hmmscan).
    pub nseqs: u64,
    /// Residues searched (hmmsearch), or model nodes searched (hmmscan).
    pub nres: u64,
    /// Targets that passed the MSV filter (`n_past_msv`).
    pub n_past_msv: u64,
    /// Targets that passed the composition bias filter (`n_past_bias`; all those past MSV when
    /// the bias filter is off).
    pub n_past_bias: u64,
    /// Targets that passed the Viterbi filter (`n_past_vit`).
    pub n_past_vit: u64,
    /// Targets that passed the Forward filter (`n_past_fwd`).
    pub n_past_fwd: u64,
}

/// The results of one query against all its targets: the hits sorted and thresholded, the
/// search spaces of their E-values, and the stage counts.
///
/// A hit's sequence E-value is `exp(hit.lnp) * z`; a domain's independent E-value (`i-Evalue`)
/// is `exp(domain.lnp) * z` and its conditional E-value (`c-Evalue`) `exp(domain.lnp) * dom_z`.
#[derive(Clone, Debug)]
pub struct QueryResult {
    /// The hits, best first, flagged reported and included ([`TopHits`]).
    pub hits: TopHits,
    /// The search space of sequence E-values: `-Z`, or the number of targets.
    pub z: f64,
    /// The search space of domain E-values: `--domZ`, or the number of reported targets.
    pub dom_z: f64,
    /// How many targets passed each stage.
    pub counts: Counts,
}

/// A score in nats less a null score, in bits.
fn bits(sc: f32, null: f32) -> f32 {
    to_f32(ftz(sc - null) as f64 / LOG2)
}

/// `p7_Fail`-style message for a numerical failure HMMER would abort on.
fn range_err(what: &str, model: &str, target: &str) -> Error {
    Error::Input(format!(
        "{what} failed (numeric range) for model {model}, target {target}"
    ))
}

/// hmmsearch's workspace for one query: the model configured for searching, its DP matrices,
/// and the hits found so far.
///
/// [`Searcher::new`] configures the model as hmmsearch does (`p7_ProfileConfig` local
/// multihit, `p7_oprofile_Convert`, the bias filter from the model's composition). Targets go
/// in with [`add`](Self::add) or [`add_all`](Self::add_all), in database order; then
/// [`finish`](Self::finish) sorts and thresholds the hits. [`search`] and [`search_serial`]
/// do all of this. A finished workspace's matrices stay on its thread for the next query with
/// the same seed.
///
/// # Examples
///
/// ```
/// use mmhm::HmmReader;
/// use mmhm::pipeline::Options;
/// use mmhm::pipeline::search::Searcher;
/// use mmhm::seqfile::read_fasta;
///
/// # let (hmm_path, seq_path) = ("tests/data/models/globins4.hmm", "tests/data/seqs/globins45.fa");
/// let hmm = HmmReader::open(hmm_path)?.read()?.expect("one model");
/// let seqs = read_fasta(seq_path, hmm.alphabet)?;
/// let mut s = Searcher::new(&hmm, &Options::default())?;
/// for (i, sq) in seqs.iter().take(5).enumerate() {
///     s.add(sq, i)?; // targets in database order, from 0
/// }
/// let res = s.finish();
/// assert_eq!(res.counts.nseqs, 5);
/// assert_eq!(res.z, 5.0); // Z: the targets searched
/// assert_eq!(res.hits.hits[0].name, "MYG_ESCGI");
/// # Ok::<(), mmhm::Error>(())
/// ```
pub struct Searcher<'a> {
    hmm: &'a Hmm,
    ev: EvParams,
    /// The query's thresholds ([`Thresholds::new`]).
    pub th: Thresholds,
    bg: Bg,
    om: OProfile,
    filters: Filters,
    w: Work,
}

/// The per-thread part of the pipeline: the parser matrices, domain definition, and the hits
/// and stage counts so far. hmmsearch has one per [`Searcher`]; hmmscan one per thread, used
/// with each model of the database in turn ([`super::scan`]).
pub(crate) struct Work {
    /// Forward and Backward parser matrices, one pair per target of a batch.
    mats: Vec<(FMatrix, FMatrix)>,
    ddef: DomainDef,
    seed: u32,
    pub(crate) hits: Vec<Hit>,
    /// hmmscan: for each hit, the place (`k`) of its query sequence in the slice searched.
    pub(crate) hit_k: Vec<usize>,
    /// The stage counts: one in all, or (hmmscan) one per sequence of the slice searched.
    pub(crate) counts: Vec<Counts>,
    /// What each target's length set last ([`Model::set_length`]), by place in the slice.
    lens: Vec<LenConf>,
}

/// A profile's length-dependent parameters for a target length, and the null score
/// (`key`: the length and the profile constants they depend on).
#[derive(Clone, Copy)]
struct LenConf {
    key: [u64; 4],
    nullsc: f32,
    tjb_b: u8,
    /// N, C, J: (move, loop) probabilities, and move word scores.
    xf: [[f32; 2]; 3],
    xw: [i16; 3],
}

impl Work {
    pub(crate) fn new(seed: u32) -> Work {
        Work {
            mats: Vec::new(),
            ddef: new_ddef(seed),
            seed,
            hits: Vec::new(),
            hit_k: Vec::new(),
            counts: vec![Counts::default()],
            lens: Vec::new(),
        }
    }

    /// A workspace for a query: the thread's spare one ([`SPARE_WORK`]), emptied, if it has
    /// the same seed, else a new one. (Seed 0 takes a new one each time, as it always did:
    /// each gets a seed of its own.)
    fn take(seed: u32) -> Work {
        let spare = SPARE_WORK
            .try_with(|s| s.try_borrow_mut().ok().and_then(|mut s| s.take()))
            .ok()
            .flatten();
        match spare {
            Some(mut w) if seed != 0 && w.seed == seed => {
                w.hits.clear();
                w.hit_k.clear();
                w.counts.clear();
                w.counts.push(Counts::default());
                w.ddef.reuse();
                w
            }
            _ => Work::new(seed),
        }
    }

    /// Keeps `w` as the thread's spare workspace (at most one).
    fn give_back(w: Work) {
        if w.seed != 0 {
            let _ = SPARE_WORK.try_with(|s| {
                if let Ok(mut s) = s.try_borrow_mut() {
                    *s = Some(w);
                }
            });
        }
    }

    /// An empty workspace that holds nothing (it allocates nothing).
    fn hollow() -> Work {
        Work {
            mats: Vec::new(),
            ddef: DomainDef::new(1),
            seed: 0,
            hits: Vec::new(),
            hit_k: Vec::new(),
            counts: Vec::new(),
            lens: Vec::new(),
        }
    }

    fn cnt(&mut self, k: usize) -> &mut Counts {
        let i = if self.counts.len() == 1 { 0 } else { k };
        &mut self.counts[i]
    }
}

thread_local! {
    /// A finished query's workspace, for the thread's next one. hmmsearch runs each model as
    /// a task of its own (and splits the targets of a few models into chunks, a workspace
    /// each), so a new workspace grew its parser matrices, domain definition and length table
    /// again for every model or chunk; DHAT counted that, with the profiles, as most of
    /// hmmsearch's allocations. At most one waits per thread.
    static SPARE_WORK: std::cell::RefCell<Option<Work>> = const { std::cell::RefCell::new(None) };
}

/// One configured model as the pipeline uses it, borrowed: its striped profile and filter
/// vectors (length-configured for each target in turn), the background (with the model's bias
/// filter), E-value parameters and thresholds.
pub(crate) struct Model<'m> {
    pub(crate) om: &'m mut OProfile,
    pub(crate) filters: &'m mut Filters,
    pub(crate) bg: &'m mut Bg,
    pub(crate) ev: EvParams,
    pub(crate) th: &'m Thresholds,
    pub(crate) name: &'m str,
    pub(crate) m: usize,
    /// hmmscan (`p7_SCAN_MODELS`): the model is the target. `None`: hmmsearch.
    pub(crate) scan: Option<ScanSide<'m>>,
}

/// What changes when the model is the target (hmmscan): the hits carry the model's name,
/// accession, description and length (as the target's) and the sequence's length (as the
/// query's); Z, unless set, counts the models so far; and a model without the cutoffs asked
/// for fails once a sequence passes its bias filter (`p7_pli_NewModelThresholds`, which
/// hmmscan calls there).
pub(crate) struct ScanSide<'m> {
    /// The model's place in the database, from 0.
    pub(crate) idx: usize,
    pub(crate) acc: Option<&'m str>,
    pub(crate) desc: Option<&'m str>,
    /// `Some("GA")` (or TC, NC): the model lacks the cutoffs every threshold is taken from.
    pub(crate) missing_cutoff: Option<&'static str>,
}

/// A target that passed the filters, waiting for Forward: its place in the slice being searched
/// and in the database, its null scores, and its special transitions (length-configured).
#[derive(Clone, Copy)]
struct Pending {
    k: usize,
    seqidx: usize,
    nullsc: f32,
    filtersc: f32,
    xf: Xf,
}

/// Targets past the filters go through Forward and Backward in batches of up to this many
/// (several at a time, see [`forward_batch`]) ...
const BATCH: usize = 64;
/// ... or of this many residues in all (a parser matrix keeps every row's special states).
const BATCH_RES: usize = 1 << 18;

impl<'a> Searcher<'a> {
    /// Configures `hmm` for searching with `opts` (`p7_ProfileConfig` local multihit,
    /// `p7_oprofile_Convert`, `p7_pipeline_Create` and `p7_pli_NewModel`).
    ///
    /// # Errors
    ///
    /// [`Error::Input`] when the model has no E-value parameters (no `STATS LOCAL` lines), or
    /// when `opts.cutoff` asks for a cutoff the model doesn't have ([`Thresholds::new`]).
    pub fn new(hmm: &'a Hmm, opts: &Options) -> Result<Searcher<'a>> {
        let Some(ev) = hmm.evparams else {
            return Err(Error::Input(format!(
                "model {} has no STATS LOCAL lines",
                hmm.name
            )));
        };
        let th = Thresholds::new(opts, hmm)?;
        let mut bg = Bg::new(hmm.alphabet);
        let gm = Profile::config(hmm, &bg, 100, Mode::Local);
        let om = OProfile::convert(&gm);
        if th.do_biasfilter {
            let compo = hmm
                .compo
                .clone()
                .unwrap_or_else(|| vec![-1.0; hmm.alphabet.k()]);
            bg.set_filter(hmm.m, &compo);
        }
        Ok(Searcher {
            hmm,
            ev,
            th,
            bg,
            filters: Filters::new(&om),
            om,
            w: Work::take(opts.seed),
        })
    }

    /// A workspace for another thread: the same configured query, with its own matrices,
    /// domain definition and empty hit list. [`search`] gives one to each chunk of targets.
    pub fn worker(&self) -> Searcher<'a> {
        Searcher {
            hmm: self.hmm,
            ev: self.ev,
            th: self.th.clone(),
            bg: self.bg.clone(),
            om: self.om.clone(),
            filters: self.filters.clone(),
            w: Work::take(self.w.seed),
        }
    }

    /// The model and the workspace, borrowed apart.
    fn split(&mut self) -> (Model<'_>, &mut Work) {
        (
            Model {
                om: &mut self.om,
                filters: &mut self.filters,
                bg: &mut self.bg,
                ev: self.ev,
                th: &self.th,
                name: &self.hmm.name,
                m: self.hmm.m,
                scan: None,
            },
            &mut self.w,
        )
    }

    /// The hits so far, in the order found (not yet sorted or thresholded).
    pub fn hits(&self) -> &[Hit] {
        &self.w.hits
    }

    /// The stage counts so far.
    pub fn counts(&self) -> Counts {
        self.w.counts[0]
    }

    /// Searches target `sq`, which is target `seqidx` of the database (from 0):
    /// `p7_pli_NewSeq`, `p7_bg_SetLength`, `p7_oprofile_ReconfigLength` and `p7_Pipeline`.
    ///
    /// Whether a hit joins the list is decided with Z = `seqidx + 1` (the targets read so far)
    /// unless `-Z` was given, as in HMMER's serial loop; [`finish`](Self::finish) applies the
    /// final thresholds with the whole database. An empty target is counted and skipped.
    ///
    /// # Errors
    ///
    /// [`Error::Input`] when the target is longer than 100,000 residues (HMMER's
    /// `Target sequence length > 100K` message), or when Forward, Backward or domain definition
    /// overflow on it, where HMMER aborts. With `--cut_*` there is no error here: a missing
    /// cutoff fails in [`new`](Self::new).
    pub fn add(&mut self, sq: &Seq, seqidx: usize) -> Result<()> {
        let (mut m, w) = self.split();
        let one = std::slice::from_ref(sq);
        let r = match m.filter(w, sq, 0, seqidx) {
            Ok(Some(p)) => m.run_batch(w, one, &[p]),
            Ok(None) => Ok(()),
            Err(e) => Err((0, e)),
        };
        r.map_err(|(_, e)| e)
    }

    /// [`add`](Self::add) for each of `seqs` in turn, `seqs[0]` being target `first` of the
    /// database.
    ///
    /// Targets that pass the filters wait in batches for Forward and Backward, which run on two
    /// of them at once; then each is finished in order. The hits, counts and errors are those
    /// of adding the targets one by one.
    ///
    /// # Errors
    ///
    /// The first error in target order, as [`add`](Self::add) gives it. The targets before the
    /// failing one are searched; those after it are not.
    pub fn add_all(&mut self, seqs: &[Seq], first: usize) -> Result<()> {
        let (mut m, w) = self.split();
        m.add_all(w, seqs, first).map_err(|(_, e)| e)
    }

    /// Sorts and thresholds the hits once every target has been added
    /// (`p7_tophits_SortBySortkey`, `p7_tophits_Threshold`), with Z the number of targets
    /// added unless `-Z` was given.
    pub fn finish(mut self) -> QueryResult {
        finish(&self.th, std::mem::take(&mut self.w.hits), self.w.counts[0])
    }
}

impl Drop for Searcher<'_> {
    /// The workspace stays on the thread for its next query (`SPARE_WORK`).
    fn drop(&mut self) {
        Work::give_back(std::mem::replace(&mut self.w, Work::hollow()));
    }
}

impl Model<'_> {
    /// [`Searcher::add_all`] with this model and workspace. hmmscan passes a block of query
    /// sequences: then `first` is unused (Z counts models), and the hits go to `w.hits` with
    /// their sequence's place in `w.hit_k`. A failure comes with the place (`k`) of the
    /// sequence it is for; the sequences before it were all done.
    pub(crate) fn add_all(
        &mut self,
        w: &mut Work,
        seqs: &[Seq],
        first: usize,
    ) -> std::result::Result<(), (usize, Error)> {
        let mut batch: Vec<Pending> = Vec::new();
        let mut res = 0;
        for (k, sq) in seqs.iter().enumerate() {
            match self.filter(w, sq, k, first + k) {
                Ok(Some(p)) => {
                    batch.push(p);
                    res += sq.dsq.len();
                    if batch.len() >= BATCH || res >= BATCH_RES {
                        self.run_batch(w, seqs, &batch)?;
                        batch.clear();
                        res = 0;
                    }
                }
                Ok(None) => {}
                Err(e) => {
                    // the targets before this one come first, with any error of theirs
                    self.run_batch(w, seqs, &batch)?;
                    return Err((k, e));
                }
            }
        }
        self.run_batch(w, seqs, &batch)
    }

    /// `p7_oprofile_ReconfigLength(om, n)`, and `p7_bg_NullOne` (after `p7_bg_SetLength(bg,
    /// n)`): the null score. Both depend only on `n` and on constants the same in every model
    /// (the byte and word scales, and `nj`, multihit), so they are worked out once for target
    /// `k` of the slice and kept in `w`: hmmscan then sets them for each model with no logs.
    fn set_length(&mut self, w: &mut Work, k: usize, n: usize) -> f32 {
        let om = &mut *self.om;
        let key = [
            n as u64,
            om.scale_b.to_bits() as u64,
            om.scale_w.to_bits() as u64,
            om.nj.to_bits() as u64,
        ];
        // (only the N, C and J transitions are the length's: E's stays as it is)
        const NCJ: [usize; 3] = [xs::N, xs::C, xs::J];
        if let Some(c) = w.lens.get(k).filter(|c| c.key == key) {
            for (i, s) in NCJ.into_iter().enumerate() {
                om.xf[s] = c.xf[i];
                om.xw[s][oxs::MOVE] = c.xw[i];
            }
            (om.tjb_b, om.l) = (c.tjb_b, n);
            return c.nullsc;
        }
        om.reconfig_length(n);
        let c = LenConf {
            key,
            nullsc: self.bg.null_one(n),
            tjb_b: om.tjb_b,
            xf: NCJ.map(|s| om.xf[s]),
            xw: NCJ.map(|s| om.xw[s][oxs::MOVE]),
        };
        if w.lens.len() <= k {
            w.lens.resize(k + 1, c);
        }
        w.lens[k] = c;
        c.nullsc
    }

    /// The filters (MSV, bias, Viterbi) for target `sq`, which is `seqs[k]` of the slice being
    /// searched: `Some` if it goes on to Forward.
    fn filter(
        &mut self,
        w: &mut Work,
        sq: &Seq,
        k: usize,
        seqidx: usize,
    ) -> Result<Option<Pending>> {
        let c = w.cnt(k);
        c.nseqs += 1;
        // (hmmscan: the model is the target, so count its nodes)
        c.nres += match self.scan {
            Some(_) => self.m,
            None => sq.dsq.len(),
        } as u64;
        let dsq = &sq.dsq[..];
        let n = dsq.len();
        self.bg.set_length(n);
        let nullsc = self.set_length(w, k, n);
        if n == 0 {
            return Ok(None);
        }
        if n > 100_000 {
            return Err(Error::Input(
                "Target sequence length > 100K, over comparison pipeline limit.\n\
                 (Did you mean to use nhmmer/nhmmscan?)"
                    .into(),
            ));
        }
        let ev = self.ev;
        let th = self.th;

        let usc = self.filters.msv(self.om, dsq).score().unwrap();
        let mut p = gumbel_surv(
            bits(usc, nullsc) as f64,
            ev.msv_mu as f64,
            ev.msv_lambda as f64,
        );
        if p > th.f1 {
            return Ok(None);
        }
        w.cnt(k).n_past_msv += 1;

        let filtersc = if th.do_biasfilter {
            let f = self.bg.filter_score(dsq);
            p = gumbel_surv(bits(usc, f) as f64, ev.msv_mu as f64, ev.msv_lambda as f64);
            if p > th.f1 {
                return Ok(None);
            }
            f
        } else {
            nullsc
        };
        w.cnt(k).n_past_bias += 1;

        // hmmscan reads the rest of the model now, and takes its cutoffs
        if let Some(ScanSide {
            missing_cutoff: Some(what),
            ..
        }) = self.scan
        {
            return Err(Error::Input(format!(
                "{what} bit thresholds unavailable on model {}",
                self.name
            )));
        }

        if p > th.f2 {
            let vfsc = self.filters.vit(self.om, dsq).score().unwrap();
            p = gumbel_surv(
                bits(vfsc, filtersc) as f64,
                ev.vit_mu as f64,
                ev.vit_lambda as f64,
            );
            if p > th.f2 {
                return Ok(None);
            }
        }
        w.cnt(k).n_past_vit += 1;
        Ok(Some(Pending {
            k,
            seqidx,
            nullsc,
            filtersc,
            xf: self.om.xf,
        }))
    }

    /// Forward and Backward parsers for a batch of targets past the filters (`seqs[p.k]` for
    /// each `p`), then the rest of the pipeline for each, in order. The first failure in that
    /// order is the error, as it would be one target at a time.
    fn run_batch(
        &mut self,
        w: &mut Work,
        seqs: &[Seq],
        batch: &[Pending],
    ) -> std::result::Result<(), (usize, Error)> {
        let nb = batch.len();
        if nb == 0 {
            return Ok(());
        }
        let mut mats = std::mem::take(&mut w.mats);
        if mats.len() < nb {
            mats.resize_with(nb, Default::default);
        }
        let mut fjobs: Vec<FwdJob> = batch
            .iter()
            .zip(mats.iter_mut())
            .map(|(p, (f, _))| FwdJob {
                dsq: &seqs[p.k].dsq,
                xf: p.xf,
                rf: None,
                mx: f,
                sc: Ok(0.0),
            })
            .collect();
        forward_batch(self.om, &mut fjobs, false);
        let fsc: Vec<std::result::Result<f32, DpRange>> = fjobs.iter().map(|j| j.sc).collect();
        drop(fjobs);

        // F3; nothing after the first Forward failure is reached
        let ev = self.ev;
        let mut pass = vec![false; nb];
        let mut stop = nb;
        for (b, p) in batch.iter().enumerate() {
            let Ok(sc) = fsc[b] else {
                stop = b;
                break;
            };
            let pv = exp_surv(
                bits(sc, p.filtersc) as f64,
                ev.fwd_tau as f64,
                ev.fwd_lambda as f64,
            );
            // (as `if p > F3 { return }`: a NaN P-value passes)
            pass[b] = pv.partial_cmp(&self.th.f3) != Some(std::cmp::Ordering::Greater);
        }

        let mut bjobs: Vec<BckJob> = batch
            .iter()
            .zip(mats.iter_mut())
            .zip(&pass)
            .filter(|&(_, &ok)| ok)
            .map(|((p, (f, bk)), _)| BckJob {
                dsq: &seqs[p.k].dsq,
                xf: p.xf,
                rf: None,
                fwd: &*f,
                bck: bk,
                sc: Ok(0.0),
            })
            .collect();
        backward_batch(self.om, &mut bjobs, false);
        let mut bsc = bjobs.iter().map(|j| j.sc);
        let bsc: Vec<Option<std::result::Result<f32, DpRange>>> = pass
            .iter()
            .map(|&ok| if ok { bsc.next() } else { None })
            .collect();
        drop(bjobs);

        let mut out = Ok(());
        for (b, p) in batch.iter().enumerate() {
            let sq = &seqs[p.k];
            let name = || (self.name, sq.name.as_str());
            if b == stop {
                out = Err((p.k, range_err("Forward", name().0, name().1)));
                break;
            }
            if !pass[b] {
                continue;
            }
            w.cnt(p.k).n_past_fwd += 1;
            let (Ok(fwdsc), Some(Ok(_))) = (fsc[b], bsc[b]) else {
                out = Err((p.k, range_err("Backward", name().0, name().1)));
                break;
            };
            self.om.reconfig_length(sq.dsq.len());
            let (f, bk) = &mats[b];
            if let Err(e) = self.finish_target(w, sq, p, fwdsc, f, bk) {
                out = Err((p.k, e));
                break;
            }
        }
        // (each matrix keeps the longest target it has held: let long ones go)
        if mats
            .iter()
            .map(|(f, b)| f.xmx.len() + b.xmx.len())
            .sum::<usize>()
            > 8 * BATCH_RES
        {
            mats.clear();
        }
        w.mats = mats;
        out
    }

    /// Domain definition and scores of a target past Forward and Backward (parser matrices
    /// `fwd`, `bck`), and its hit.
    fn finish_target(
        &mut self,
        w: &mut Work,
        sq: &Seq,
        pd: &Pending,
        fwdsc: f32,
        fwd: &FMatrix,
        bck: &FMatrix,
    ) -> Result<()> {
        let dsq = &sq.dsq[..];
        let n = dsq.len();
        let (seqidx, nullsc) = (pd.seqidx, pd.nullsc);
        let ev = self.ev;
        let name = || (self.name, sq.name.as_str());
        w.ddef.reuse();
        w.ddef
            .by_posterior_heuristics(dsq, self.om, fwd, bck)
            .map_err(|_| range_err("domain definition", name().0, name().1))?;
        let dd = &w.ddef;
        if dd.nregions == 0 || dd.nenvelopes == 0 || dd.dcl.is_empty() {
            return Ok(());
        }

        let th = self.th;
        let log_omega = log(self.bg.omega as f64);
        let mut seqbias = if th.do_null2 {
            let s = fsum(&dd.n2sc[..=n]);
            flogsum(0.0, to_f32(log_omega + s as f64))
        } else {
            0.0
        };
        let mut pre_score = bits(fwdsc, nullsc);
        let mut seq_score = to_f32(ftz(fwdsc - ftz(nullsc + seqbias)) as f64 / LOG2);

        // the "reconstruction score": the sum of the domains that stay positive after null2
        let mut sum_score = 0.0f32;
        seqbias = 0.0;
        let mut ld = 0i64;
        for d in &dd.dcl {
            let keep = if th.do_null2 {
                ftz(d.envsc - d.domcorrection) > 0.0
            } else {
                d.envsc > 0.0
            };
            if keep {
                sum_score = ftz(sum_score + d.envsc);
                ld += (d.jenv - d.ienv + 1) as i64;
                if th.do_null2 {
                    seqbias = ftz(seqbias + d.domcorrection);
                }
            }
        }
        if th.do_null2 {
            seqbias = flogsum(0.0, to_f32(log_omega + seqbias as f64));
        }
        // (n - Ld) * log((float) n / (float) (n + 3)), in double
        let nl = n as i64 as f32;
        let ln_ratio = log(ftz(nl / (n as i64 + 3) as f32) as f64);
        sum_score = to_f32(sum_score as f64 + (n as i64 - ld) as f64 * ln_ratio);
        let pre2_score = bits(sum_score, nullsc);
        sum_score = to_f32(ftz(sum_score - ftz(nullsc + seqbias)) as f64 / LOG2);
        if ld > 0 && sum_score > seq_score {
            seq_score = sum_score;
            pre_score = pre2_score;
        }

        let (tau, lambda) = (ev.fwd_tau as f64, ev.fwd_lambda as f64);
        let lnp = exp_logsurv(seq_score as f64, tau, lambda);
        // (hmmscan: the models so far)
        let seqidx = self.scan.as_ref().map_or(seqidx, |s| s.idx);
        let z = th.z.unwrap_or((seqidx + 1) as f64);
        if !th.target_reportable(seq_score, lnp, z) {
            return Ok(());
        }

        let (nexpected, nregions, nclustered, noverlaps, nenvelopes) = (
            dd.nexpected,
            dd.nregions,
            dd.nclustered,
            dd.noverlaps,
            dd.nenvelopes,
        );
        let mut dcl = std::mem::take(&mut w.ddef.dcl);
        let mut best = 0;
        for i in 0..dcl.len() {
            let d = &mut dcl[i];
            let ld = (d.jenv - d.ienv + 1) as i64;
            let sc = to_f32(d.envsc as f64 + (n as i64 - ld) as f64 * ln_ratio);
            d.dombias = if th.do_null2 {
                flogsum(0.0, to_f32(log_omega + d.domcorrection as f64))
            } else {
                0.0
            };
            d.bitscore = to_f32(ftz(sc - ftz(nullsc + d.dombias)) as f64 / LOG2);
            d.lnp = exp_logsurv(d.bitscore as f64, tau, lambda);
            if dcl[i].bitscore > dcl[best].bitscore {
                best = i;
            }
        }
        // the target's name, accession, description and length, and the query's length
        let (name, acc, desc, l, m) = match &self.scan {
            None => (
                sq.name.clone(),
                None,
                (!sq.desc.is_empty()).then(|| sq.desc.clone()),
                n,
                self.m,
            ),
            Some(s) => (
                self.name.to_string(),
                s.acc.map(str::to_string),
                s.desc.map(str::to_string),
                self.m,
                n,
            ),
        };
        let mut hit = Hit {
            name,
            acc,
            desc,
            seqidx,
            l,
            m,
            sortkey: if th.inc_by_e() {
                -lnp
            } else {
                seq_score as f64
            },
            score: seq_score,
            pre_score,
            sum_score,
            lnp,
            pre_lnp: exp_logsurv(pre_score as f64, tau, lambda),
            sum_lnp: exp_logsurv(sum_score as f64, tau, lambda),
            nexpected,
            nregions,
            nclustered,
            noverlaps,
            nenvelopes,
            reported: false,
            included: false,
            nreported: 0,
            nincluded: 0,
            best_domain: best,
            dcl,
        };
        // Model cutoffs are applied now (hmmscan has to; hmmsearch does the same).
        if th.use_bit_cutoffs {
            if th.target_reportable(hit.score, hit.lnp, z) {
                hit.reported = true;
                hit.included = th.target_includable(hit.score, hit.lnp, z);
            }
            let dom_z = th.dom_z.unwrap_or(0.0);
            for d in &mut hit.dcl {
                if th.domain_reportable(d.bitscore, d.lnp, dom_z) {
                    d.is_reported = true;
                    d.is_included = th.domain_includable(d.bitscore, d.lnp, dom_z);
                }
            }
        }
        if self.scan.is_some() {
            w.hit_k.push(pd.k);
        }
        w.hits.push(hit);
        Ok(())
    }
}

/// `p7_tophits_SortBySortkey` and `p7_tophits_Threshold` on a query's hits, with Z the number
/// of targets unless `-Z` set it.
pub(crate) fn finish(th: &Thresholds, hits: Vec<Hit>, counts: Counts) -> QueryResult {
    let z = th.z.unwrap_or(counts.nseqs as f64);
    let mut hits = TopHits {
        hits,
        ..TopHits::default()
    };
    hits.sort_by_sortkey();
    let dom_z = hits.threshold(th, z);
    QueryResult {
        hits,
        z,
        dom_z,
        counts,
    }
}

fn new_ddef(seed: u32) -> DomainDef {
    if seed == 0 {
        // one arbitrary seed, never reset (HMMER uses time())
        let t = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(1, |d| d.as_secs() as u32);
        let mut d = DomainDef::new(t.max(1));
        d.do_reseeding = false;
        d
    } else {
        DomainDef::new(seed)
    }
}

/// Searches one query against every target on the calling thread, as hmmsearch's serial loop
/// does.
///
/// The result is the same as [`search`]'s.
///
/// # Errors
///
/// As [`Searcher::new`] (no E-value parameters, a missing cutoff) and [`Searcher::add_all`]
/// (a target over 100,000 residues, a numerical overflow; the first in target order).
pub fn search_serial(hmm: &Hmm, seqs: &[Seq], opts: &Options) -> Result<QueryResult> {
    let mut s = Searcher::new(hmm, opts)?;
    s.add_all(seqs, 0)?;
    Ok(s.finish())
}

/// Searches one query against every target on the current rayon pool: hmmsearch.
///
/// The targets are cut into chunks, each run by its own workspace, and the hits are joined in
/// database order, so the result is the one hmmsearch's serial loop (`--cpu 0`) gives, whatever
/// the number of threads. Each thread holds one configured copy of the model and its DP
/// matrices.
///
/// # Errors
///
/// As [`search_serial`]. When several targets fail, the error returned is one of theirs, not
/// necessarily the first in database order.
///
/// # Examples
///
/// hmmsearch with HMMER's tutorial model and sequences, and its `--tblout` table:
///
/// ```
/// use mmhm::HmmReader;
/// use mmhm::pipeline::Options;
/// use mmhm::pipeline::search::search;
/// use mmhm::seqfile::read_fasta;
/// use mmhm::tblout::{self, Query};
///
/// # let (hmm_path, seq_path) = ("tests/data/models/globins4.hmm", "tests/data/seqs/globins45.fa");
/// let hmm = HmmReader::open(hmm_path)?.read()?.expect("one model");
/// let seqs = read_fasta(seq_path, hmm.alphabet)?;
/// let res = search(&hmm, &seqs, &Options::default())?;
///
/// let top = &res.hits.hits[0]; // the best hit comes first
/// assert_eq!(top.name, "MYG_ESCGI");
/// assert_eq!(format!("{:.1}", top.score), "215.6"); // bits
/// let evalue = top.lnp.exp() * res.z; // lnp: natural-log P-value
/// assert_eq!(format!("{evalue:.1e}"), "8.7e-67");
///
/// let mut tbl = Vec::new();
/// let q = Query { name: &hmm.name, acc: hmm.acc.as_deref() };
/// tblout::targets(&mut tbl, &q, &res, true)?; // true: with the header lines
/// let tbl = String::from_utf8(tbl).unwrap();
/// assert!(tbl.lines().nth(3).unwrap().starts_with("MYG_ESCGI "));
/// assert_eq!(tbl.lines().count(), 3 + 45);
/// # Ok::<(), mmhm::Error>(())
/// ```
pub fn search(hmm: &Hmm, seqs: &[Seq], opts: &Options) -> Result<QueryResult> {
    use rayon::prelude::*;
    let nt = rayon::current_num_threads();
    if nt == 1 || seqs.len() < 2 {
        return search_serial(hmm, seqs, opts);
    }
    let base = Searcher::new(hmm, opts)?;
    let chunk = seqs.len().div_ceil(nt * 8).max(1);
    let parts = seqs
        .par_chunks(chunk)
        .enumerate()
        .map(|(c, part)| {
            let mut w = base.worker();
            w.add_all(part, c * chunk)?;
            Ok((std::mem::take(&mut w.w.hits), w.w.counts[0]))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut hits = Vec::new();
    let mut counts = Counts::default();
    for (h, c) in parts {
        hits.extend(h);
        counts.nseqs += c.nseqs;
        counts.nres += c.nres;
        counts.n_past_msv += c.n_past_msv;
        counts.n_past_bias += c.n_past_bias;
        counts.n_past_vit += c.n_past_vit;
        counts.n_past_fwd += c.n_past_fwd;
    }
    Ok(finish(&base.th, hits, counts))
}

/// `esl_vec_FSum`: a Kahan-compensated float sum.
fn fsum(v: &[f32]) -> f32 {
    let (mut sum, mut c) = (0.0f32, 0.0f32);
    for &x in v {
        let y = ftz(x - c);
        let t = ftz(sum + y);
        c = ftz(ftz(t - sum) - y);
        sum = t;
    }
    sum
}
