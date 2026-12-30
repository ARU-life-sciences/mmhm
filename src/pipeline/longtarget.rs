//! nhmmer's search (`nhmmer.c` and `p7_Pipeline_LongTarget`): one DNA query model against
//! long target sequences on both strands, giving one hit per alignment.
//!
//! [`nhmmer`] searches one model against target sequences in memory with [`LongOptions`] and
//! gives a [`LongResult`]: hits with one domain each, E-values over the residues searched on
//! both strands, duplicates from overlapping blocks flagged. [`super::ltstream`] searches many
//! models against a FASTA file read once, a segment at a time.
//!
//! HMMER reads each target in blocks of 256 kb ([`BLOCK_LENGTH`]) that overlap the previous
//! block by the model's `max_length` ([`max_length`]), and runs every block through the
//! pipeline twice, as read and reverse complemented. Here the targets are in memory, and the
//! blocks are cut where `esl_sqio_ReadWindow` cuts them, so the windows, hits and their order
//! are the ones nhmmer's serial loop (`--cpu 0`) gives.
//!
//! A block's work splits in two. The filters (SSV, MSV, the bias filter and Viterbi) depend
//! only on the model and the block, and run on all threads at once. What follows (Forward and
//! domain definition) also depends on the model's Forward emissions, which drift: each
//! reparameterised envelope is reverted to emissions rebuilt from those captured at the start
//! of the block, which differ in their last bits. After `g` blocks with a rescored envelope the
//! profile holds generation `g` of the emissions, until the generations reach a fixed point
//! (at once or after one step for the DNA models tried). So blocks are scored in order until
//! the fixed point is reached, then all at once.

use std::f64::consts::LN_2;

use super::{Cutoff, Options, Thresh, Thresholds};
use crate::bg::Bg;
use crate::domaindef::{
    Domain, DomainDef, LongPlan, LongRegions, Reparam, fwd_emission_array, update_fwd_emissions,
};
use crate::dp::Filters;
use crate::dp::fwdback::{
    BckJob, FMatrix, FwdJob, backward, backward_batch, forward, forward_batch,
};
use crate::dp::longtarget::{self as lt, ScoreData, Window};
use crate::dp::ssvlt::{A64, SsvRows, ssv_scan};
use crate::error::{Error, Result};
use crate::evd::{exp, exp_logsurv, exp_surv, gumbel_invsurv, gumbel_surv};
use crate::float::{ftz, ftz64, log, to_f32};
use crate::hmm::{EvParams, Hmm, tr};
use crate::oprofile::OProfile;
use crate::profile::{Mode, Profile};
use crate::seqfile::Seq;
use crate::tophits::Hit;

/// `eslCONST_LOG2`.
const LOG2: f64 = LN_2;

/// `NHMMER_MAX_RESIDUE_COUNT`: the length of the blocks targets are read in (256 Ki residues),
/// [`LongOptions::block_length`]'s default.
pub const BLOCK_LENGTH: usize = 1024 * 256;

/// Generations of drifting Forward emissions followed before giving up on a fixed point (and
/// scoring every block in order).
const MAX_GENERATIONS: usize = 64;

/// Which strands to search (`--watson`, `--crick`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strands {
    /// Both strands (the default): each block as read, then reverse complemented.
    Both,
    /// The top strand only, as the sequence is read (`--watson`).
    Top,
    /// The bottom strand only, the reverse complement (`--crick`).
    Bottom,
}

/// nhmmer's options that change results. The defaults are nhmmer's.
///
/// nhmmscan ([`super::nhmmscan`]) takes the same options, and ignores `z`, `w_length` and
/// `w_beta` as nhmmscan does.
#[derive(Clone, Debug)]
pub struct LongOptions {
    /// Report hits (`-E` / `-T`).
    pub rep: Thresh,
    /// Include hits (`--incE` / `--incT`).
    pub inc: Thresh,
    /// `--cut_ga` / `--cut_nc` / `--cut_tc`.
    pub cutoff: Option<Cutoff>,
    /// `-Z`: the database size in megabases for E-values (default: the residues searched).
    pub z: Option<f64>,
    /// `--max`: F2 = F3 = 1 and no bias filter (F1 stays at its default, as in nhmmer).
    pub max: bool,
    /// `--F1`: the MSV filter's P-value threshold (default 0.02; values above 1 count as 1).
    pub f1: Option<f64>,
    /// `--F2`: the Viterbi filter's P-value threshold (default 3e-3; 1 under `max`).
    pub f2: Option<f64>,
    /// `--F3`: the Forward filter's P-value threshold (default 3e-5; 1 under `max`).
    pub f3: Option<f64>,
    /// `--nobias`: no bias filter.
    pub nobias: bool,
    /// `--nonull2`: no null2 score correction.
    pub nonull2: bool,
    /// `--seed`; 0 = one arbitrary seed, never reset.
    pub seed: u32,
    /// `--w_length`: the window length (`max_length`) for every model.
    pub w_length: Option<usize>,
    /// `--w_beta`: the tail mass `max_length` is computed at.
    pub w_beta: Option<f64>,
    /// `--watson` / `--crick`: the strands searched.
    pub strands: Strands,
    /// `--block_length`: the length of the blocks targets are read in, in residues (default
    /// [`BLOCK_LENGTH`]).
    pub block_length: usize,
    /// `--B1`: the window length the MSV filter's bias correction is scaled to (default 110).
    pub b1: usize,
    /// `--B2`: the window length the Viterbi filter's bias correction is scaled to (default
    /// 240).
    pub b2: usize,
    /// `--B3`: the window length the Forward filter's bias correction is scaled to (default
    /// 1000).
    pub b3: usize,
}

impl Default for LongOptions {
    fn default() -> LongOptions {
        LongOptions {
            rep: Thresh::E(10.0),
            inc: Thresh::E(0.01),
            cutoff: None,
            z: None,
            max: false,
            f1: None,
            f2: None,
            f3: None,
            nobias: false,
            nonull2: false,
            seed: 42,
            w_length: None,
            w_beta: None,
            strands: Strands::Both,
            block_length: BLOCK_LENGTH,
            b1: 110,
            b2: 240,
            b3: 1000,
        }
    }
}

/// `p7_Builder_MaxLength`: the length L at which the model's emitted lengths have tail mass
/// below `emit_thresh` (at most max(M, min(20 M, 100000))).
///
/// This is how hmmbuild computes a model's `MAXL` (with `emit_thresh` 1e-7). The cost is
/// O(M L).
///
/// # Examples
///
/// ```
/// use mmhm::HmmReader;
/// use mmhm::pipeline::longtarget::builder_max_length;
///
/// # let path = "tests/data/models/MADE1.hmm";
/// let hmm = HmmReader::open(path)?.read()?.expect("one model");
/// assert_eq!(hmm.max_length, Some(426)); // its MAXL line
/// assert_eq!(builder_max_length(&hmm, 1e-7), 426);
/// # Ok::<(), mmhm::Error>(())
/// ```
pub fn builder_max_length(hmm: &Hmm, emit_thresh: f64) -> usize {
    let m = hmm.m;
    if m == 1 {
        return 1;
    }
    let bound = m.max((20 * m).min(100_000));
    let t = |k: usize, x: usize| hmm.t[k][x];
    // a probability times a state value, and a sum, as doubles under FTZ
    let mul = |p: f32, v: f64| ftz64(p as f64 * v);
    let add = |a: f64, b: f64| ftz64(a + b);
    let mut mm = vec![[0f64; 2]; m + 1];
    let mut ii = vec![[0f64; 2]; m + 1];
    let mut dd = vec![[0f64; 2]; m + 1];
    mm[1][0] = 1.0;
    dd[2][0] = t(1, tr::MD) as f64;
    for k in 3..=m {
        dd[k][0] = mul(t(k - 1, tr::DD), dd[k - 1][0]);
    }
    ii[1][1] = mul(t(1, tr::MI), mm[1][0]);
    mm[2][1] = mul(t(1, tr::MM), mm[1][0]);
    for k in 3..=m {
        mm[k][1] = mul(t(k - 1, tr::DM), dd[k - 1][0]);
        dd[k][1] = add(
            mul(t(k - 1, tr::MD), mm[k - 1][1]),
            mul(t(k - 1, tr::DD), dd[k - 1][1]),
        );
    }
    let mut p_sum = add(add(add(mm[m][0], mm[m][1]), dd[m][0]), dd[m][1]);
    let mut c = 0;
    for col in 3..=bound {
        let p = 1 - c;
        let mut surv = 0.0;
        mm[1][c] = 0.0;
        dd[1][c] = 0.0;
        ii[1][c] = mul(t(1, tr::II), ii[1][p]);
        surv = add(surv, ii[1][c]);
        for k in 2..=m {
            mm[k][c] = add(
                add(
                    mul(t(k - 1, tr::MM), mm[k - 1][p]),
                    mul(t(k - 1, tr::DM), dd[k - 1][p]),
                ),
                mul(t(k - 1, tr::IM), ii[k - 1][p]),
            );
            ii[k][c] = add(mul(t(k, tr::MI), mm[k][p]), mul(t(k, tr::II), ii[k][p]));
            dd[k][c] = add(
                mul(t(k - 1, tr::MD), mm[k - 1][c]),
                mul(t(k - 1, tr::DD), dd[k - 1][c]),
            );
            // (1 - t) is a float
            let a = mul(ftz(1.0 - t(k, tr::MD)), mm[k][c]);
            let b = mul(ftz(1.0 - t(k, tr::DD)), dd[k][c]);
            surv = add(surv, add(add(ii[k][c], a), b));
        }
        let last = ftz64(add(mul(t(m, tr::MD), mm[m][c]), mul(t(m, tr::DD), dd[m][c])) - ii[m][c]);
        surv = add(surv, last);
        p_sum = add(p_sum, add(mm[m][c], dd[m][c]));
        surv = ftz64(surv / add(surv, p_sum));
        if surv < emit_thresh {
            return col;
        }
        c = 1 - c;
    }
    bound
}

/// The `max_length` nhmmer gives a model: `--w_length`, else computed with `--w_beta`, else
/// the model's `MAXL`, else computed with beta = 1e-7 ([`builder_max_length`]).
///
/// It is the most residues a hit can span: the overlap between consecutive blocks, and the
/// window length the E-values are scaled by.
pub fn max_length(hmm: &Hmm, o: &LongOptions) -> usize {
    if let Some(w) = o.w_length {
        w
    } else if let Some(b) = o.w_beta.filter(|&b| b > 0.0) {
        builder_max_length(hmm, b)
    } else if let Some(m) = hmm.max_length {
        m
    } else {
        builder_max_length(hmm, 1e-7)
    }
}

/// One block of one strand, as `esl_sqio_ReadWindow` reads it: residues `start..=end` of the
/// sequence (1-based, top-strand coordinates), the first `ctx` of which overlap the previous
/// block.
// public for pipeline::ltstream, pipeline::nhmmscan and dev/p7dump_fmt.rs; not API
#[doc(hidden)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Call {
    pub seq: usize,
    pub start: usize,
    pub end: usize,
    pub ctx: usize,
    pub bottom: bool,
}

impl Call {
    /// New residues in the block (`sq->W`).
    pub fn w(&self) -> usize {
        self.end - self.start + 1 - self.ctx
    }
}

/// The blocks of every sequence in nhmmer's serial order: each block's top strand, then its
/// reverse complement.
// public for dev/p7dump_fmt.rs (examples/p7dump.rs); not API
#[doc(hidden)]
pub fn calls(seqs: &[Seq], max_length: usize, block: usize, strands: Strands) -> Vec<Call> {
    let mut v = Vec::new();
    for (s, sq) in seqs.iter().enumerate() {
        let l = sq.dsq.len();
        let (mut end, mut prev_n) = (0usize, 0usize);
        while end < l {
            let ctx = if end == 0 { 0 } else { max_length.min(prev_n) };
            let read = block.min(l - end);
            let start = end - ctx + 1;
            end += read;
            prev_n = ctx + read;
            if strands != Strands::Bottom {
                v.push(Call {
                    seq: s,
                    start,
                    end,
                    ctx,
                    bottom: false,
                });
            }
            if strands != Strands::Top {
                v.push(Call {
                    seq: s,
                    start,
                    end,
                    ctx,
                    bottom: true,
                });
            }
        }
    }
    v
}

/// What the stages of one block did, for the reference dumps (`examples/p7dump.rs`).
// public for the reference dumps (dev/p7dump_fmt.rs, examples/p7dump.rs); not API
#[doc(hidden)]
#[derive(Clone, Debug, Default)]
pub struct Stages {
    pub ssv_thresh: u8,
    /// Windows from the SSV scan, then extended and merged.
    pub ssv: Vec<Window>,
    pub merged: Vec<Window>,
    pub msv: Vec<MsvStage>,
    pub fwd: Vec<FwdStage>,
}

/// One merged SSV window through MSV, the bias filter and Viterbi.
// public for the reference dumps (dev/p7dump_fmt.rs); not API
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct MsvStage {
    pub w: Window,
    pub nullsc: f32,
    pub usc: f32,
    pub p: f32,
    pub pass: bool,
    /// The bias filter's filter score, P-value and verdict (when it's on).
    pub bias: Option<(f32, f64, bool)>,
    pub vit: Option<VitStage>,
}

/// The Viterbi filter of one window: its filter score, threshold, and the windows it gave.
// public for the reference dumps (dev/p7dump_fmt.rs); not API
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct VitStage {
    pub filtersc: f32,
    pub thresh: i16,
    pub raw: Vec<Window>,
    pub windows: Vec<Window>,
}

/// One Viterbi window through Forward and domain definition (window-relative domains).
// public for the reference dumps (dev/p7dump_fmt.rs); not API
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct FwdStage {
    pub start: usize,
    pub len: usize,
    pub fwdsc: f32,
    pub p: f64,
    pub pass: bool,
    pub doms: Vec<Domain>,
}

/// A window that passed Viterbi: its start in the block (1-based), length, and overlap with
/// the window before it from the same SSV window (for the residue counts).
// public for pipeline::ltstream and pipeline::nhmmscan; not API
#[doc(hidden)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Job {
    pub start: usize,
    pub len: usize,
    pub ovl: usize,
}

/// The windows of one block that passed Viterbi, and the residues that passed each filter
/// (`pos_past_msv`, `pos_past_bias`, `pos_past_vit`).
// public for pipeline::ltstream and pipeline::nhmmscan; not API
#[doc(hidden)]
#[derive(Clone, Debug, Default)]
pub struct Filtered {
    pub jobs: Vec<Job>,
    pub past_msv: u64,
    pub past_bias: u64,
    pub past_vit: u64,
}

/// What scoring one block's windows left: whether an envelope was rescored (so the next block
/// starts a generation later), and the residues that passed Forward (`pos_past_fwd`).
// public for pipeline::ltstream; not API
#[doc(hidden)]
#[derive(Clone, Copy, Debug, Default)]
pub struct Scored {
    pub rescored: bool,
    pub past_fwd: u64,
}

/// The generations of a query's Forward emissions (striped `rfv`): a block that rescores an
/// envelope leaves the profile one generation on, and generation `g` stays once it is a fixed
/// point.
// public for pipeline::ltstream, pipeline::nhmmscan and examples/lt_gens.rs; not API
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct Generations {
    m: usize,
    abc: crate::Alphabet,
    bgf: Vec<f32>,
    mm: Option<Vec<u8>>,
    rfv: Vec<Vec<f32>>,
    /// The emission probabilities captured from each generation (`em[g]` from `rfv[g]`).
    em: Vec<Vec<f32>>,
    /// The last generation is a fixed point.
    fixed: bool,
}

/// One generation: its match odds, the emissions captured from them, and the generation a
/// revert installs.
// public for pipeline::ltstream and pipeline::nhmmscan; not API
#[doc(hidden)]
#[derive(Clone, Copy)]
pub struct Gen<'a> {
    pub rfv: &'a [f32],
    pub em: &'a [f32],
    pub next: &'a [f32],
}

impl Generations {
    /// Capture the last generation's emissions and add the generation a revert gives.
    fn step(&mut self) {
        let g = self.rfv.last().unwrap();
        let em = fwd_emission_array(self.m, self.abc, g, &self.bgf);
        let next = update_fwd_emissions(self.m, self.abc, &em, &self.bgf, self.mm.as_deref());
        self.em.push(em);
        if next == *g {
            self.fixed = true;
        } else {
            self.rfv.push(next);
        }
    }

    /// Whether generation `g` and every later one are the same.
    pub fn is_fixed(&self, g: usize) -> bool {
        self.fixed && g + 1 >= self.rfv.len()
    }

    /// Generation `g` (computed if need be).
    pub fn get(&mut self, g: usize) -> Gen<'_> {
        while !self.fixed && self.rfv.len() < g + 2 {
            self.step();
        }
        self.at(g)
    }

    /// Generation `g`, which must have been computed.
    pub fn at(&self, g: usize) -> Gen<'_> {
        let last = self.rfv.len() - 1;
        let i = g.min(last);
        Gen {
            rfv: &self.rfv[i],
            em: &self.em[i],
            next: &self.rfv[(i + 1).min(last)],
        }
    }

    /// How many distinct generations there are (so far).
    pub fn len(&self) -> usize {
        self.rfv.len()
    }

    /// Whether there are no generations (never: generation 0 is always there).
    pub fn is_empty(&self) -> bool {
        self.rfv.is_empty()
    }
}

/// The AVX2 Viterbi scan's model and DP rows (x86_64); elsewhere the scan is node order, and
/// these hold nothing.
#[cfg(x86simd)]
type VitProf = crate::dp::avx2::Avx2Profile;
#[cfg(x86simd)]
type VitDp = Vec<crate::dp::avx2::V32>;
#[cfg(not(x86simd))]
type VitProf = std::convert::Infallible;
#[cfg(not(x86simd))]
type VitDp = ();

/// One thread's workspace.
// public for pipeline::ltstream and pipeline::nhmmscan; not API
#[doc(hidden)]
pub struct Work {
    /// The profile, whose Forward emissions are the generation the last block left.
    pub om: OProfile,
    bg: Bg,
    filters: Filters,
    fwd: FMatrix,
    bck: FMatrix,
    /// Parser matrices for a batch of windows ([`LongQuery::score_windows`]).
    fwds: Vec<FMatrix>,
    bcks: Vec<FMatrix>,
    ddef: DomainDef,
    /// Lends domain definition's matrices for each window's envelopes ([`MatLender`]); with
    /// `None` the workspace grows and keeps its own.
    pub lender: Option<std::sync::Arc<dyn MatLender>>,
    ssv_dp: Vec<A64>,
    vit_dp: VitDp,
    vit_rows_dp: Vec<crate::dp::striped16::W8>,
}

thread_local! {
    /// The full matrices of a finished workspace, for the thread's next one. They grow to the
    /// largest envelope x model, which for an rRNA model is hundreds of MB: allocating and
    /// zeroing them afresh for every workspace (several per query) cost about 5% of a barrnap
    /// search in page faults. At most one set waits per thread, so memory stays bounded.
    static SPARE: std::cell::RefCell<Option<(FMatrix, FMatrix)>> =
        const { std::cell::RefCell::new(None) };
}

/// The matrices a workspace's domain definition grows: the full Forward and Backward for
/// envelopes and regions (a window's length x the model's, so about 1 GB for a 7,000-node
/// model), and those of envelopes rescored together. [`Work::swap_ddef`] lends them to a
/// workspace and takes them back, so that threads can share them; what they hold doesn't
/// matter, as every call writes the cells it reads.
// public for pipeline::matpool; not API
#[doc(hidden)]
#[derive(Default)]
pub struct DdefMats {
    pub fwd: FMatrix,
    pub bck: FMatrix,
    pub envm: Vec<(FMatrix, FMatrix)>,
}

impl DdefMats {
    /// The bytes the matrices hold (their capacity).
    pub fn bytes(&self) -> u64 {
        fn m(x: &FMatrix) -> u64 {
            (x.dp.capacity() * std::mem::size_of::<crate::dp::f4::F4>()
                + x.xmx.capacity() * std::mem::size_of::<[f32; 6]>()) as u64
        }
        m(&self.fwd) + m(&self.bck) + self.envm.iter().map(|(f, b)| m(f) + m(b)).sum::<u64>()
    }
}

impl Work {
    /// Swaps the workspace's domain-definition matrices with `m` ([`DdefMats`]).
    pub fn swap_ddef(&mut self, m: &mut DdefMats) {
        swap_into(&mut self.ddef, m);
    }
}

fn swap_into(ddef: &mut DomainDef, m: &mut DdefMats) {
    ddef.swap_matrices(&mut m.fwd, &mut m.bck);
    ddef.swap_envm(&mut m.envm);
}

/// Lends domain definition's matrices to a workspace ([`Work::lender`]) for the envelopes of
/// one window, or of a batch: `take(m, rows)` for a model of `m` nodes and regions of up to
/// `rows` residues (once the regions are known, before any full matrix is used) gives a set
/// and what it reserved; `give` takes it back after the domains are entered. `take` may wait:
/// the workspace holds no lent set then.
// public for pipeline::matpool, pipeline::ltstream and pipeline::nhmmscan; not API
#[doc(hidden)]
pub trait MatLender: Send + Sync {
    /// Whether it lends for regions of up to `rows` residues of a model of `m` nodes; if not,
    /// the workspace uses its own matrices.
    fn lends(&self, _m: usize, _rows: usize) -> bool {
        true
    }
    fn take(&self, m: usize, rows: usize) -> (DdefMats, u64);
    fn give(&self, set: DdefMats, reserved: u64);
}

/// A set lent for one window's or batch's domain definition.
struct Lent {
    lender: std::sync::Arc<dyn MatLender>,
    set: DdefMats,
    reserved: u64,
}

/// Domain definition's matrices for regions of up to `rows` residues of a model of `m` nodes:
/// lent by `lender` and swapped into `ddef`, or `ddef`'s own (`None`: also when there is no
/// region, as then no full matrix is used, and when the lender leaves the need to `ddef`).
fn lend(
    lender: &Option<std::sync::Arc<dyn MatLender>>,
    ddef: &mut DomainDef,
    m: usize,
    rows: usize,
) -> Option<Lent> {
    let lender = lender
        .as_ref()
        .filter(|l| rows > 0 && l.lends(m, rows))?
        .clone();
    let (mut set, reserved) = lender.take(m, rows);
    swap_into(ddef, &mut set);
    Some(Lent {
        lender,
        set,
        reserved,
    })
}

/// Gives back what [`lend`] lent.
fn give_back(lent: Option<Lent>, ddef: &mut DomainDef) {
    if let Some(mut l) = lent {
        swap_into(ddef, &mut l.set);
    }
}

impl Drop for Lent {
    /// Given back on drop, so that a panic doesn't leave others waiting for the room.
    fn drop(&mut self) {
        self.lender
            .give(std::mem::take(&mut self.set), self.reserved);
    }
}

impl Drop for Work {
    fn drop(&mut self) {
        let mut m = (FMatrix::new(), FMatrix::new());
        self.ddef.swap_matrices(&mut m.0, &mut m.1);
        let _ = SPARE.try_with(|s| {
            if let Ok(mut s) = s.try_borrow_mut() {
                s.get_or_insert(m);
            }
        });
    }
}

/// A query configured for nhmmer: profile, background, score data and thresholds, and the
/// generations of its Forward emissions.
// public for pipeline::ltstream, pipeline::nhmmscan, examples/lt_gens.rs and
// dev/p7dump_fmt.rs; not API
#[doc(hidden)]
pub struct LongQuery<'a> {
    pub hmm: &'a Hmm,
    ev: EvParams,
    pub th: Thresholds,
    pub o: LongOptions,
    pub max_length: usize,
    om: OProfile,
    bg: Bg,
    pub sd: ScoreData,
    ssv_thresh: u8,
    invp_f2: f32,
    /// The SSV costs striped for the vector scan (None: node-order scan).
    ssv_rows: Option<SsvRows>,
    /// The model for the AVX2 Viterbi scan (None: [`Self::vit_rows`] or node order).
    vit_prof: Option<VitProf>,
    /// The Viterbi scan's word scores striped 8 wide, where there is no AVX2 scan (None: node
    /// order, with `MMHM_SCALAR`).
    vit_rows: Option<crate::dp::striped16::VitProfile8>,
}

impl<'a> LongQuery<'a> {
    /// Configures `hmm` for nhmmer with `o`.
    ///
    /// # Errors
    ///
    /// [`Error::Input`] when the model has no E-value parameters, is not a DNA or RNA model, or
    /// lacks the cutoffs `o.cutoff` asks for.
    pub fn new(hmm: &'a Hmm, o: &LongOptions) -> Result<LongQuery<'a>> {
        let Some(ev) = hmm.evparams else {
            return Err(Error::Input(format!(
                "model {} has no STATS LOCAL lines",
                hmm.name
            )));
        };
        if !hmm.alphabet.is_nucleic() {
            return Err(Error::Input(format!(
                "model {} is not a DNA or RNA model",
                hmm.name
            )));
        }
        let opts = Options {
            rep: o.rep,
            inc: o.inc,
            cutoff: o.cutoff,
            nonull2: o.nonull2,
            seed: o.seed,
            ..Options::default()
        };
        let mut th = Thresholds::new(&opts, hmm)?;
        let cap = |f: Option<f64>, d: f64| f.map_or(d, |v| v.min(1.0));
        th.f1 = cap(o.f1, 0.02);
        (th.f2, th.f3) = if o.max {
            (1.0, 1.0)
        } else {
            (cap(o.f2, 3e-3), cap(o.f3, 3e-5))
        };
        th.do_biasfilter = !(o.max || o.nobias);
        th.do_null2 = !o.nonull2;
        let max_length = max_length(hmm, o);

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
        let sd = ScoreData::new(&om);
        let lanes = crate::dp::ssvlt::best_lanes();
        let ssv_rows = lanes.map(|w| SsvRows::new(&sd, w));

        let (mut om2, mut bg2) = (om.clone(), bg.clone());
        om2.reconfig_msv_length(max_length);
        bg2.set_length(max_length);
        let nullsc = bg2.null_one(max_length);
        let invp_f1 = to_f32(gumbel_invsurv(
            th.f1,
            ev.msv_mu as f64,
            ev.msv_lambda as f64,
        ));
        let ssv_thresh = lt::ssv_threshold(&om2, nullsc, invp_f1);
        let invp_f2 = to_f32(gumbel_invsurv(
            th.f2,
            ev.vit_mu as f64,
            ev.vit_lambda as f64,
        ));

        #[cfg(x86simd)]
        let vit_prof =
            matches!(lanes, Some(32 | 64)).then(|| crate::dp::avx2::Avx2Profile::new(&om));
        #[cfg(not(x86simd))]
        let vit_prof = None;
        let vit_rows = (lanes.is_some() && vit_prof.is_none())
            .then(|| crate::dp::striped16::VitProfile8::new(&om));
        let q = LongQuery {
            hmm,
            ev,
            th,
            o: o.clone(),
            max_length,
            om,
            bg,
            sd,
            ssv_thresh,
            vit_prof,
            vit_rows,
            ssv_rows,
            invp_f2,
        };
        Ok(q)
    }

    /// The generations of the Forward emissions, from the configured profile's.
    pub fn generations(&self) -> Generations {
        let mut g = Generations {
            m: self.hmm.m,
            abc: self.hmm.alphabet,
            bgf: self.bg.f.clone(),
            mm: self.hmm.mm.clone(),
            rfv: vec![self.om.rfv.clone()],
            em: Vec::new(),
            fixed: false,
        };
        while !g.fixed && g.rfv.len() < MAX_GENERATIONS {
            g.step();
        }
        g
    }

    /// A workspace for this query, taking the thread's spare domain-definition matrices if
    /// there are any.
    pub fn work(&self) -> Work {
        let mut ddef = new_ddef(self.o.seed);
        if let Some(mut m) = SPARE.with(|s| s.borrow_mut().take()) {
            ddef.swap_matrices(&mut m.0, &mut m.1);
        }
        Work {
            om: self.om.clone(),
            bg: self.bg.clone(),
            filters: Filters::new(&self.om),
            fwd: FMatrix::new(),
            bck: FMatrix::new(),
            fwds: Vec::new(),
            bcks: Vec::new(),
            ddef,
            lender: None,
            ssv_dp: Vec::new(),
            vit_dp: VitDp::default(),
            vit_rows_dp: Default::default(),
        }
    }

    /// The residues of a block, reverse complemented for the bottom strand (in `ws.rc`).
    pub fn block<'s>(&self, seqs: &'s [Seq], c: &Call, rc: &'s mut Vec<u8>) -> &'s [u8] {
        let top = &seqs[c.seq].dsq[c.start - 1..c.end];
        if !c.bottom {
            return top;
        }
        let abc = self.hmm.alphabet;
        rc.clear();
        rc.extend(top.iter().rev().map(|&x| abc.complement(x).unwrap()));
        rc
    }

    /// The filters of `p7_Pipeline_LongTarget` and `p7_pli_postSSV_LongTarget` on one block:
    /// the windows that pass Viterbi, in the order HMMER scores them.
    pub fn filter_call(&self, ws: &mut Work, dsq: &[u8], mut st: Option<&mut Stages>) -> Filtered {
        let mut out = Filtered::default();
        if dsq.is_empty() {
            return out;
        }
        let (ev, th, ml) = (&self.ev, &self.th, self.max_length);
        let om = &mut ws.om;
        om.reconfig_msv_length(ml);
        let mut wins = Vec::new();
        match &self.ssv_rows {
            Some(rows) => {
                let (sd, t) = (&self.sd, self.ssv_thresh);
                let p = lt::SsvParams::new(om);
                ssv_scan(&p, sd, rows, dsq, t, &mut ws.ssv_dp, &mut wins);
            }
            None => lt::ssv_longtarget_scalar(om, &self.sd, dsq, self.ssv_thresh, &mut wins),
        }
        if let Some(s) = st.as_deref_mut() {
            s.ssv_thresh = self.ssv_thresh;
            s.ssv = wins.clone();
        }
        if wins.is_empty() {
            return out;
        }
        lt::extend_and_merge(&mut wins, &self.sd, ml, 0.0);
        if let Some(s) = st.as_deref_mut() {
            s.merged = wins.clone();
        }
        for w in &wins {
            let sub = &dsq[w.n as usize - 1..(w.n + w.length) as usize - 1];
            let len = sub.len();
            ws.bg.set_length(len);
            let nullsc = ws.bg.null_one(len);
            om.reconfig_msv_length(len);
            let usc = ws.filters.msv(om, sub).score().unwrap();
            let p = to_f32(gumbel_surv(
                ftz(usc - nullsc) as f64 / LOG2,
                ev.msv_mu as f64,
                ev.msv_lambda as f64,
            ));
            let pass = p as f64 <= th.f1;
            let mut stage = MsvStage {
                w: *w,
                nullsc,
                usc,
                p,
                pass,
                bias: None,
                vit: None,
            };
            if pass {
                out.past_msv += len as u64;
                self.post_ssv(
                    om,
                    &mut ws.bg,
                    sub,
                    w.n as usize,
                    nullsc,
                    usc,
                    &mut out,
                    &mut stage,
                    &mut ws.vit_dp,
                    &mut ws.vit_rows_dp,
                );
            }
            if let Some(s) = st.as_deref_mut() {
                s.msv.push(stage);
            }
        }
        out
    }

    /// `p7_pli_postSSV_LongTarget` up to the Viterbi windows.
    #[allow(clippy::too_many_arguments)]
    fn post_ssv(
        &self,
        om: &mut OProfile,
        bg: &mut Bg,
        sub: &[u8],
        start: usize,
        nullsc: f32,
        usc: f32,
        out: &mut Filtered,
        stage: &mut MsvStage,
        #[cfg_attr(not(x86simd), allow(unused_variables))] vit_dp: &mut VitDp,
        vit_rows_dp: &mut Vec<crate::dp::striped16::W8>,
    ) {
        let (ev, th, ml) = (&self.ev, &self.th, self.max_length);
        let len = sub.len();
        let f1_l = len.min(self.o.b1);
        let f2_l = len.min(self.o.b2);
        let bias = if th.do_biasfilter {
            // bg is already set to the window's length
            let bias = ftz(bg.filter_score(sub) - nullsc);
            let r = if f1_l > len {
                1.0
            } else {
                ftz(f1_l as f32 / len as f32)
            };
            let filtersc = ftz(nullsc + ftz(bias * r));
            let seq_score = to_f32(ftz(usc - filtersc) as f64 / LOG2);
            let p = gumbel_surv(seq_score as f64, ev.msv_mu as f64, ev.msv_lambda as f64);
            stage.bias = Some((filtersc, p, p <= th.f1));
            if p > th.f1 {
                return;
            }
            bias
        } else {
            0.0
        };
        out.past_bias += len as u64;
        let loc = len.min(ml);
        bg.set_length(loc);
        let nullsc = bg.null_one(loc);
        let r = if f2_l > len {
            1.0
        } else {
            ftz(f2_l as f32 / len as f32) as f64
        };
        let filtersc = to_f32(nullsc as f64 + bias as f64 * r);
        om.reconfig_rest_length(loc);
        let thresh = lt::vit_threshold(om, filtersc, self.invp_f2);
        let mut wins = Vec::new();
        match (&self.vit_prof, &self.vit_rows) {
            #[cfg(x86simd)]
            (Some(p), _) => lt::vit_longtarget_avx2(om, p, sub, thresh, vit_dp, &mut wins),
            (_, Some(p)) => {
                crate::dp::striped16::vit_longtarget(om, p, sub, thresh, vit_rows_dp, &mut wins)
            }
            _ => lt::vit_longtarget_scalar(om, sub, thresh, &mut wins),
        }
        let raw = wins.clone();
        lt::extend_and_merge(&mut wins, &self.sd, ml, 0.5);
        lt::split_long(&mut wins, ml);
        for (i, w) in wins.iter().enumerate() {
            // (split windows go at the end of the list, so this can exceed the length)
            let ovl = match i {
                0 => 0,
                _ => (wins[i - 1].n + wins[i - 1].length - w.n).max(0) as usize,
            };
            out.past_vit = (out.past_vit + w.length as u64).wrapping_sub(ovl as u64);
            out.jobs.push(Job {
                start: start + w.n as usize - 1,
                len: w.length as usize,
                ovl,
            });
        }
        stage.vit = Some(VitStage {
            filtersc,
            thresh,
            raw,
            windows: wins,
        });
    }

    /// `p7_pli_postViterbi_LongTarget` for every window of one block, with the profile's
    /// Forward emissions at generation `g0`: the hits, in HMMER's order, and whether an
    /// envelope was rescored (so the next block starts a generation later).
    #[allow(clippy::too_many_arguments)]
    pub fn score_call(
        &self,
        ws: &mut Work,
        g: Gen,
        seqs: &[Seq],
        c: &Call,
        seqidx: usize,
        dsq: &[u8],
        jobs: &[Job],
        hits: &mut Vec<Hit>,
        mut st: Option<&mut Stages>,
    ) -> Result<Scored> {
        ws.om.set_rfv(g.rfv);
        let mut rp = Reparam {
            abc: self.hmm.alphabet,
            bgf: &self.bg.f,
            fwd_em: g.em,
            revert_rfv: g.next,
            mm: self.hmm.mm.as_deref(),
            reverted: false,
        };
        let sq = &seqs[c.seq];
        let mut past_fwd = 0u64;
        let mut prev_passed = false;
        for j in jobs {
            let sub = &dsq[j.start - 1..j.start - 1 + j.len];
            let fs = self.post_viterbi(ws, sub, j.start, sq, c, seqidx, &mut rp, hits)?;
            // a window that passed Forward has its overlap with the one before it taken off,
            // if that one passed too (and came from the same SSV window)
            if fs.pass {
                let ovl = if prev_passed { j.ovl as u64 } else { 0 };
                past_fwd = (past_fwd + j.len as u64).wrapping_sub(ovl);
            }
            prev_passed = fs.pass;
            if let Some(s) = st.as_deref_mut() {
                s.fwd.push(fs);
            }
        }
        Ok(Scored {
            rescored: rp.reverted,
            past_fwd,
        })
    }

    /// One window of [`score_call`](Self::score_call), once the emissions are at their fixed
    /// point (`g.next` is `g.rfv`, which `ws.om` holds) or are never reverted (`--nonull2`),
    /// so that its hits don't depend on the windows before it. Whether it passed Forward.
    #[allow(clippy::too_many_arguments)]
    pub fn score_window(
        &self,
        ws: &mut Work,
        g: Gen,
        seqs: &[Seq],
        c: &Call,
        dsq: &[u8],
        j: &Job,
        hits: &mut Vec<Hit>,
    ) -> Result<bool> {
        let mut rp = Reparam {
            abc: self.hmm.alphabet,
            bgf: &self.bg.f,
            fwd_em: g.em,
            revert_rfv: g.next,
            mm: self.hmm.mm.as_deref(),
            reverted: false,
        };
        let sub = &dsq[j.start - 1..j.start - 1 + j.len];
        let fs = self.post_viterbi(ws, sub, j.start, &seqs[c.seq], c, c.seq, &mut rp, hits)?;
        Ok(fs.pass)
    }

    /// [`score_window`](Self::score_window) on several windows (each with its block's call
    /// and residues), their parser Forward and Backward in batches ([`forward_batch`], two
    /// per 256-bit register): each window's hits, and whether it passed Forward, as
    /// `score_window` gives them (and the same first error).
    ///
    /// # Errors
    ///
    /// [`Error::Input`] when Forward or Backward fails for numeric range on a window.
    pub fn score_windows(
        &self,
        ws: &mut Work,
        g: Gen,
        seqs: &[Seq],
        wins: &[(&Call, &[u8], &Job)],
        out: &mut Vec<(Vec<Hit>, bool)>,
    ) -> Result<()> {
        let n = wins.len();
        if ws.fwds.len() < n {
            ws.fwds.resize_with(n, FMatrix::new);
            ws.bcks.resize_with(n, FMatrix::new);
        }
        let subs: Vec<&[u8]> = wins
            .iter()
            .map(|(_, dsq, j)| &dsq[j.start - 1..j.start - 1 + j.len])
            .collect();
        let filtersc: Vec<f32> = subs
            .iter()
            .map(|sub| self.fwd_filtersc(&mut ws.bg, sub))
            .collect();
        let xf: Vec<_> = subs
            .iter()
            .map(|sub| {
                ws.om.reconfig_rest_length(sub.len());
                ws.om.xf
            })
            .collect();
        let mut fj: Vec<FwdJob> = subs
            .iter()
            .zip(&xf)
            .zip(ws.fwds.iter_mut())
            .map(|((&dsq, &xf), mx)| FwdJob {
                dsq,
                xf,
                rf: None,
                mx,
                sc: Ok(0.0),
            })
            .collect();
        forward_batch(&ws.om, &mut fj, false);
        let fsc: Vec<_> = fj.iter().map(|j| j.sc).collect();
        drop(fj);
        let stages: Vec<Option<FwdStage>> = (0..n)
            .map(|w| {
                let sc = fsc[w].ok()?;
                Some(self.fwd_stage(wins[w].2.start, subs[w].len(), sc, filtersc[w]))
            })
            .collect();
        let passed: Vec<usize> = (0..n)
            .filter(|&w| stages[w].as_ref().is_some_and(|s| s.pass))
            .collect();
        let mut bj: Vec<BckJob> = passed
            .iter()
            .zip(ws.bcks.iter_mut())
            .map(|(&w, bck)| BckJob {
                dsq: subs[w],
                xf: xf[w],
                rf: None,
                fwd: &ws.fwds[w],
                bck,
                sc: Ok(0.0),
            })
            .collect();
        backward_batch(&ws.om, &mut bj, false);
        let bsc: Vec<_> = bj.iter().map(|j| j.sc).collect();
        drop(bj);
        // domain definition: every window's envelopes first, then all of them rescored
        // together (their full Forward/Backward paired), then each window's domains and hits
        let mut rp = Reparam {
            abc: self.hmm.alphabet,
            bgf: &self.bg.f,
            fwd_em: g.em,
            revert_rfv: g.next,
            mm: self.hmm.mm.as_deref(),
            reverted: false,
        };
        let null2 = self.th.do_null2;
        let mut regions: Vec<(&[u8], LongRegions)> = Vec::new();
        let mut b = 0;
        for w in 0..n {
            let sq = &seqs[wins[w].0.seq];
            let Some(fs) = &stages[w] else {
                return Err(self.range("Forward", sq));
            };
            if fs.pass {
                bsc[b].map_err(|_| self.range("Backward", sq))?;
                ws.om.reconfig_rest_length(subs[w].len());
                ws.ddef.reuse();
                let (fwd, bck) = (&ws.fwds[w], &ws.bcks[b]);
                let r = ws
                    .ddef
                    .regions_long(subs[w], &ws.om, fwd, bck)
                    .map_err(|_| self.range("domain definition", sq))?;
                regions.push((subs[w], r));
                b += 1;
            }
        }
        let rows = regions
            .iter()
            .map(|(_, r)| DomainDef::longest_region(r))
            .max()
            .unwrap_or(0);
        let lent = lend(&ws.lender, &mut ws.ddef, self.hmm.m, rows);
        let plans = ws
            .ddef
            .plan_long_batch(&mut ws.om, null2.then_some(&mut rp), &regions);
        let mut plans: Vec<(&[u8], LongPlan)> =
            regions.iter().map(|(sub, _)| *sub).zip(plans).collect();
        ws.ddef
            .rescore_long_batch(&mut ws.om, null2.then_some(&rp), &mut plans);
        let mut plans = plans.into_iter();
        for (w, fs) in stages.iter().enumerate() {
            let pass = fs.as_ref().unwrap().pass;
            let mut hits = Vec::new();
            if pass {
                let (c, _, job) = wins[w];
                ws.ddef.finish_long(plans.next().unwrap().1);
                let sq = &seqs[c.seq];
                self.hits_from(&mut ws.bg, &ws.ddef, job.start, sq, c, c.seq, &mut hits);
            }
            out.push((hits, pass));
        }
        give_back(lent, &mut ws.ddef);
        Ok(())
    }

    /// The error HMMER's `eslERANGE` becomes.
    fn range(&self, what: &str, sq: &Seq) -> Error {
        Error::Input(format!(
            "{what} failed (numeric range) for model {}, target {}",
            self.hmm.name, sq.name
        ))
    }

    /// The window's filter score for the Forward filter (null model at the window's length,
    /// plus its share of the bias).
    fn fwd_filtersc(&self, bg: &mut Bg, sub: &[u8]) -> f32 {
        let len = sub.len();
        let f3_l = len.min(self.o.b3);
        bg.set_length(len);
        let nullsc = bg.null_one(len);
        let bias = if self.th.do_biasfilter {
            ftz(bg.filter_score(sub) - nullsc)
        } else {
            0.0
        };
        let r = if f3_l > len {
            1.0
        } else {
            ftz(f3_l as f32 / len as f32) as f64
        };
        to_f32(nullsc as f64 + bias as f64 * r)
    }

    /// The Forward filter's verdict on a window.
    fn fwd_stage(&self, start: usize, len: usize, fwdsc: f32, filtersc: f32) -> FwdStage {
        let ev = &self.ev;
        let seq_score = to_f32(ftz(fwdsc - filtersc) as f64 / LOG2);
        let p = exp_surv(seq_score as f64, ev.fwd_tau as f64, ev.fwd_lambda as f64);
        FwdStage {
            start,
            len,
            fwdsc,
            p,
            pass: p <= self.th.f3,
            doms: Vec::new(),
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn post_viterbi(
        &self,
        ws: &mut Work,
        sub: &[u8],
        window_start: usize,
        sq: &Seq,
        c: &Call,
        seqidx: usize,
        rp: &mut Reparam,
        hits: &mut Vec<Hit>,
    ) -> Result<FwdStage> {
        let len = sub.len();
        let filtersc = self.fwd_filtersc(&mut ws.bg, sub);
        ws.om.reconfig_rest_length(len);
        let fwdsc =
            forward(&ws.om, sub, &mut ws.fwd, false).map_err(|_| self.range("Forward", sq))?;
        let mut fs = self.fwd_stage(window_start, len, fwdsc, filtersc);
        if !fs.pass {
            return Ok(fs);
        }
        backward(&ws.om, sub, &ws.fwd, &mut ws.bck, false)
            .map_err(|_| self.range("Backward", sq))?;
        let (fwd, bck) = (&ws.fwd, &ws.bck);
        fs.doms = self.domains(
            &mut ws.om,
            &mut ws.bg,
            &mut ws.ddef,
            &ws.lender,
            fwd,
            bck,
            sub,
            window_start,
            sq,
            c,
            seqidx,
            rp,
            hits,
        )?;
        Ok(fs)
    }

    /// Domain definition on a window that passed Forward (`oxf`, `oxb` its parser matrices,
    /// `om` at its length) and its hits: the domains as found (for the stage dumps).
    #[allow(clippy::too_many_arguments)]
    fn domains(
        &self,
        om: &mut OProfile,
        bg: &mut Bg,
        ddef: &mut DomainDef,
        lender: &Option<std::sync::Arc<dyn MatLender>>,
        oxf: &FMatrix,
        oxb: &FMatrix,
        sub: &[u8],
        window_start: usize,
        sq: &Seq,
        c: &Call,
        seqidx: usize,
        rp: &mut Reparam,
        hits: &mut Vec<Hit>,
    ) -> Result<Vec<Domain>> {
        ddef.reuse();
        let mut rp = self.th.do_null2.then_some(rp);
        // by_posterior_heuristics_long, with the full matrices lent once the regions are known
        let regions = ddef
            .regions_long(sub, om, oxf, oxb)
            .map_err(|_| self.range("domain definition", sq))?;
        let lent = lend(
            lender,
            ddef,
            self.hmm.m,
            DomainDef::longest_region(&regions),
        );
        let [plan] = ddef
            .plan_long_batch(om, rp.as_deref_mut(), &[(sub, regions)])
            .try_into()
            .unwrap();
        let mut plans = [(sub, plan)];
        ddef.rescore_long_batch(om, rp.as_deref(), &mut plans);
        let [(_, plan)] = plans;
        ddef.finish_long(plan);
        give_back(lent, ddef);
        if ddef.nregions == 0 || ddef.nenvelopes == 0 {
            return Ok(Vec::new());
        }
        self.hits_from(bg, ddef, window_start, sq, c, seqidx, hits);
        Ok(ddef.dcl.clone())
    }

    /// The hits of a window's domains (`ddef` as domain definition left it).
    #[allow(clippy::too_many_arguments)]
    fn hits_from(
        &self,
        bg: &mut Bg,
        ddef: &DomainDef,
        window_start: usize,
        sq: &Seq,
        c: &Call,
        seqidx: usize,
        hits: &mut Vec<Hit>,
    ) {
        let (ev, th, ml) = (&self.ev, &self.th, self.max_length);
        let (tau, lambda) = (ev.fwd_tau as f64, ev.fwd_lambda as f64);
        if ddef.nregions == 0 || ddef.nenvelopes == 0 {
            return;
        }

        let mli = ml as i64;
        let seq_start = if c.bottom { c.end } else { c.start } as i64;
        let ws0 = window_start as i64;
        let coord = |x: usize| {
            if c.bottom {
                (seq_start - (ws0 + x as i64) + 2) as usize
            } else {
                (x as i64 + seq_start + ws0 - 2) as usize
            }
        };
        for d in &ddef.dcl {
            let env_len = (d.jenv - d.ienv + 1) as i64;
            let ali_len = (d.jali - d.iali + 1) as i64;
            if ali_len < 8 {
                continue;
            }
            // the score as though the hit came from a window of max_length
            let mut bitscore = d.envsc;
            bitscore = to_f32(bitscore as f64 - 2.0 * log(2.0 / (env_len + 2) as f64));
            bitscore = to_f32(bitscore as f64 + 2.0 * log(2.0 / (mli + 2) as f64));
            let lr = log(ftz(env_len as f32 / (env_len + 2) as f32) as f64);
            bitscore = to_f32(bitscore as f64 - (env_len - ali_len) as f64 * lr);
            let lr = log(ftz(mli as i32 as f32 / (mli + 2) as i32 as f32) as f64);
            bitscore = to_f32(bitscore as f64 + (mli.max(env_len) - ali_len) as f64 * lr);
            let l2 = ml.max(env_len as usize);
            bg.set_length(l2);
            let nullsc = bg.null_one(l2);
            let dom_score = to_f32(ftz(bitscore - nullsc) as f64 / LOG2);
            let dom_lnp = exp_logsurv(dom_score as f64, tau, lambda);
            let pre_score = to_f32(bitscore as f64 / LOG2);
            let mut dom = d.clone();
            dom.ienv = coord(d.ienv);
            dom.jenv = coord(d.jenv);
            dom.iali = coord(d.iali);
            dom.jali = coord(d.jali);
            dom.dombias = d.domcorrection;
            dom.bitscore = dom_score;
            dom.lnp = dom_lnp;
            let mut hit = Hit {
                name: sq.name.clone(),
                acc: None,
                desc: (!sq.desc.is_empty()).then(|| sq.desc.clone()),
                seqidx,
                l: sq.dsq.len(),
                m: self.hmm.m,
                sortkey: 0.0,
                score: dom_score,
                pre_score,
                sum_score: dom_score,
                lnp: dom_lnp,
                pre_lnp: exp_logsurv(pre_score as f64, tau, lambda),
                sum_lnp: dom_lnp,
                nexpected: 0.0,
                nregions: 0,
                nclustered: 0,
                noverlaps: 0,
                nenvelopes: 0,
                reported: false,
                included: false,
                nreported: 0,
                nincluded: 0,
                best_domain: 0,
                dcl: vec![dom],
            };
            if th.use_bit_cutoffs {
                // (bit-score cutoffs: no E-value is involved)
                if th.target_reportable(hit.score, hit.lnp, 1.0) {
                    hit.reported = true;
                    hit.included = th.target_includable(hit.score, hit.lnp, 1.0);
                }
                let d0 = &mut hit.dcl[0];
                if th.domain_reportable(d0.bitscore, d0.lnp, 1.0) {
                    d0.is_reported = true;
                    d0.is_included = th.domain_includable(d0.bitscore, d0.lnp, 1.0);
                }
            }
            hits.push(hit);
        }
    }
}

fn new_ddef(seed: u32) -> DomainDef {
    if seed == 0 {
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

/// What nhmmer's pipeline statistics count for one query: targets, residues searched (each
/// strand counted), residues that passed each filter (`pos_past_*`), and hits before
/// duplicates are removed.
///
/// The residue counts follow HMMER's, including its double counting of windows that overlap.
#[derive(Clone, Copy, Debug, Default)]
pub struct LongCounts {
    /// Target sequences searched.
    pub nseqs: u64,
    /// Residues searched: each sequence's length times the strands searched.
    pub nres: u64,
    /// Residues in windows that passed the SSV and MSV filters (`pos_past_msv`).
    pub past_msv: u64,
    /// Residues in windows that passed the bias filter (`pos_past_bias`).
    pub past_bias: u64,
    /// Residues in windows that passed the Viterbi filter (`pos_past_vit`).
    pub past_vit: u64,
    /// Residues in windows that passed the Forward filter (`pos_past_fwd`).
    pub past_fwd: u64,
    /// Hits found, before duplicates are removed.
    pub n_hits: u64,
}

/// The hits of one query against all targets, with E-values, duplicates removed (flagged),
/// sorted and thresholded.
///
/// Each hit has one domain (`dcl[0]`), whose coordinates are on the top strand: a hit on the
/// reverse complement has `iali > jali`. A hit's E-value is [`evalue`]`(hit)`, `exp(lnp)`.
#[derive(Clone, Debug)]
pub struct LongResult {
    /// Every hit, duplicates included, by E-value (best first), then target name, strand (top
    /// first) and start.
    pub hits: Vec<Hit>,
    /// `p7_IS_DUPLICATE` per hit: a duplicate is never reported or included.
    pub dup: Vec<bool>,
    /// The number of hits reported.
    pub nreported: usize,
    /// The number of hits included.
    pub nincluded: usize,
    /// The database size the E-values use, in residues: `nres`, or `-Z` megabases (doubled for
    /// both strands).
    pub res_cnt: i64,
    /// The model's window length ([`max_length`]).
    pub max_length: usize,
    /// The pipeline statistics.
    pub counts: LongCounts,
}

/// Windows per batch once the emissions are at their fixed point: their parsers run on the
/// paired kernels (several slots, refilled as windows finish).
pub(crate) const WINDOW_BATCH: usize = 8;

/// Whether windows are scored in batches; `MMHM_NOPAIR` scores them one at a time (for
/// comparisons).
pub(crate) fn pair_windows() -> bool {
    static OK: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *OK.get_or_init(|| std::env::var_os("MMHM_NOPAIR").is_none())
}

/// Searches one DNA or RNA query model against every target, on the current rayon pool:
/// what nhmmer's serial loop (`--cpu 0`) gives, whatever the number of threads.
///
/// The targets' residues are digital codes of the model's alphabet ([`Seq::dsq`]), as
/// [`crate::seqfile::read_fasta`] reads them. A hit's coordinates are 1-based on the top
/// strand of its target ([`crate::tophits::Hit::seqidx`] is the target's index in `seqs`).
///
/// # Errors
///
/// [`Error::Input`] when the model is not a DNA or RNA model, has no E-value parameters, or
/// lacks the cutoffs `o.cutoff` asks for, or when Forward or Backward fails for numeric range
/// (HMMER's `eslERANGE`) on a window.
///
/// # Examples
///
/// The Dfam model MADE1 against 4 kb of the test target, both strands:
///
/// ```
/// use mmhm::HmmReader;
/// use mmhm::pipeline::longtarget::{LongOptions, evalue, nhmmer};
/// use mmhm::seqfile::{Seq, read_fasta};
///
/// # let (hmm_path, seq_path) = ("tests/data/models/MADE1.hmm", "tests/data/seqs/dna_target.fa");
/// let hmm = HmmReader::open(hmm_path)?.read()?.expect("one model");
/// let target = &read_fasta(seq_path, hmm.alphabet)?[0];
/// // residues 300,001..=304,000 (1-based)
/// let part = Seq {
///     name: "part".into(),
///     desc: String::new(),
///     dsq: target.dsq[300_000..304_000].to_vec(),
/// };
/// let res = nhmmer(&hmm, &[part], &LongOptions::default())?;
/// assert_eq!(res.counts.nres, 8_000); // both strands
/// let top = &res.hits[0];
/// let d = &top.dcl[0];
/// assert_eq!((d.iali, d.jali), (2390, 2466)); // top strand: 302,390..=302,466 of the target
/// assert!(evalue(top) < 1e-10);
/// # Ok::<(), mmhm::Error>(())
/// ```
pub fn nhmmer(hmm: &Hmm, seqs: &[Seq], o: &LongOptions) -> Result<LongResult> {
    nhmmer_with(hmm, seqs, o, pair_windows())
}

/// [`nhmmer`], with the windows past the fixed point scored in batches (`batch`) or one at a
/// time.
fn nhmmer_with(hmm: &Hmm, seqs: &[Seq], o: &LongOptions, batch: bool) -> Result<LongResult> {
    use rayon::prelude::*;
    let q = LongQuery::new(hmm, o)?;
    let calls = calls(seqs, q.max_length, o.block_length, o.strands);

    // the filters, on every block at once
    let filtered: Vec<Filtered> = calls
        .par_iter()
        .map_init(
            || (q.work(), Vec::new()),
            |(ws, rc), c| {
                let dsq = q.block(seqs, c, rc);
                q.filter_call(ws, dsq, None)
            },
        )
        .collect();
    let mut counts = LongCounts {
        nseqs: seqs.len() as u64,
        ..LongCounts::default()
    };
    for (c, f) in calls.iter().zip(&filtered) {
        counts.nres += c.w() as u64;
        counts.past_msv += f.past_msv;
        counts.past_bias += f.past_bias;
        counts.past_vit = counts.past_vit.wrapping_add(f.past_vit);
    }
    let todo: Vec<usize> = (0..calls.len())
        .filter(|&i| !filtered[i].jobs.is_empty())
        .collect();

    // Forward and domain definition: in order until the emissions reach their fixed point,
    // then on every remaining block at once
    let mut per_call: Vec<Vec<Hit>> = vec![Vec::new(); calls.len()];
    let mut gens = q.generations();
    let mut g0 = 0;
    let mut next = 0;
    if q.th.do_null2 {
        let mut ws = q.work();
        let mut rc = Vec::new();
        while next < todo.len() && !gens.is_fixed(g0) {
            let i = todo[next];
            let c = &calls[i];
            let dsq = q.block(seqs, c, &mut rc);
            let g = gens.get(g0);
            let jobs = &filtered[i].jobs;
            let s = q.score_call(
                &mut ws,
                g,
                seqs,
                c,
                c.seq,
                dsq,
                jobs,
                &mut per_call[i],
                None,
            )?;
            g0 += s.rescored as usize;
            counts.past_fwd = counts.past_fwd.wrapping_add(s.past_fwd);
            next += 1;
        }
    }
    // From there on a window's hits don't depend on the windows before it, so every remaining
    // window is scored at once (a block can hold thousands: rDNA arrays, telomeric repeats).
    let g = gens.get(g0);
    let windows: Vec<(usize, usize)> = todo[next..]
        .iter()
        .flat_map(|&i| (0..filtered[i].jobs.len()).map(move |j| (i, j)))
        .collect();
    // in batches, for the paired parser kernels
    let scored: Vec<Vec<(Vec<Hit>, bool)>> = windows
        .par_chunks(WINDOW_BATCH)
        .map_init(
            || {
                let mut ws = q.work();
                ws.om.set_rfv(g.rfv);
                (ws, Vec::<(usize, Vec<u8>)>::new())
            },
            |(ws, rcs), chunk| {
                // the bottom-strand blocks this batch needs, reverse complemented
                rcs.retain(|(k, _)| chunk.iter().any(|&(i, _)| i == *k));
                for &(i, _) in chunk {
                    if calls[i].bottom && !rcs.iter().any(|(k, _)| *k == i) {
                        let mut rc = Vec::new();
                        q.block(seqs, &calls[i], &mut rc);
                        rcs.push((i, rc));
                    }
                }
                let wins: Vec<(&Call, &[u8], &Job)> = chunk
                    .iter()
                    .map(|&(i, j)| {
                        let c = &calls[i];
                        let dsq = if c.bottom {
                            &rcs.iter().find(|(k, _)| *k == i).unwrap().1[..]
                        } else {
                            &seqs[c.seq].dsq[c.start - 1..c.end]
                        };
                        (c, dsq, &filtered[i].jobs[j])
                    })
                    .collect();
                let mut out = Vec::with_capacity(wins.len());
                if batch {
                    q.score_windows(ws, g, seqs, &wins, &mut out)?;
                } else {
                    for (c, dsq, j) in wins {
                        let mut hits = Vec::new();
                        let pass = q.score_window(ws, g, seqs, c, dsq, j, &mut hits)?;
                        out.push((hits, pass));
                    }
                }
                Ok(out)
            },
        )
        .collect::<Result<_>>()?;
    let scored = scored.into_iter().flatten();
    // what score_call counts: a window that passed Forward has its overlap with the one before
    // it taken off, if that one passed too
    let mut prev = (usize::MAX, false);
    for (&(i, j), (h, pass)) in windows.iter().zip(scored) {
        per_call[i].extend(h);
        if pass {
            let ovl = if prev == (i, true) {
                filtered[i].jobs[j].ovl as u64
            } else {
                0
            };
            let len = filtered[i].jobs[j].len as u64;
            counts.past_fwd = counts.past_fwd.wrapping_add(len).wrapping_sub(ovl);
        }
        prev = (i, pass);
    }

    let hits: Vec<Hit> = per_call.into_iter().flatten().collect();
    counts.n_hits = hits.len() as u64;
    Ok(finish(&q, hits, counts))
}

/// nhmmer's post-processing: E-values over the database size, then
/// `p7_tophits_SortBySeqidxAndAlipos`, `p7_tophits_RemoveDuplicates`,
/// `p7_tophits_SortBySortkey` and `p7_tophits_Threshold`.
// public for pipeline::ltstream; not API
#[doc(hidden)]
pub fn finish(q: &LongQuery, hits: Vec<Hit>, counts: LongCounts) -> LongResult {
    let th = &q.th;
    let res_cnt = match q.o.z {
        Some(z) => {
            let r = (1_000_000.0 * z) as i64;
            if q.o.strands == Strands::Both {
                r * 2
            } else {
                r
            }
        }
        None => counts.nres as i64,
    };
    // p7_tophits_ComputeNhmmerEvalues: lnP += log((float) N / (float) W)
    let adj = log(ftz(res_cnt as f64 as f32 / q.max_length as i32 as f32) as f64);
    let v: Vec<(Hit, bool)> = hits
        .into_iter()
        .map(|mut h| {
            h.lnp += adj;
            h.dcl[0].lnp = h.lnp;
            h.sortkey = -h.lnp;
            (h, false)
        })
        .collect();

    // by sequence, strand (+ first), start, then longer first; `found` keeps the order the
    // hits were found in, which HMMER's sorts start from (th->unsrt)
    let mut found: Vec<usize> = (0..v.len()).collect();
    found.sort_by(|&i, &j| {
        let (a, b) = (&v[i].0, &v[j].0);
        use std::cmp::Ordering::*;
        let key = |h: &Hit| {
            let (s, e) = (h.dcl[0].iali as i64, h.dcl[0].jali as i64);
            if s < e { (1, s, e) } else { (-1, e, s) }
        };
        let (ka, kb) = (key(a), key(b));
        match a.seqidx.cmp(&b.seqidx) {
            Equal => {}
            o => return o,
        }
        if ka.0 != kb.0 {
            return if ka.0 == 1 { Less } else { Greater };
        }
        ka.1.cmp(&kb.1).then(kb.2.cmp(&ka.2))
    });
    let mut slots: Vec<Option<(Hit, bool)>> = v.into_iter().map(Some).collect();
    let mut v: Vec<(Hit, bool)> = found.iter().map(|&i| slots[i].take().unwrap()).collect();
    remove_duplicates(&mut v, th.use_bit_cutoffs);

    // p7_tophits_SortBySortkey: by decreasing sort key, then name, strand (+ first) and start.
    // HMMER sorts the hits in the order they were found (glibc's qsort, a stable merge sort
    // here), so hits that tie on all four (a hit and its duplicate from the next block's
    // overlap) stay in that order, not the order by position.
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

    // p7_tophits_Threshold, long targets: E-values are already over the whole database
    if !th.use_bit_cutoffs {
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
    LongResult {
        hits,
        dup,
        nreported,
        nincluded,
        res_cnt,
        max_length: q.max_length,
        counts,
    }
}

/// `p7_tophits_RemoveDuplicates`: of two overlapping hits on the same strand of a sequence
/// (from overlapping blocks or windows), flag the one with the worse P-value. As in HMMER,
/// each hit is compared with the last one kept, but on name and sequence with its predecessor.
pub(crate) fn remove_duplicates(v: &mut [(Hit, bool)], using_bit_cutoffs: bool) {
    if v.len() < 2 {
        return;
    }
    let span = |h: &Hit| {
        let (s, e) = (h.dcl[0].iali as i32, h.dcl[0].jali as i32);
        if s < e { (s, e, 1) } else { (e, s, -1) }
    };
    let mut j = 0;
    for i in 1..v.len() {
        let (p_j, p_i) = (v[j].0.lnp, v[i].0.lnp);
        let (s_j, e_j, dir_j) = span(&v[j].0);
        let (s_i, e_i, dir_i) = span(&v[i].0);
        let (len_i, len_j) = (e_i - s_i + 1, e_j - s_j + 1);
        let ia = e_i.min(e_j) - s_i.max(s_j) + 1;
        let (di, dj) = (&v[i].0.dcl[0], &v[j].0.dcl[0]);
        let ih = di.hmmto.min(dj.hmmto) as i32 - di.hmmfrom.max(dj.hmmfrom) as i32 + 1;
        let same = v[i].0.name == v[i - 1].0.name && v[i].0.seqidx == v[i - 1].0.seqidx;
        if same
            && dir_i == dir_j
            && ih > 0
            && ((s_i >= s_j - 3 && s_i <= s_j + 3)
                || (e_i >= e_j - 3 && e_i <= e_j + 3)
                || ia as f64 >= len_i as f64 * 0.95
                || ia as f64 >= len_j as f64 * 0.95)
        {
            let remove = if p_i < p_j { j } else { i };
            v[remove].1 = true;
            if using_bit_cutoffs {
                v[remove].0.reported = false;
                v[remove].0.included = false;
            }
            j = if remove == j { i } else { j };
        } else {
            j = i;
        }
    }
}

/// The E-value nhmmer and nhmmscan print for a hit: `exp(lnP)`, the search space being in
/// `lnp` already.
pub fn evalue(h: &Hit) -> f64 {
    exp(h.lnp)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// HMMER's `p7_tophits_SortBySortkey` starts from the order the hits were found, not from
    /// the order by position that duplicate removal used: a hit and a longer one from the same
    /// start (as the next block's overlap finds) tie on sort key, name, strand and start, and
    /// keep the order they were found in (seen with Dfam TE models on organelles).
    #[test]
    fn final_ties_keep_the_order_hits_were_found() {
        let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let hmm = crate::HmmReader::open(data.join("models/MADE1.hmm"))
            .unwrap()
            .read_all()
            .unwrap()
            .remove(0);
        let target = data.join("seqs/dna_target.fa");
        let seqs = crate::seqfile::read_fasta(target.to_str().unwrap(), hmm.alphabet).unwrap();
        let o = LongOptions::default();
        let res = nhmmer(&hmm, &seqs, &o).unwrap();
        let q = LongQuery::new(&hmm, &o).unwrap();
        let mut short = res.hits[0].clone();
        short.seqidx = 0;
        short.dcl[0].iali = 1000;
        short.dcl[0].jali = 1059;
        let mut long = short.clone();
        long.dcl[0].jali = 1060;
        let out = finish(&q, vec![short, long], res.counts);
        let ends: Vec<_> = out.hits.iter().map(|h| h.dcl[0].jali).collect();
        assert_eq!(ends, [1059, 1060]);
        assert_eq!(out.dup, [true, false], "the shorter is the duplicate");
    }

    /// Windows scored in batches (parsers on the paired kernels) give every hit, field and
    /// count that scoring them one at a time gives, with and without `--max` and null2.
    #[test]
    fn batched_windows_match_single() {
        let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let target = data.join("seqs/dna_target.fa");
        let mut nwin = 0;
        for model in ["models/MADE1.hmm", "models/mixed_dna.hmm"] {
            let hmms = crate::HmmReader::open(data.join(model))
                .unwrap()
                .read_all()
                .unwrap();
            let seqs =
                crate::seqfile::read_fasta(target.to_str().unwrap(), hmms[0].alphabet).unwrap();
            for (max, nonull2) in [(false, false), (true, false), (true, true)] {
                let o = LongOptions {
                    max,
                    nonull2,
                    rep: Thresh::E(1e4),
                    ..LongOptions::default()
                };
                for hmm in &hmms {
                    let a = nhmmer_with(hmm, &seqs, &o, false).unwrap();
                    let b = nhmmer_with(hmm, &seqs, &o, true).unwrap();
                    let what = format!("{} max {max} nonull2 {nonull2}", hmm.name);
                    assert_eq!(format!("{:?}", a.hits), format!("{:?}", b.hits), "{what}");
                    assert_eq!(a.dup, b.dup, "{what}");
                    assert_eq!(
                        format!("{:?}", a.counts),
                        format!("{:?}", b.counts),
                        "{what}"
                    );
                    nwin += a.counts.past_fwd;
                }
            }
        }
        assert!(nwin > 0);
    }
}
