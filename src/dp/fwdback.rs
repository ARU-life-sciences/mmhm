//! Forward and Backward in probability space with sparse rescaling (`impl_sse/fwdback.c`), in
//! HMMER's 4-lane striped order so that every sum is formed as HMMER forms it.
//!
//! With `full = false` these are `p7_ForwardParser` / `p7_BackwardParser`: two DP rows, but the
//! special states of every row, which is all domain decoding needs. With `full = true` they
//! are `p7_Forward` / `p7_Backward`, keeping every row for posterior decoding and traceback.
//!
//! Each kernel is written as row steps (begin, one row, end), so that `forward_batch` and
//! `backward_batch` can run two problems at once in the halves of 256-bit registers
//! (`crate::dp::fwdpair`) and finish an unpaired one on the 4-lane rows here. The paired rows
//! do each half's arithmetic exactly as these do, so a problem's result doesn't depend on
//! whether, or with what, it was paired.
//!
//! For library users: [`forward`] and [`backward`] score an unpadded digital sequence against
//! an [`OProfile`] configured for its length, in nats, filling an [`FMatrix`] that can be
//! reused for the next sequence. Full matrices go on to posterior decoding
//! ([`crate::dp::decoding`]) and alignment ([`crate::dp::optacc`]). The scores are HMMER's
//! bit for bit, on every CPU.
//!
//! ```
//! use mmhm::dp::fwdback::{FMatrix, backward, forward};
//! use mmhm::{Bg, HmmReader, Mode, OProfile, Profile, seqfile};
//!
//! # let (hmm_path, fasta) = ("tests/data/models/fn3.hmm", "tests/data/seqs/7LESS_DROME.fa");
//! let hmm = HmmReader::open(hmm_path)?.read()?.unwrap();
//! let seq = &seqfile::read_fasta(fasta, hmm.alphabet)?[0];
//! let gm = Profile::config(&hmm, &Bg::new(hmm.alphabet), 100, Mode::Local);
//! let mut om = OProfile::convert(&gm);
//! om.reconfig_length(seq.dsq.len());
//! let (mut fwd, mut bck) = (FMatrix::new(), FMatrix::new());
//! let f = forward(&om, &seq.dsq, &mut fwd, true).unwrap();
//! let b = backward(&om, &seq.dsq, &fwd, &mut bck, true).unwrap();
//! // Forward and Backward sum over the same paths: the same score but for rounding
//! assert!((f - b).abs() < 1e-3 * f.abs());
//! assert_eq!(fwd.xmx.len(), seq.dsq.len() + 1);
//! # Ok::<(), mmhm::Error>(())
//! ```

use crate::dp::f4::F4;
use crate::float::{ftz, log, to_f32};
use crate::oprofile::{OProfile, nqf, ots, oxs};
use crate::profile::xs;

/// Special-state cells per row (`p7X_NXCELLS`): E N J B C and the row's scale factor, the
/// columns of [`FMatrix::xmx`].
pub mod xc {
    /// The end state E (`p7X_E`).
    pub const E: usize = 0;
    /// The N state (`p7X_N`).
    pub const N: usize = 1;
    /// The J state (`p7X_J`).
    pub const J: usize = 2;
    /// The begin state B (`p7X_B`).
    pub const B: usize = 3;
    /// The C state (`p7X_C`).
    pub const C: usize = 4;
    /// The row's scale factor (`p7X_SCALE`): the row's values were divided by it.
    pub const SCALE: usize = 5;
}

/// The special-state transitions `[E, N, J, C][MOVE, LOOP]` ([`OProfile::xf`]); N, J and C
/// depend on the target length.
pub type Xf = [[f32; 2]; 4];

/// A striped float DP matrix (`P7_OMX`'s float part): per row, `Q` vectors each of M, D and I
/// (interleaved by q, as HMMER's `MMO/DMO/IMO`), and the special states of rows 0..=L.
///
/// Values are probabilities, scaled row by row (sparse rescaling); a row's scale factor is in
/// its `xmx[i][xc::SCALE]`, and their log product in `totscale`. Make one with
/// [`FMatrix::new`] and reuse it: each fill resizes it for the model and sequence, growing
/// the allocation only when needed. A full matrix holds `(L+1) * 3 * Q` four-float vectors.
#[derive(Clone, Debug, Default)]
pub struct FMatrix {
    /// Vectors per row segment (`p7O_NQF(M)`).
    pub q: usize,
    /// Rows held: 2 for a parser, L+1 for a full matrix.
    pub rows: usize,
    /// Whether all rows are held.
    pub full: bool,
    /// Sequence length of the last fill.
    pub l: usize,
    // the cells as the kernels' 4-lane vectors (crate::dp::f4::F4), read by src/dp, src/align
    // and src/domaindef; not API
    #[doc(hidden)]
    pub dp: Vec<F4>,
    /// Special states per row 0..=L.
    pub xmx: Vec<[f32; 6]>,
    /// Log of the product of all scale factors.
    pub totscale: f32,
    /// Backward only: it outgrew Forward's scale factors and chose its own.
    pub has_own_scales: bool,
}

impl FMatrix {
    /// An empty matrix; [`forward`] and [`backward`] size it.
    pub fn new() -> FMatrix {
        FMatrix::default()
    }

    pub(crate) fn resize(&mut self, q: usize, l: usize, full: bool) {
        self.q = q;
        self.l = l;
        self.full = full;
        self.rows = if full { l + 1 } else { 2 };
        let n = self.rows * 3 * q;
        if self.dp.len() < n {
            self.dp.resize(n, F4::zero());
        }
        if self.xmx.len() < l + 1 {
            self.xmx.resize(l + 1, [0.0; 6]);
        }
        self.has_own_scales = false;
    }

    /// The stored row holding sequence row `i`.
    #[inline(always)]
    pub(crate) fn row(&self, i: usize) -> usize {
        if self.full { i } else { i & 1 }
    }

    // index into the hidden `dp`, for src/dp and src/align; not API
    #[doc(hidden)]
    /// Index of row `r`'s M vector at segment `q` (D and I follow).
    #[inline(always)]
    pub fn at(&self, r: usize, q: usize) -> usize {
        (r * self.q + q) * 3
    }

    // F4 vectors of the hidden `dp`, for src/dp and src/align; not API
    #[doc(hidden)]
    /// Sequence row `i`'s M, D, I vectors at segment `q` (full matrices).
    #[inline(always)]
    pub fn mdi(&self, i: usize, q: usize) -> [F4; 3] {
        let a = self.at(self.row(i), q);
        [self.dp[a], self.dp[a + 1], self.dp[a + 2]]
    }
}

/// Forward or Backward failed in a way HMMER reports as `eslERANGE`: the final score is not a
/// finite, positive probability.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DpRange {
    /// The score is NaN ("forward score is NaN").
    Nan,
    /// The score underflowed to 0 for a nonempty target ("forward score underflow").
    Underflow,
    /// The score overflowed to infinity ("forward score overflow").
    Overflow,
}

pub(crate) const M_: usize = 0;
pub(crate) const D_: usize = 1;
pub(crate) const I_: usize = 2;

/// The transition vectors: 7 per segment (`ots` order), then the Q DD vectors.
#[inline(always)]
pub(crate) fn tvec(om: &OProfile) -> &[F4] {
    &om.tf4
}

/// The match odds of residue `x` at segment `q`.
#[inline(always)]
pub(crate) fn rvec(om: &OProfile, x: u8, q: usize) -> F4 {
    om.rf4[x as usize * nqf(om.m) + q]
}

/// The per-segment transitions (7 each) and the DD vectors, with their lengths checked once.
#[inline(always)]
pub(crate) fn trans(om: &OProfile, nq: usize) -> (&[[F4; 7]], &[F4]) {
    let (tq, _) = om.tf4[..7 * nq].as_chunks::<7>();
    let tdd = &om.tf4[7 * nq..8 * nq];
    (tq, tdd)
}

/// Residue `x`'s Q match-odds vectors in the emission table `rf` (laid out as `om.rf4`).
#[inline(always)]
pub(crate) fn odds_in(rf: &[F4], x: u8, nq: usize) -> &[F4] {
    &rf[x as usize * nq..][..nq]
}

/// Stored rows `a` (read) and `b` (written) of `dp`, as `[M, D, I]` per segment.
#[inline(always)]
pub(crate) fn rows2(dp: &mut [F4], nq: usize, a: usize, b: usize) -> (&[[F4; 3]], &mut [[F4; 3]]) {
    let n3 = 3 * nq;
    let (ra, rb): (&[F4], &mut [F4]) = if a < b {
        let (x, y) = dp.split_at_mut(b * n3);
        (&x[a * n3..][..n3], &mut y[..n3])
    } else {
        let (x, y) = dp.split_at_mut(a * n3);
        (&y[..n3], &mut x[b * n3..][..n3])
    };
    (ra.as_chunks::<3>().0, rb.as_chunks_mut::<3>().0)
}

/// Stored row `r` of `dp`, as `[M, D, I]` per segment.
#[inline(always)]
pub(crate) fn row_mut(dp: &mut [F4], nq: usize, r: usize) -> &mut [[F4; 3]] {
    dp[r * 3 * nq..][..3 * nq].as_chunks_mut::<3>().0
}

// ---------------------------------------------------------------------------------------------
// When the flush can be skipped
//
// HMMER runs with FTZ, so every product here is flushed (`mul_ftz_nn`: a multiply, a compare
// and a mask). A plain multiply gives the same bits whenever the product isn't a positive
// subnormal, which holds if each factor is 0 or at least some bound and the product of the
// bounds is normal (rounding is monotone). The bounds are worked out per row from the model's
// smallest transitions and odds and from the special states, which are exact scalars: in local
// mode every real M cell of a Forward row is at least `xB * min tBM * min odds`, the D and I
// cells that aren't 0 follow from that, and every M and D cell of a Backward row is at least
// `xE`. A loop whose products are all proven normal or 0 runs with plain multiplies; any other
// runs flushed, as before. Either way every value is the same.
//
// The D->D passes 2-4 also stop once every lane's carried value is below half the spacing of
// floats at the smallest D cell it can reach: from there on it can't change any cell (adding
// less than half an ulp rounds back), so HMMER's passes change nothing either.
//
// Two kinds of bound on a set of cells: `nz` b, each cell is 0, NaN, +inf or >= b (b = +inf:
// none is finite and nonzero; b = 0: nothing known); `lo` b, each cell (of the real nodes 1..=M,
// the padding being 0, unless said otherwise) is >= b or NaN. A `lo` bound is also an `nz` one.
// Products need the parameters' signs clear: a -0 would give -0 where the flush gives +0.

const INF: f32 = f32::INFINITY;

/// Steps of the D->D passes 2-4 between the checks of the carried values (the paired kernels'
/// too): a plan's plain steps are those up to the next check.
pub(crate) const BLK: usize = 4;

/// DD's index in [`TBounds`]'s smallest transitions (after the 7 kinds in `ots` order).
const DD: usize = 7;

/// `nz` bound of the products of cells with `nz` bounds `a` and `b`.
#[inline(always)]
fn nz_mul(a: f32, b: f32) -> f32 {
    if a == INF || b == INF {
        INF
    } else {
        ftz(a * b)
    }
}

/// `lo` bound of the products of cells with `lo` bounds `a` and `b`.
#[inline(always)]
fn lo_mul(a: f32, b: f32) -> f32 {
    let p = a * b;
    if p.is_nan() { 0.0 } else { ftz(p) }
}

/// `nz` bound of a scalar.
#[inline(always)]
fn nz_of(x: f32) -> f32 {
    if x.to_bits() == 0 {
        INF
    } else if x > 0.0 {
        x
    } else {
        0.0
    }
}

/// `lo` bound of a scalar.
#[inline(always)]
fn lo_of(x: f32) -> f32 {
    if x > 0.0 { x } else { 0.0 }
}

/// Half the spacing of floats above `x`, for finite `x` >= FLT_MIN (else 0): adding anything
/// less to a float >= `x` gives that float back.
#[inline(always)]
fn half_gap(x: f32) -> f32 {
    if x.is_finite() && x >= f32::MIN_POSITIVE {
        f32::from_bits(x.to_bits() & 0x7f80_0000) * (1.0 / 16_777_216.0)
    } else {
        0.0
    }
}

/// The model's side of the bounds: the smallest nonzero transition of each kind (`ots` order,
/// then DD; +inf if none) and where the model has zeros.
#[derive(Clone, Debug)]
pub(crate) struct TBounds {
    t: [f32; 8],
    /// Every transition is +0 or positive (not -0, negative or NaN): else nothing is skipped.
    ok: bool,
    /// tBM(k) > 0 at every real node (local mode).
    bm_all: bool,
    /// Every D cell that isn't 0 has an M->D move into it: tMD(k) > 0 wherever tDD(k) > 0, and
    /// both 0 in the padding.
    d_ok: bool,
    /// Every Forward I cell that isn't 0 has an M->I move into it: tMI(k) > 0 wherever tII(k) > 0,
    /// and both 0 in the padding.
    i_ok: bool,
    /// Every Backward I cell that isn't 0 has an I->M move out: tIM(k+1) > 0 wherever tII(k) > 0
    /// (k < M), and tII(k) = 0 from M on.
    bi_ok: bool,
    /// Every tDD <= 1, so a value carried along D->D only shrinks.
    dd_le1: bool,
}

/// One residue's side: the smallest nonzero match odds (+inf if none), whether every real
/// node's odds are > 0 and the padding's 0, and whether all are +0 or positive (else nothing
/// is skipped on its rows).
#[derive(Clone, Copy, Debug)]
pub(crate) struct RBound {
    nz: f32,
    all: bool,
    ok: bool,
}

/// What Forward and Backward know of a profile's parameters ([`OProfile::fb`]): the
/// transitions' bounds and those of each residue's odds in `rf4`.
#[derive(Clone, Debug)]
pub(crate) struct FbBounds {
    pub(crate) t: TBounds,
    pub(crate) r: Vec<RBound>,
}

/// Node `k`'s (1-based) lane in striped vectors `v` of `nq` per row.
#[inline(always)]
fn lane(v: &[F4], nq: usize, k: usize) -> f32 {
    v[(k - 1) % nq].to_array()[(k - 1) / nq]
}

/// Is `v` +0, positive or +inf?
#[inline(always)]
fn nonneg(v: f32) -> bool {
    v >= 0.0 && !v.is_sign_negative()
}

impl TBounds {
    pub(crate) fn new(om: &OProfile) -> TBounds {
        let (m, nq) = (om.m, nqf(om.m));
        let (tq, tdd) = trans(om, nq);
        let tk: Vec<Vec<F4>> = (0..7).map(|j| tq.iter().map(|t| t[j]).collect()).collect();
        let at = |j: usize, k: usize| {
            if j == DD {
                lane(tdd, nq, k)
            } else {
                lane(&tk[j], nq, k)
            }
        };
        let mut t = [INF; 8];
        let mut b = TBounds {
            t: [0.0; 8],
            ok: true,
            bm_all: true,
            d_ok: true,
            i_ok: true,
            bi_ok: true,
            dd_le1: true,
        };
        for k in 1..=4 * nq {
            for (j, tj) in t.iter_mut().enumerate() {
                let v = at(j, k);
                b.ok &= nonneg(v);
                if v > 0.0 {
                    *tj = tj.min(v);
                }
            }
            let [md, mi, ii, dd] = [at(ots::MD, k), at(ots::MI, k), at(ots::II, k), at(DD, k)];
            if k <= m {
                b.bm_all &= at(ots::BM, k) > 0.0;
                b.d_ok &= md > 0.0 || dd == 0.0;
                b.i_ok &= mi > 0.0 || ii == 0.0;
            } else {
                b.d_ok &= md == 0.0 && dd == 0.0;
                b.i_ok &= mi == 0.0 && ii == 0.0;
            }
            b.bi_ok &= ii == 0.0 || (k < m && at(ots::IM, k + 1) > 0.0);
            b.dd_le1 &= dd <= 1.0;
        }
        if b.ok {
            b.t = t;
        }
        b
    }
}

impl RBound {
    /// Nothing known: rows of this residue keep the flush.
    const UNKNOWN: RBound = RBound {
        nz: 0.0,
        all: false,
        ok: false,
    };

    /// The bounds of one residue's odds vectors `v` (`nq` of them, `m` real nodes).
    fn of(v: &[F4], m: usize, nq: usize) -> RBound {
        let mut r = RBound {
            nz: INF,
            all: true,
            ok: true,
        };
        for k in 1..=4 * nq {
            let x = lane(v, nq, k);
            r.ok &= nonneg(x);
            if x > 0.0 {
                r.nz = r.nz.min(x);
            }
            r.all &= if k <= m { x > 0.0 } else { x == 0.0 };
        }
        r
    }
}

/// The bounds of each residue's odds in the emission table `rf` (laid out as `om.rf4`).
pub(crate) fn rbounds(rf: &[F4], m: usize, nq: usize) -> Vec<RBound> {
    rf.chunks_exact(nq).map(|v| RBound::of(v, m, nq)).collect()
}

/// Codes an emission table of a call's own may have without [`Rbs`] allocating (HMMER's
/// alphabets have at most 29).
const RBS_K: usize = 32;

/// The odds bounds a call reads: those of `om`'s own table (kept in [`OProfile::fb`]), or, for
/// a table of the call's own (nhmmer's reparameterised envelopes), those of the residues in
/// its sequence, worked out on the stack (the others are [`RBound::UNKNOWN`]: no row reads
/// them). Kept unboxed, once per call on the stack: boxing `Own` would bring back the allocation.
#[allow(clippy::large_enum_variant)]
pub(crate) enum Rbs<'a> {
    Model(&'a [RBound]),
    Own([RBound; RBS_K]),
    Wide(Vec<RBound>),
}

impl<'a> Rbs<'a> {
    pub(crate) fn new(om: &OProfile, fb: &'a FbBounds, rf: &[F4], dsq: &[u8]) -> Rbs<'a> {
        if std::ptr::eq(rf, &om.rf4[..]) {
            return Rbs::Model(&fb.r);
        }
        let nq = nqf(om.m);
        let kp = rf.len() / nq;
        if kp > RBS_K {
            return Rbs::Wide(rbounds(rf, om.m, nq));
        }
        let mut seen = 0u32;
        for &c in dsq {
            if (c as usize) < kp {
                seen |= 1 << c;
            }
        }
        let mut a = [RBound::UNKNOWN; RBS_K];
        for (c, r) in a.iter_mut().enumerate().take(kp) {
            if seen >> c & 1 == 1 {
                *r = RBound::of(&rf[c * nq..(c + 1) * nq], om.m, nq);
            }
        }
        Rbs::Own(a)
    }

    /// Residue `c`'s bounds.
    #[inline(always)]
    pub(crate) fn get(&self, c: u8) -> RBound {
        match self {
            Rbs::Model(r) => r[c as usize],
            Rbs::Own(a) => a[c as usize],
            Rbs::Wide(v) => v[c as usize],
        }
    }
}

impl FbBounds {
    pub(crate) fn new(om: &OProfile) -> FbBounds {
        FbBounds {
            t: TBounds::new(om),
            r: rbounds(&om.rf4, om.m, nqf(om.m)),
        }
    }
}

/// `om`'s bounds, worked out on first use.
#[inline]
pub(crate) fn bounds(om: &OProfile) -> &FbBounds {
    om.fb.get_or_init(|| FbBounds::new(om))
}

/// The D->D passes 2-4 of a row whose cells that can receive from D->D are all >= `d`: the
/// threshold below which a lane is dropped at each check, and whether every lane kept at a
/// check stays normal or 0 over the [`BLK`] plain steps to the next.
#[inline(always)]
fn dd_plan(tb: &TBounds, d: f32) -> (f32, bool) {
    if !(tb.ok && tb.dd_le1) {
        return (0.0, false);
    }
    dd_plan_t(tb.t[DD], d)
}

/// [`dd_plan`] with the smallest nonzero tDD `t` (every tDD <= 1).
#[inline(always)]
fn dd_plan_t(t: f32, d: f32) -> (f32, bool) {
    let tau = half_gap(d);
    let mut v = tau;
    for _ in 0..BLK {
        v *= t;
    }
    (tau, v >= f32::MIN_POSITIVE)
}

/// [`dd_plan`] for the DD vectors `tdd` (each in [0, 1]), for the tests.
#[cfg(test)]
pub(crate) fn dd_plan_for(tdd: &[F4], d: f32) -> (f32, bool) {
    let t = tdd
        .iter()
        .flat_map(|v| v.to_array())
        .filter(|&v| v > 0.0)
        .fold(INF, f32::min);
    dd_plan_t(t, d)
}

/// [`half_gap`], for the tests.
#[cfg(test)]
pub(crate) fn half_gap_for(x: f32) -> f32 {
    half_gap(x)
}

/// Forward's bounds on the cells of a row (after its rescaling), for the next row.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FwdB {
    m_nz: f32,
    m_lo: f32,
    d_nz: f32,
    i_nz: f32,
}

impl FwdB {
    /// Row 0: every cell 0.
    const ROW0: FwdB = FwdB {
        m_nz: INF,
        m_lo: 0.0,
        d_nz: INF,
        i_nz: INF,
    };
    /// Nothing known (a row done by code that doesn't keep the bounds).
    pub(crate) const UNKNOWN: FwdB = FwdB {
        m_nz: 0.0,
        m_lo: 0.0,
        d_nz: 0.0,
        i_nz: 0.0,
    };

    /// The bounds after a rescaling by `f`, and whether its products need no flush.
    #[inline(always)]
    pub(crate) fn scaled(self, f: f32) -> (FwdB, bool) {
        let fast = nz_mul(self.m_nz.min(self.d_nz).min(self.i_nz), f) > 0.0;
        let b = FwdB {
            m_nz: nz_mul(self.m_nz, f),
            m_lo: lo_mul(self.m_lo, f),
            d_nz: nz_mul(self.d_nz, f),
            i_nz: nz_mul(self.i_nz, f),
        };
        (b, fast)
    }
}

/// What a Forward row can do without the flush, and its cells' bounds before rescaling.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FwdPlan {
    /// The main loop and the first D->D pass.
    pub(crate) fast: bool,
    /// The D->D passes 2-4: the drop threshold, and whether they run plain.
    pub(crate) tau: f32,
    pub(crate) fast_dd: bool,
    pub(crate) b: FwdB,
}

/// Forward row `i`'s plan, from row i-1's bounds `p`, the row's `xB` and its residue's odds
/// bounds `r`.
#[inline(always)]
pub(crate) fn fwd_plan(tb: &TBounds, r: RBound, xb: f32, p: FwdB) -> FwdPlan {
    if !(tb.ok && r.ok) {
        return FwdPlan {
            fast: false,
            tau: 0.0,
            fast_dd: false,
            b: FwdB::UNKNOWN,
        };
    }
    let t = &tb.t;
    // the products into M
    let c1 = nz_mul(nz_of(xb), t[ots::BM]);
    let c2 = nz_mul(p.m_nz, t[ots::MM]);
    let c3 = nz_mul(p.i_nz, t[ots::IM]);
    let c4 = nz_mul(p.d_nz, t[ots::DM]);
    // local mode: every real M cell is at least xB * tBM(k) * odds(k)
    let beta = if tb.bm_all && r.all {
        lo_mul(lo_of(xb), t[ots::BM])
    } else {
        0.0
    };
    let sum = if beta > 0.0 {
        beta
    } else {
        c1.min(c2).min(c3).min(c4)
    };
    let m_nz = nz_mul(sum, r.nz);
    let m_lo = lo_mul(beta, r.nz);
    // the products into I, from row i-1
    let c6 = nz_mul(p.m_nz, t[ots::MI]);
    let c7 = nz_mul(p.i_nz, t[ots::II]);
    let mut i_nz = c6.min(c7);
    if tb.i_ok {
        i_nz = i_nz.max(lo_mul(p.m_lo, t[ots::MI]));
    }
    // M->D, and D->D in the first pass (every D cell that isn't 0 has its M->D move)
    let c8 = nz_mul(m_nz, t[ots::MD]);
    let d_nz = if tb.d_ok {
        lo_mul(m_lo, t[ots::MD])
    } else {
        0.0
    };
    let c9 = nz_mul(d_nz, t[DD]);
    let fast = c1
        .min(c2)
        .min(c3)
        .min(c4)
        .min(m_nz)
        .min(c6)
        .min(c7)
        .min(c8)
        .min(c9)
        > 0.0;
    let (tau, fast_dd) = if tb.d_ok {
        dd_plan(tb, d_nz)
    } else {
        (0.0, false)
    };
    FwdPlan {
        fast,
        tau,
        fast_dd,
        b: FwdB {
            m_nz,
            m_lo,
            d_nz,
            i_nz,
        },
    }
}

/// Backward's bounds on the cells of a row (after its rescaling), for the row before: `m`,
/// `lo` of every M and D cell, the padding's too (each has E's move); `i`, `nz` of the I cells.
#[derive(Clone, Copy, Debug)]
pub(crate) struct BckB {
    pub(crate) m: f32,
    pub(crate) i: f32,
}

impl BckB {
    /// Nothing known (a row done by code that doesn't keep the bounds).
    pub(crate) const UNKNOWN: BckB = BckB { m: 0.0, i: 0.0 };

    /// The bounds after a rescaling by `f`, and whether its products need no flush.
    #[inline(always)]
    pub(crate) fn scaled(self, f: f32) -> (BckB, bool) {
        let fast = nz_mul(self.m.min(self.i), f) > 0.0;
        let b = BckB {
            m: lo_mul(self.m, f),
            i: nz_mul(self.i, f),
        };
        (b, fast)
    }
}

/// Backward row `i`'s main loop, from row i+1's bounds `p` and residue i+1's odds bounds `r`:
/// whether it can run plain, and the `nz` bound of the row's I cells.
#[inline(always)]
pub(crate) fn bck_plan(tb: &TBounds, r: RBound, p: BckB) -> (bool, f32) {
    if !(tb.ok && r.ok) {
        return (false, 0.0);
    }
    let t = &tb.t;
    let mp = nz_mul(p.m, r.nz); // M(i+1, k) * odds(k)
    let c_ii = nz_mul(p.i, t[ots::II]);
    let c_im = nz_mul(mp, t[ots::IM]);
    let fast = mp
        .min(c_ii)
        .min(c_im)
        .min(nz_mul(p.i, t[ots::MI]))
        .min(nz_mul(mp, t[ots::DM]))
        .min(nz_mul(mp, t[ots::MM]))
        .min(nz_mul(mp, t[ots::BM]))
        > 0.0;
    let mut i = c_ii.min(c_im);
    if tb.bi_ok && r.all {
        i = i.max(lo_mul(lo_mul(p.m, r.nz), t[ots::IM]));
    }
    (fast, i)
}

/// The rest of a Backward row, whose `xE` is `xe`: whether the first D->D pass and the moves
/// into D can run plain, the passes 2-4 ([`dd_plan`]), and the `lo` bound of the M and D cells.
#[inline(always)]
pub(crate) fn bck_tail_plan(tb: &TBounds, xe: f32) -> (bool, f32, bool, f32) {
    if !tb.ok {
        return (false, 0.0, false, 0.0);
    }
    let x = lo_of(xe);
    let fast = nz_mul(x, tb.t[DD]).min(nz_mul(x, tb.t[ots::MD])) > 0.0;
    let (tau, fast_dd) = dd_plan(tb, x);
    (fast, tau, fast_dd, x)
}

/// A product, flushed unless `FAST` (where it is known to be normal or 0, so the same).
#[inline(always)]
fn mulf<const FAST: bool>(a: F4, b: F4) -> F4 {
    if FAST {
        a.mul_plain(b)
    } else {
        a.mul_ftz_nn(b)
    }
}

/// How often the tests' rows took each way (per thread): Forward's main loop plain or flushed,
/// its passes 2-4 plain or flushed, Backward's main loop, its rest and its passes 2-4 likewise;
/// then the paired kernels' steps (`crate::dp::fwdpair`): Forward's main loop, its passes 2-4,
/// Backward's main loop and its rest.
#[cfg(test)]
#[cfg_attr(not(x86simd), allow(dead_code))]
pub(crate) mod ways {
    use std::cell::Cell;
    pub(crate) const FWD: usize = 0;
    pub(crate) const FWD_DD: usize = 2;
    pub(crate) const BCK: usize = 4;
    pub(crate) const BCK_TAIL: usize = 6;
    pub(crate) const BCK_DD: usize = 8;
    pub(crate) const PFWD: usize = 10;
    pub(crate) const PFWD_DD: usize = 12;
    pub(crate) const PBCK: usize = 14;
    pub(crate) const PBCK_TAIL: usize = 16;
    pub(crate) const N_WAYS: usize = 18;
    thread_local! {
        static N: [Cell<u64>; N_WAYS] = Default::default();
        static ROWS: std::cell::RefCell<Option<Vec<Row>>> = const {
            std::cell::RefCell::new(None)
        };
    }
    /// What the 4-lane kernels kept for a row: its index, the bounds on its cells after its
    /// rescaling (Forward: `[m_nz, m_lo, d_nz, i_nz]`; Backward: `[m, i, 0, 0]`), and whether
    /// its main loop ran plain.
    pub(crate) type Row = (usize, [f32; 4], bool);
    /// Starts (`on`) or stops recording each row; returns the rows since the last call.
    pub(crate) fn record_rows(on: bool) -> Vec<Row> {
        ROWS.with(|r| r.replace(on.then(Vec::new)).unwrap_or_default())
    }
    pub(crate) fn row(i: usize, b: [f32; 4], fast: bool) {
        ROWS.with(|r| {
            if let Some(v) = r.borrow_mut().as_mut() {
                v.push((i, b, fast));
            }
        });
    }
    /// Counts way `w` (one of the above) plain (`fast`) or flushed.
    pub(crate) fn took(w: usize, fast: bool) {
        N.with(|n| n[w + usize::from(!fast)].set(n[w + usize::from(!fast)].get() + 1));
    }
    pub(crate) fn counts() -> [u64; N_WAYS] {
        N.with(|n| std::array::from_fn(|i| n[i].get()))
    }
    /// The counts since `before` (an earlier [`counts`]).
    pub(crate) fn since(before: [u64; N_WAYS]) -> [u64; N_WAYS] {
        let now = counts();
        std::array::from_fn(|i| now[i] - before[i])
    }
}

#[inline(always)]
fn fm(a: f32, b: f32) -> f32 {
    ftz(a * b)
}

#[inline(always)]
fn fdiv(a: f32, b: f32) -> f32 {
    ftz(a / b)
}

fn check(v: f32, l: usize) -> Result<(), DpRange> {
    if v.is_nan() {
        Err(DpRange::Nan)
    } else if l > 0 && v == 0.0 {
        Err(DpRange::Underflow)
    } else if v == f32::INFINITY {
        Err(DpRange::Overflow)
    } else {
        Ok(())
    }
}

// Every value in these matrices, and every parameter, is a non-negative probability or odds
// ratio, so the products use `mul_ftz_nn`.

/// D->D passes 2-4 of a Forward row (`dcv` from the end of pass 1), with HMMER's early exit
/// when `check` (M >= 100) and a pass changed nothing.
///
/// Every [`BLK`] steps the lanes of the carried value below `tau` are dropped, and the passes
/// end once none is left. `tau` is at most half the spacing of floats at every D cell the chain
/// can reach (0 if that isn't known), and the chain only shrinks, so a dropped lane could only
/// have added less than half an ulp to each cell, which rounds back, and HMMER's check sees no
/// change from it either. With `FAST` the steps between the checks multiply plain (see
/// [`dd_plan`]).
///
/// These chains are latency-bound, and the flush on every product lengthens them. Flushing
/// each contribution instead of each chain step would give the same values (the chain only
/// multiplies by tDD <= 1), but it lets subnormal floats into the chain, which x86 handles in
/// microcode without FTZ: tried on 2026-12-08, it was 20% slower.
#[inline(always)]
pub(crate) fn fwd_dd_rest<const FAST: bool>(
    cur: &mut [[F4; 3]],
    tdd: &[F4],
    mut dcv: F4,
    check: bool,
    tau: f32,
) {
    let nq = tdd.len();
    assert!(cur.len() == nq);
    let tv = F4::splat(tau);
    for _ in 1..4 {
        dcv = dcv.shift_in_zero();
        let mut cv = F4::zero();
        let mut q = 0;
        while q < nq {
            dcv = dcv.zero_below(tv);
            if dcv.is_zero() {
                return;
            }
            let end = nq.min(q + BLK);
            while q < end {
                let sv = dcv.plus(cur[q][D_]);
                if check {
                    cv = cv.or(sv.gt_mask(cur[q][D_]));
                }
                cur[q][D_] = sv;
                dcv = mulf::<FAST>(dcv, tdd[q]);
                q += 1;
            }
        }
        if check && !cv.any_mask() {
            break;
        }
    }
}

/// D->D passes 2-4 of a Backward row, as [`fwd_dd_rest`] (without HMMER's early exit).
#[inline(always)]
pub(crate) fn bck_dd_rest<const FAST: bool>(
    cur: &mut [[F4; 3]],
    tdd: &[F4],
    mut dcv: F4,
    tau: f32,
) {
    let nq = tdd.len();
    assert!(cur.len() == nq);
    let tv = F4::splat(tau);
    for _ in 1..4 {
        dcv = dcv.shift_out_zero();
        let mut q = nq;
        while q > 0 {
            dcv = dcv.zero_below(tv);
            if dcv.is_zero() {
                return;
            }
            let end = q.saturating_sub(BLK);
            while q > end {
                q -= 1;
                dcv = mulf::<FAST>(dcv, tdd[q]);
                cur[q][D_] = cur[q][D_].plus(dcv);
            }
        }
    }
}

/// Multiplies a row by `inv` (rescaling), plain if `fast` (its products known normal or 0).
#[inline(always)]
pub(crate) fn scale_row(cur: &mut [[F4; 3]], inv: F4, fast: bool) {
    #[inline(always)]
    fn go<const FAST: bool>(cur: &mut [[F4; 3]], inv: F4) {
        for c in cur.iter_mut() {
            for v in c.iter_mut() {
                *v = mulf::<FAST>(*v, inv);
            }
        }
    }
    if fast {
        go::<true>(cur, inv)
    } else {
        go::<false>(cur, inv)
    }
}

/// Is AVX there, so the kernels can take VEX encoding (same instructions, same results)?
#[cfg(x86simd)]
#[inline(always)]
fn has_avx() -> bool {
    std::arch::is_x86_feature_detected!("avx")
}

// ---------------------------------------------------------------------------------------------
// Forward as row steps

/// Forward's special states carried from one row to the next, and the bounds on the row's
/// cells ([`fwd_specials_f`] forgets them: the row's code sets them).
#[derive(Clone, Copy, Debug)]
pub(crate) struct FwdX {
    pub xn: f32,
    pub xj: f32,
    pub xb: f32,
    pub xc: f32,
    pub b: FwdB,
}

/// Row 0 of Forward for a target of length `l`.
#[inline(always)]
pub(crate) fn fwd_begin(nq: usize, xf: &Xf, l: usize, mx: &mut FMatrix, full: bool) -> FwdX {
    mx.resize(nq, l, full);
    row_mut(&mut mx.dp, nq, 0).fill([F4::zero(); 3]);
    let x = FwdX {
        xn: 1.0,
        xj: 0.0,
        xb: xf[xs::N][oxs::MOVE],
        xc: 0.0,
        b: FwdB::ROW0,
    };
    mx.xmx[0] = [0.0, x.xn, x.xj, x.xb, x.xc, 1.0];
    mx.totscale = 0.0;
    x
}

/// The special states of Forward row `i` from its `xe`, and the row's sparse rescaling:
/// returns the row's special cells and the factor to scale the row by, if it is rescaled.
#[inline(always)]
pub(crate) fn fwd_specials_f(
    xf: &Xf,
    mut xe: f32,
    x: &mut FwdX,
    totscale: &mut f32,
) -> ([f32; 6], Option<f32>) {
    x.b = FwdB::UNKNOWN;
    x.xn = fm(x.xn, xf[xs::N][oxs::LOOP]);
    x.xc = fm(x.xc, xf[xs::C][oxs::LOOP]) + fm(xe, xf[xs::E][oxs::MOVE]);
    x.xj = fm(x.xj, xf[xs::J][oxs::LOOP]) + fm(xe, xf[xs::E][oxs::LOOP]);
    x.xb = fm(x.xj, xf[xs::J][oxs::MOVE]) + fm(x.xn, xf[xs::N][oxs::MOVE]);

    // sparse rescaling
    let mut scale = 1.0;
    let mut f = None;
    if xe as f64 > 1.0e4 {
        x.xn = fdiv(x.xn, xe);
        x.xc = fdiv(x.xc, xe);
        x.xj = fdiv(x.xj, xe);
        x.xb = fdiv(x.xb, xe);
        f = Some(to_f32(1.0 / xe as f64));
        scale = xe;
        *totscale = to_f32(*totscale as f64 + log(xe as f64));
        xe = 1.0;
    }
    ([xe, x.xn, x.xj, x.xb, x.xc, scale], f)
}

/// Forward row `i` (residue `i`'s odds `rv`, with bounds `rb`).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn fwd_row(
    tq: &[[F4; 7]],
    tdd: &[F4],
    rv: &[F4],
    check: bool,
    xf: &Xf,
    mx: &mut FMatrix,
    i: usize,
    x: &mut FwdX,
    tb: &TBounds,
    rb: RBound,
) {
    let nq = tdd.len();
    let (pr, cr) = (mx.row(i - 1), mx.row(i));
    let (prev, cur) = rows2(&mut mx.dp, nq, pr, cr);
    let plan = fwd_plan(tb, rb, x.xb, x.b);
    #[cfg(test)]
    {
        ways::took(ways::FWD, plan.fast);
        ways::took(ways::FWD_DD, plan.fast_dd);
    }
    let (mut xev, dcv) = if plan.fast {
        fwd_main::<true>(tq, tdd, rv, prev, cur, x.xb)
    } else {
        fwd_main::<false>(tq, tdd, rv, prev, cur, x.xb)
    };
    if plan.fast_dd {
        fwd_dd_rest::<true>(cur, tdd, dcv, check, plan.tau);
    } else {
        fwd_dd_rest::<false>(cur, tdd, dcv, check, plan.tau);
    }
    for c in cur.iter() {
        xev = c[D_].plus(xev);
    }
    let (cells, f) = fwd_specials_f(xf, xev.hsum(), x, &mut mx.totscale);
    x.b = plan.b;
    if let Some(f) = f {
        let (b, fast) = plan.b.scaled(f);
        scale_row(cur, F4::splat(f), fast);
        x.b = b;
    }
    mx.xmx[i] = cells;
    #[cfg(test)]
    ways::row(i, [x.b.m_nz, x.b.m_lo, x.b.d_nz, x.b.i_nz], plan.fast);
}

/// The match and insert cells of a Forward row and its first D->D pass (adding M->D and
/// D->D); returns the sum of the M cells and the value carried out of the pass. Plain
/// products if `FAST` (see [`fwd_plan`]).
#[allow(clippy::needless_range_loop)] // q indexes several arrays, as in HMMER
#[inline(always)]
fn fwd_main<const FAST: bool>(
    tq: &[[F4; 7]],
    tdd: &[F4],
    rv: &[F4],
    prev: &[[F4; 3]],
    cur: &mut [[F4; 3]],
    xb: f32,
) -> (F4, F4) {
    let nq = tdd.len();
    assert!(tq.len() == nq && prev.len() == nq && cur.len() == nq && rv.len() == nq);
    let mul = mulf::<FAST>;
    let mut dcv = F4::zero();
    let mut xev = F4::zero();
    let xbv = F4::splat(xb);
    let mut mpv = prev[nq - 1][M_].shift_in_zero();
    let mut dpv = prev[nq - 1][D_].shift_in_zero();
    let mut ipv = prev[nq - 1][I_].shift_in_zero();
    for q in 0..nq {
        let t = &tq[q];
        let mut sv = mul(xbv, t[ots::BM]);
        sv = sv.plus(mul(mpv, t[ots::MM]));
        sv = sv.plus(mul(ipv, t[ots::IM]));
        sv = sv.plus(mul(dpv, t[ots::DM]));
        sv = mul(sv, rv[q]);
        xev = xev.plus(sv);
        [mpv, dpv, ipv] = prev[q];
        let iv = mul(mpv, t[ots::MI]).plus(mul(ipv, t[ots::II]));
        cur[q] = [sv, dcv, iv];
        dcv = mul(sv, t[ots::MD]);
    }

    // D->D paths: one full pass adding M->D and D->D, then up to three more
    dcv = dcv.shift_in_zero();
    cur[0][D_] = F4::zero();
    for q in 0..nq {
        let d = dcv.plus(cur[q][D_]);
        cur[q][D_] = d;
        dcv = mul(d, tdd[q]);
    }
    (xev, dcv)
}

/// The Forward score once rows 1..=l are done.
#[inline(always)]
pub(crate) fn fwd_end(xf: &Xf, mx: &FMatrix, x: &FwdX, l: usize) -> Result<f32, DpRange> {
    check(x.xc, l)?;
    let end = fm(x.xc, xf[xs::C][oxs::MOVE]);
    Ok(to_f32(mx.totscale as f64 + log(end as f64)))
}

/// `forward_engine`: the Forward score of `dsq` (digital, unpadded) in nats, summed over all
/// alignments to `om` as configured (mode, target length). Subtract [`crate::Bg::null_one`]
/// and divide by ln 2 for HMMER's bit score before null2.
///
/// With `full = false` this is `p7_ForwardParser` (two DP rows kept, enough for
/// [`crate::dp::decoding::domain_decoding`]); with `full = true` it is `p7_Forward`, keeping
/// every row for [`backward`], posterior decoding and traceback. `om` should be configured
/// for `dsq.len()` ([`OProfile::reconfig_length`]).
///
/// # Errors
///
/// [`DpRange`] if the score is NaN, underflows or overflows, as HMMER's `eslERANGE`.
pub fn forward(om: &OProfile, dsq: &[u8], mx: &mut FMatrix, full: bool) -> Result<f32, DpRange> {
    forward_xf(om, &om.xf, dsq, mx, full)
}

/// [`forward`] with the special transitions `xf` in place of `om`'s (as
/// [`OProfile::xf`]), so one profile serves targets of several lengths.
///
/// # Errors
///
/// As [`forward`].
pub fn forward_xf(
    om: &OProfile,
    xf: &Xf,
    dsq: &[u8],
    mx: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    forward_with(om, &om.rf4, xf, dsq, mx, full)
}

// takes the match odds as the kernels' F4 vectors: public for src/domaindef and
// src/pipeline (nhmmer's per-hit odds); not API
#[doc(hidden)]
/// [`forward`] with the match odds `rf` (laid out as `om.rf4`) and the special transitions
/// `xf` in place of `om`'s.
pub fn forward_with(
    om: &OProfile,
    rf: &[F4],
    xf: &Xf,
    dsq: &[u8],
    mx: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    assert_eq!(rf.len(), om.rf4.len());
    #[cfg(x86simd)]
    if has_avx() {
        // SAFETY: AVX is present
        return unsafe { forward_avx(om, rf, xf, dsq, mx, full) };
    }
    forward_impl(om, rf, xf, dsq, mx, full)
}

#[cfg(x86simd)]
#[target_feature(enable = "avx")]
fn forward_avx(
    om: &OProfile,
    rf: &[F4],
    xf: &Xf,
    dsq: &[u8],
    mx: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    forward_impl(om, rf, xf, dsq, mx, full)
}

#[inline(always)]
pub(crate) fn forward_impl(
    om: &OProfile,
    rf: &[F4],
    xf: &Xf,
    dsq: &[u8],
    mx: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    let l = dsq.len();
    let nq = nqf(om.m);
    let (tq, tdd) = trans(om, nq);
    let fb = bounds(om);
    let rb = Rbs::new(om, fb, rf, dsq);
    let mut x = fwd_begin(nq, xf, l, mx, full);
    for i in 1..=l {
        let c = dsq[i - 1];
        let rv = odds_in(rf, c, nq);
        fwd_row(
            tq,
            tdd,
            rv,
            om.m >= 100,
            xf,
            mx,
            i,
            &mut x,
            &fb.t,
            rb.get(c),
        );
    }
    fwd_end(xf, mx, &x, l)
}

// ---------------------------------------------------------------------------------------------
// Backward as row steps

/// Backward's special states carried from one row to the next, and the bounds on the row's
/// cells ([`bck_rescale_f`] forgets them: the row's code sets them).
#[derive(Clone, Copy, Debug)]
pub(crate) struct BckX {
    pub xn: f32,
    pub xj: f32,
    pub xc: f32,
    pub b: BckB,
}

/// Backward row L. `fwd` gives the scale factors (only its special rows are read).
#[allow(clippy::needless_range_loop)]
#[inline(always)]
pub(crate) fn bck_begin(
    tq: &[[F4; 7]],
    tdd: &[F4],
    xf: &Xf,
    l: usize,
    fwd: &FMatrix,
    bck: &mut FMatrix,
    full: bool,
) -> BckX {
    let nq = tdd.len();
    assert!(
        l > 0 && fwd.l == l,
        "backward needs Forward's rows for the same sequence"
    );
    bck.resize(nq, l, full);
    assert!(tq.len() == nq);
    let mut xj: f32 = 0.0;
    let mut xb: f32 = 0.0;
    let mut xn: f32 = 0.0;
    let mut xc: f32 = xf[xs::C][oxs::MOVE];
    let mut xe: f32 = fm(xc, xf[xs::E][oxs::MOVE]);
    let xev = F4::splat(xe);
    let cr = bck.row(l);
    let cur = row_mut(&mut bck.dp, nq, cr);
    assert!(cur.len() == nq);
    cur.fill([xev, xev, F4::zero()]);
    let mut dpv = cur[nq - 1][D_].shift_out_zero();
    let mut dcv = F4::zero();
    for q in (0..nq).rev() {
        dcv = dpv.mul_ftz_nn(tdd[q]);
        cur[q][D_] = cur[q][D_].plus(dcv);
        dpv = cur[q][D_];
    }
    bck_dd_rest::<false>(cur, tdd, dcv, 0.0);
    dcv = cur[0][D_].shift_out_zero();
    for q in (0..nq).rev() {
        cur[q][M_] = cur[q][M_].plus(dcv.mul_ftz_nn(tq[q][ots::MD]));
        dcv = cur[q][D_];
    }
    // every M and D cell is >= xE, every I cell 0
    let mut b = BckB {
        m: lo_of(xe),
        i: INF,
    };
    let s = fwd.xmx[l][xc::SCALE];
    if s > 1.0 {
        xe = fdiv(xe, s);
        xn = fdiv(xn, s);
        xc = fdiv(xc, s);
        xj = fdiv(xj, s);
        xb = fdiv(xb, s);
        let f = to_f32(1.0 / s as f64);
        let fast;
        (b, fast) = b.scaled(f);
        scale_row(cur, F4::splat(f), fast);
    }
    bck.totscale = to_f32(log(s as f64));
    bck.xmx[l] = [xe, xn, xj, xb, xc, s];
    #[cfg(test)]
    ways::row(l, [b.m, b.i, 0.0, 0.0], false);
    BckX { xn, xj, xc, b }
}

/// The special states of Backward row `i` from its `xb`; returns `xe`.
#[inline(always)]
pub(crate) fn bck_specials(xf: &Xf, xb: f32, x: &mut BckX) -> f32 {
    x.xc = fm(x.xc, xf[xs::C][oxs::LOOP]);
    x.xj = fm(xb, xf[xs::J][oxs::MOVE]) + fm(x.xj, xf[xs::J][oxs::LOOP]);
    x.xn = fm(xb, xf[xs::N][oxs::MOVE]) + fm(x.xn, xf[xs::N][oxs::LOOP]);
    fm(x.xc, xf[xs::E][oxs::MOVE]) + fm(x.xj, xf[xs::E][oxs::LOOP])
}

/// The end of Backward row `i`: the choice of scale factor (Forward's, or its own once it
/// outgrows them). Returns the row's special cells and the factor to scale the row by, if it
/// is rescaled.
#[inline(always)]
pub(crate) fn bck_rescale_f(
    fwd_scale: f32,
    mut xb: f32,
    mut xe: f32,
    x: &mut BckX,
    has_own_scales: &mut bool,
    totscale: &mut f32,
) -> ([f32; 6], Option<f32>) {
    x.b = BckB::UNKNOWN;
    // Forward's scale factors are occasionally not enough [J3/119]
    if xb > 1.0e16 {
        *has_own_scales = true;
    }
    let s = if *has_own_scales {
        if xb > 1.0e4 { xb } else { 1.0 }
    } else {
        fwd_scale
    };
    let mut f = None;
    if s > 1.0 {
        xe = fdiv(xe, s);
        x.xn = fdiv(x.xn, s);
        x.xj = fdiv(x.xj, s);
        xb = fdiv(xb, s);
        x.xc = fdiv(x.xc, s);
        f = Some(to_f32(1.0 / s as f64));
        *totscale = to_f32(*totscale as f64 + log(s as f64));
    }
    ([xe, x.xn, x.xj, xb, x.xc, s], f)
}

/// Backward row `i` < L (`rv`: the odds of residue i+1, with bounds `rb`).
#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub(crate) fn bck_row(
    tq: &[[F4; 7]],
    tdd: &[F4],
    rv: &[F4],
    xf: &Xf,
    fwd: &FMatrix,
    bck: &mut FMatrix,
    i: usize,
    x: &mut BckX,
    tb: &TBounds,
    rb: RBound,
) {
    let nq = tdd.len();
    let (cr, pr) = (bck.row(i), bck.row(i + 1));
    let (nxt, cur) = rows2(&mut bck.dp, nq, pr, cr);
    let (fast, i_nz) = bck_plan(tb, rb, x.b);
    #[cfg(test)]
    ways::took(ways::BCK, fast);
    #[cfg(test)]
    let fast_main = fast;
    let xb = if fast {
        bck_main::<true>(tq, rv, nxt, cur)
    } else {
        bck_main::<false>(tq, rv, nxt, cur)
    };
    let xe = bck_specials(xf, xb, x);
    let (fast, tau, fast_dd, m) = bck_tail_plan(tb, xe);
    #[cfg(test)]
    {
        ways::took(ways::BCK_TAIL, fast);
        ways::took(ways::BCK_DD, fast_dd);
    }
    if fast {
        bck_tail::<true>(tq, tdd, cur, xe, tau, fast_dd);
    } else {
        bck_tail::<false>(tq, tdd, cur, xe, tau, fast_dd);
    }
    let fwd_scale = fwd.xmx[i][xc::SCALE];
    let (cells, f) = bck_rescale_f(
        fwd_scale,
        xb,
        xe,
        x,
        &mut bck.has_own_scales,
        &mut bck.totscale,
    );
    x.b = BckB { m, i: i_nz };
    if let Some(f) = f {
        let (b, fast) = x.b.scaled(f);
        scale_row(cur, F4::splat(f), fast);
        x.b = b;
    }
    bck.xmx[i] = cells;
    #[cfg(test)]
    ways::row(i, [x.b.m, x.b.i, 0.0, 0.0], fast_main);
}

/// The match, delete and insert cells of a Backward row before the D->D paths and E's moves;
/// returns the sum of the B->M moves. Plain products if `FAST` (see [`bck_plan`]).
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn bck_main<const FAST: bool>(
    tq: &[[F4; 7]],
    rv: &[F4],
    nxt: &[[F4; 3]],
    cur: &mut [[F4; 3]],
) -> f32 {
    let nq = tq.len();
    assert!(nxt.len() == nq && cur.len() == nq && rv.len() == nq);
    let mul = mulf::<FAST>;
    // segment 0's vectors shifted, for k+1 of the last segment
    let mut tmmv = tq[0][ots::MM].shift_out_zero();
    let mut timv = tq[0][ots::IM].shift_out_zero();
    let mut tdmv = tq[0][ots::DM].shift_out_zero();
    let mut mpv = mul(nxt[0][M_], rv[0]).shift_out_zero();
    let mut xbv = F4::zero();
    for q in (0..nq).rev() {
        let t = &tq[q];
        let ipv = nxt[q][I_];
        let iv = mul(ipv, t[ots::II]).plus(mul(mpv, timv));
        let dv = mul(mpv, tdmv);
        let mcv = mul(ipv, t[ots::MI]).plus(mul(mpv, tmmv));
        mpv = mul(nxt[q][M_], rv[q]);
        cur[q] = [mcv, dv, iv];
        tdmv = t[ots::DM];
        timv = t[ots::IM];
        tmmv = t[ots::MM];
        xbv = xbv.plus(mul(mpv, t[ots::BM]));
    }
    xbv.hsum()
}

/// The rest of a Backward row whose `xE` is `xe`: the first D->D pass with E's moves into M
/// and D, the passes 2-4 ([`bck_dd_rest`] with `tau`, plain if `fast_dd`), and M's moves into
/// D. Plain products if `FAST` (see [`bck_tail_plan`]).
#[allow(clippy::needless_range_loop)]
#[inline(always)]
fn bck_tail<const FAST: bool>(
    tq: &[[F4; 7]],
    tdd: &[F4],
    cur: &mut [[F4; 3]],
    xe: f32,
    tau: f32,
    fast_dd: bool,
) {
    let nq = tdd.len();
    assert!(tq.len() == nq && cur.len() == nq);
    let mul = mulf::<FAST>;
    let xev = F4::splat(xe);
    let mut dpv = cur[0][D_].plus(xev).shift_out_zero();
    let mut dcv = F4::zero();
    for q in (0..nq).rev() {
        dcv = mul(dpv, tdd[q]);
        cur[q][D_] = cur[q][D_].plus(dcv.plus(xev));
        dpv = cur[q][D_];
        cur[q][M_] = cur[q][M_].plus(xev);
    }
    if fast_dd {
        bck_dd_rest::<true>(cur, tdd, dcv, tau);
    } else {
        bck_dd_rest::<false>(cur, tdd, dcv, tau);
    }
    dcv = cur[0][D_].shift_out_zero();
    for q in (0..nq).rev() {
        cur[q][M_] = cur[q][M_].plus(mul(dcv, tq[q][ots::MD]));
        dcv = cur[q][D_];
    }
}

/// Backward row 0 (only N and B; `rv`: the odds of residue 1) and the score.
#[allow(clippy::needless_range_loop)]
#[inline(always)]
pub(crate) fn bck_end(
    tq: &[[F4; 7]],
    rv: &[F4],
    xf: &Xf,
    bck: &mut FMatrix,
    x: &BckX,
    l: usize,
) -> Result<f32, DpRange> {
    let nq = tq.len();
    let r1 = bck.row(1);
    let row1 = row_mut(&mut bck.dp, nq, r1);
    assert!(row1.len() == nq && rv.len() == nq);
    let mut xbv = F4::zero();
    for q in 0..nq {
        let mpv = row1[q][M_].mul_ftz_nn(rv[q]);
        xbv = xbv.plus(mpv.mul_ftz_nn(tq[q][ots::BM]));
    }
    let xb = xbv.hsum();
    let xn = fm(xb, xf[xs::N][oxs::MOVE]) + fm(x.xn, xf[xs::N][oxs::LOOP]);
    // (DP row 0 is left as it was: HMMER zeroes it only in debugging builds, and decoding
    // overwrites it)
    bck.xmx[0] = [0.0, xn, 0.0, xb, 0.0, 1.0];
    check(xn, l)?;
    Ok(to_f32(bck.totscale as f64 + log(xn as f64)))
}

/// `backward_engine`: the Backward score in nats. Uses `fwd`'s scale factors (only its special
/// rows are read), unless Backward outgrows them and switches to its own (`has_own_scales`).
///
/// `fwd` must come from [`forward`] on the same `om` and `dsq`, with `full` as here. The score
/// equals Forward's but for rounding; [`crate::dp::decoding`] combines the two matrices.
///
/// # Errors
///
/// [`DpRange`] if the score is NaN, underflows or overflows, as HMMER's `eslERANGE`.
pub fn backward(
    om: &OProfile,
    dsq: &[u8],
    fwd: &FMatrix,
    bck: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    backward_xf(om, &om.xf, dsq, fwd, bck, full)
}

/// [`backward`] with the special transitions `xf` in place of `om`'s.
///
/// # Errors
///
/// As [`backward`].
pub fn backward_xf(
    om: &OProfile,
    xf: &Xf,
    dsq: &[u8],
    fwd: &FMatrix,
    bck: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    backward_with(om, &om.rf4, xf, dsq, fwd, bck, full)
}

// takes the match odds as the kernels' F4 vectors: public for src/domaindef; not API
#[doc(hidden)]
/// [`backward`] with the match odds `rf` (laid out as `om.rf4`) and the special transitions
/// `xf` in place of `om`'s.
pub fn backward_with(
    om: &OProfile,
    rf: &[F4],
    xf: &Xf,
    dsq: &[u8],
    fwd: &FMatrix,
    bck: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    assert_eq!(rf.len(), om.rf4.len());
    #[cfg(x86simd)]
    if has_avx() {
        // SAFETY: AVX is present
        return unsafe { backward_avx(om, rf, xf, dsq, fwd, bck, full) };
    }
    backward_impl(om, rf, xf, dsq, fwd, bck, full)
}

#[cfg(x86simd)]
#[target_feature(enable = "avx")]
fn backward_avx(
    om: &OProfile,
    rf: &[F4],
    xf: &Xf,
    dsq: &[u8],
    fwd: &FMatrix,
    bck: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    backward_impl(om, rf, xf, dsq, fwd, bck, full)
}

#[inline(always)]
pub(crate) fn backward_impl(
    om: &OProfile,
    rf: &[F4],
    xf: &Xf,
    dsq: &[u8],
    fwd: &FMatrix,
    bck: &mut FMatrix,
    full: bool,
) -> Result<f32, DpRange> {
    let l = dsq.len();
    let nq = nqf(om.m);
    let (tq, tdd) = trans(om, nq);
    let fb = bounds(om);
    let rb = Rbs::new(om, fb, rf, dsq);
    let mut x = bck_begin(tq, tdd, xf, l, fwd, bck, full);
    for i in (1..l).rev() {
        let c = dsq[i]; // residue i+1
        let rv = odds_in(rf, c, nq);
        bck_row(tq, tdd, rv, xf, fwd, bck, i, &mut x, &fb.t, rb.get(c));
    }
    bck_end(tq, odds_in(rf, dsq[0], nq), xf, bck, &x, l)
}

// ---------------------------------------------------------------------------------------------
// Batches

// the batch kernels' jobs carry F4 odds: public for src/pipeline, src/domaindef, src/cm,
// src/build and examples/bench_fwdback.rs; not API
#[doc(hidden)]
/// One Forward problem of a batch: a sequence, its own special transitions (target length)
/// and, if it has them, its own match odds (laid out as `om.rf4`; `None`: the model's), its
/// matrix, and where its score goes.
pub struct FwdJob<'a> {
    pub dsq: &'a [u8],
    pub xf: Xf,
    pub rf: Option<&'a [F4]>,
    pub mx: &'a mut FMatrix,
    pub sc: Result<f32, DpRange>,
}

// see FwdJob; not API
#[doc(hidden)]
/// One Backward problem of a batch, with the Forward matrix whose scale factors it uses.
pub struct BckJob<'a> {
    pub dsq: &'a [u8],
    pub xf: Xf,
    pub rf: Option<&'a [F4]>,
    pub fwd: &'a FMatrix,
    pub bck: &'a mut FMatrix,
    pub sc: Result<f32, DpRange>,
}

/// Is AVX2 there for the paired kernels? `MMHM_NOPAIR` turns them off (for comparisons).
#[cfg(x86simd)]
fn pair_ok() -> bool {
    use std::sync::OnceLock;
    static OK: OnceLock<bool> = OnceLock::new();
    *OK.get_or_init(|| {
        std::arch::is_x86_feature_detected!("avx2") && std::env::var_os("MMHM_NOPAIR").is_none()
    })
}

// runs FwdJobs (see FwdJob); not API
#[doc(hidden)]
/// [`forward_xf`] on every job (same model `om`, each with its own `xf`), two at a time in the
/// halves of 256-bit registers where AVX2 is available. Every score and matrix is the one
/// [`forward_xf`] gives.
pub fn forward_batch(om: &OProfile, jobs: &mut [FwdJob], full: bool) {
    #[cfg(x86simd)]
    if jobs.len() > 1 && pair_ok() {
        // SAFETY: AVX2 is present
        unsafe { crate::dp::fwdpair::forward_batch_avx2(om, jobs, full) };
        return;
    }
    for j in jobs.iter_mut() {
        j.sc = forward_with(om, j.rf.unwrap_or(&om.rf4), &j.xf, j.dsq, j.mx, full);
    }
}

// runs BckJobs (see FwdJob); not API
#[doc(hidden)]
/// [`backward_xf`] on every job, as [`forward_batch`].
pub fn backward_batch(om: &OProfile, jobs: &mut [BckJob], full: bool) {
    #[cfg(x86simd)]
    if jobs.len() > 1 && pair_ok() {
        // SAFETY: AVX2 is present
        unsafe { crate::dp::fwdpair::backward_batch_avx2(om, jobs, full) };
        return;
    }
    for j in jobs.iter_mut() {
        j.sc = backward_with(
            om,
            j.rf.unwrap_or(&om.rf4),
            &j.xf,
            j.dsq,
            j.fwd,
            j.bck,
            full,
        );
    }
}

/// The guards on the bounds' structure, which random models rarely reach: each broken
/// precondition takes away exactly the bound or the skipping that relied on it.
#[cfg(test)]
mod guard_tests {
    use super::*;

    /// Bounds with every precondition met, then `f` applied.
    fn tb(f: impl FnOnce(&mut TBounds)) -> TBounds {
        let mut t = TBounds {
            t: [0.5; 8],
            ok: true,
            bm_all: true,
            d_ok: true,
            i_ok: true,
            bi_ok: true,
            dd_le1: true,
        };
        f(&mut t);
        t
    }
    const R: RBound = RBound {
        nz: 0.5,
        all: true,
        ok: true,
    };
    // the row before: every bound 1; or I's unknown, so that this row's comes only from M's
    const P: FwdB = FwdB {
        m_nz: 1.0,
        m_lo: 1.0,
        d_nz: 1.0,
        i_nz: 1.0,
    };
    const P0: FwdB = FwdB { i_nz: 0.0, ..P };
    const BP: BckB = BckB { m: 1.0, i: 1.0 };
    const BP0: BckB = BckB { m: 1.0, i: 0.0 };

    #[test]
    fn broken_preconditions_take_their_bounds_away() {
        let all = tb(|_| ());
        let p = fwd_plan(&all, R, 1.0, P);
        assert!(p.fast && p.fast_dd && p.tau > 0.0 && p.b.m_lo > 0.0 && p.b.d_nz > 0.0);
        assert!(fwd_plan(&all, R, 1.0, P0).b.i_nz > 0.0);
        assert!(bck_plan(&all, R, BP).0 && bck_plan(&all, R, BP0).1 > 0.0);
        assert!(bck_tail_plan(&all, 1.0).1 > 0.0);

        // a tDD > 1: nothing dropped from the D->D passes, in either direction
        let t = tb(|t| t.dd_le1 = false);
        let p = fwd_plan(&t, R, 1.0, P);
        assert!(p.tau == 0.0 && !p.fast_dd);
        let (_, tau, fast_dd, _) = bck_tail_plan(&t, 1.0);
        assert!(tau == 0.0 && !fast_dd);
        // a D cell with no M->D move into it: no bound on D, so nothing that needs one
        let p = fwd_plan(&tb(|t| t.d_ok = false), R, 1.0, P);
        assert!(p.b.d_nz == 0.0 && p.tau == 0.0 && !p.fast_dd && !p.fast);
        // an I cell with no M->I move into it: I's bound only from the I cells before
        assert!(fwd_plan(&tb(|t| t.i_ok = false), R, 1.0, P0).b.i_nz == 0.0);
        // a Backward I cell with no I->M move out
        assert!(bck_plan(&tb(|t| t.bi_ok = false), R, BP0).1 == 0.0);
        // glocal (a tBM of 0), or a zero odds: no lower bound on M
        assert!(fwd_plan(&tb(|t| t.bm_all = false), R, 1.0, P).b.m_lo == 0.0);
        let r = RBound { all: false, ..R };
        assert!(fwd_plan(&all, r, 1.0, P).b.m_lo == 0.0 && bck_plan(&all, r, BP0).1 == 0.0);
        // a -0, negative or NaN parameter: nothing skipped
        let t = tb(|t| t.ok = false);
        assert!(!fwd_plan(&t, R, 1.0, P).fast && !bck_plan(&t, R, BP).0);
        assert!(!bck_tail_plan(&t, 1.0).0);
        let r = RBound { ok: false, ..R };
        assert!(!fwd_plan(&all, r, 1.0, P).fast && !bck_plan(&all, r, BP).0);
        for (v, ok) in [
            (0.0, true),
            (-0.0, false),
            (-1.0, false),
            (f32::NAN, false),
            (INF, true),
        ] {
            assert_eq!(nonneg(v), ok, "{v:?}");
        }
        let lanes = |x: f32| [F4::from_array([0.5, 0.5, x, 0.5])];
        assert!(RBound::of(&lanes(0.5), 4, 1).ok && !RBound::of(&lanes(-0.0), 4, 1).ok);
    }
}
