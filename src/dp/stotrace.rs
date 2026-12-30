//! Stochastic traceback of a full Forward matrix (`impl_sse/stotrace.c`).
//!
//! [`stochastic_trace`] samples one state path in proportion to its probability. HMMER's
//! domain definition samples 200 paths of a region (the generator seeded with `--seed`, 42
//! by default, and reseeded for each sequence) to decide how many domains it holds and where
//! they lie.
//!
//! ```
//! use mmhm::dp::fwdback::{FMatrix, forward};
//! use mmhm::dp::stotrace::stochastic_trace;
//! use mmhm::rng::Rng;
//! use mmhm::trace::Trace;
//! use mmhm::{Bg, HmmReader, Mode, OProfile, Profile, seqfile};
//!
//! # let (hmm_path, fasta) = ("tests/data/models/globins4.hmm", "tests/data/seqs/globins45.fa");
//! let hmm = HmmReader::open(hmm_path)?.read()?.unwrap();
//! let seq = &seqfile::read_fasta(fasta, hmm.alphabet)?[0];
//! let gm = Profile::config(&hmm, &Bg::new(hmm.alphabet), 100, Mode::Local);
//! let mut om = OProfile::convert(&gm);
//! om.reconfig_length(seq.dsq.len());
//! let mut fwd = FMatrix::new();
//! forward(&om, &seq.dsq, &mut fwd, true).unwrap();
//! let mut rng = Rng::new(42);
//! let mut tr = Trace::new(false);
//! stochastic_trace(&mut rng, &om, &fwd, &mut tr);
//! tr.index();
//! assert_eq!((tr.m, tr.l), (149, seq.dsq.len()));
//! assert!(tr.ndom >= 1);
//! # Ok::<(), mmhm::Error>(())
//! ```

use crate::dp::f4::F4;
use crate::dp::fwdback::{FMatrix, tvec, xc};
use crate::dp::null2::Null2Work;
use crate::float::ftz;
use crate::oprofile::{OProfile, nqf, ots, oxs};
use crate::profile::xs;
use crate::rng::Rng;
use crate::trace::{St, Trace};

const M_: usize = 0;
const D_: usize = 1;
const I_: usize = 2;

#[inline(always)]
fn fm(a: f32, b: f32) -> f32 {
    ftz(a * b)
}

/// 2^-102. A float this large (or zero) is a multiple of 2^-125, and so is every sum or
/// difference of such floats, rounded or not; none of them can be subnormal unless it is zero.
const KAHAN_SAFE: f32 = f32::from_bits(25 << 23);

/// `esl_vec_FNorm`: Kahan sum (float), then divide; uniform if the sum is zero.
///
/// The sum is a chain of dependent additions, each of which HMMER flushes to zero for free.
/// When every input is zero or at least [`KAHAN_SAFE`] (the paths' probabilities almost always
/// are), no step of the chain can be subnormal, so it runs without the flushes and gives the
/// same bits.
pub(crate) fn fnorm(v: &mut [f32]) {
    let (mut sum, mut c) = (0.0f32, 0.0f32);
    if v.iter().all(|&x| x == 0.0 || x.abs() >= KAHAN_SAFE) {
        for &x in v.iter() {
            let y = x - c;
            let t = sum + y;
            c = (t - sum) - y;
            sum = t;
        }
    } else {
        for &x in v.iter() {
            let y = ftz(x - c);
            let t = ftz(sum + y);
            c = ftz(ftz(t - sum) - y);
            sum = t;
        }
    }
    if sum != 0.0 {
        for x in v.iter_mut() {
            *x = ftz(*x / sum);
        }
    } else {
        let u = (1.0 / v.len() as f32 as f64) as f32;
        v.fill(u);
    }
}

struct Ctx<'a> {
    om: &'a OProfile,
    ox: &'a FMatrix,
    tfv: &'a [F4],
    nq: usize,
}

/// How many steps ahead along the diagonal the traceback prefetches the cells an M state
/// will read: the matrix is far larger than the caches and each step reads a new row.
const AHEAD: usize = 8;

impl Ctx<'_> {
    fn cell(&self, i: usize, q: usize, s: usize) -> F4 {
        self.ox.dp[self.ox.at(i, q) + s]
    }

    /// Prefetch the M, D, I vectors that `select_m(i, k)` reads (row i-1, node k-1's
    /// segment), if there are any. No effect on the results.
    #[inline(always)]
    #[cfg_attr(not(x86simd), allow(unused_variables))]
    fn prefetch_m(&self, i: usize, k: usize) {
        #[cfg(x86simd)]
        if i >= 1 && k >= 2 {
            use std::arch::x86_64::{_MM_HINT_T0, _mm_prefetch};
            let at = self.ox.at(i - 1, (k - 2) % self.nq);
            if at + 2 < self.ox.dp.len() {
                let p = self.ox.dp[at..].as_ptr() as *const i8;
                // SAFETY: a prefetch never faults; both addresses are in the matrix
                #[allow(unused_unsafe)]
                unsafe {
                    _mm_prefetch::<_MM_HINT_T0>(p);
                    _mm_prefetch::<_MM_HINT_T0>(p.add(47));
                }
            }
        }
    }
    fn x(&self, i: usize, s: usize) -> f32 {
        self.ox.xmx[i][s]
    }

    fn select_m(&self, rng: &mut Rng, i: usize, k: usize) -> St {
        let mut path = self.m_path(i, k);
        fnorm(&mut path);
        [St::B, St::M, St::I, St::D][rng.fchoose(&path)]
    }

    /// The probabilities of M(i,k)'s paths from B, M, I and D (not normalised).
    #[inline(always)]
    fn m_path(&self, i: usize, k: usize) -> [f32; 4] {
        let (q, r) = ((k - 1) % self.nq, (k - 1) / self.nq);
        let t = &self.tfv[7 * q..7 * q + 7];
        let xb = self.x(i - 1, xc::B);
        let prev = |s: usize| {
            if q > 0 {
                self.cell(i - 1, q - 1, s)
            } else {
                self.cell(i - 1, self.nq - 1, s).shift_in_zero()
            }
        };
        let (mpv, dpv, ipv) = (prev(M_), prev(D_), prev(I_));
        [
            fm(xb, t[ots::BM].lane(r)),
            fm(mpv.lane(r), t[ots::MM].lane(r)),
            fm(ipv.lane(r), t[ots::IM].lane(r)),
            fm(dpv.lane(r), t[ots::DM].lane(r)),
        ]
    }

    fn select_d(&self, rng: &mut Rng, i: usize, k: usize) -> St {
        let mut path = self.d_path(i, k);
        fnorm(&mut path);
        [St::M, St::D][rng.fchoose(&path)]
    }

    /// The probabilities of D(i,k)'s paths from M and D.
    #[inline(always)]
    fn d_path(&self, i: usize, k: usize) -> [f32; 2] {
        let nq = self.nq;
        let (q, r) = ((k - 1) % nq, (k - 1) / nq);
        let (mpv, dpv, tmd, tdd) = if q > 0 {
            (
                self.cell(i, q - 1, M_),
                self.cell(i, q - 1, D_),
                self.tfv[7 * (q - 1) + ots::MD],
                self.tfv[7 * nq + q - 1],
            )
        } else {
            (
                self.cell(i, nq - 1, M_).shift_in_zero(),
                self.cell(i, nq - 1, D_).shift_in_zero(),
                self.tfv[7 * (nq - 1) + ots::MD].shift_in_zero(),
                self.tfv[8 * nq - 1].shift_in_zero(),
            )
        };
        [fm(mpv.lane(r), tmd.lane(r)), fm(dpv.lane(r), tdd.lane(r))]
    }

    fn select_i(&self, rng: &mut Rng, i: usize, k: usize) -> St {
        let mut path = self.i_path(i, k);
        fnorm(&mut path);
        [St::M, St::I][rng.fchoose(&path)]
    }

    /// The probabilities of I(i,k)'s paths from M and I.
    #[inline(always)]
    fn i_path(&self, i: usize, k: usize) -> [f32; 2] {
        let (q, r) = ((k - 1) % self.nq, (k - 1) / self.nq);
        let t = &self.tfv[7 * q..7 * q + 7];
        [
            fm(self.cell(i - 1, q, M_).lane(r), t[ots::MI].lane(r)),
            fm(self.cell(i - 1, q, I_).lane(r), t[ots::II].lane(r)),
        ]
    }

    /// [`thresholds`] of M(i,k)'s paths.
    #[inline(never)]
    fn m_thresholds(&self, i: usize, k: usize) -> [f64; 4] {
        thresholds(self.m_path(i, k))
    }

    /// [`thresholds`] of D(i,k)'s paths (the last two unused).
    #[inline(never)]
    fn d_thresholds(&self, i: usize, k: usize) -> [f64; 4] {
        let [a, b] = thresholds(self.d_path(i, k));
        [a, b, f64::NAN, f64::NAN]
    }

    /// [`thresholds`] of I(i,k)'s paths (the last two unused).
    #[inline(never)]
    fn i_thresholds(&self, i: usize, k: usize) -> [f64; 4] {
        let [a, b] = thresholds(self.i_path(i, k));
        [a, b, f64::NAN, f64::NAN]
    }

    /// C(i) from C(i-1) or E(i); J(i) from J(i-1) or E(i).
    fn select_cj(&self, rng: &mut Rng, i: usize, s: St) -> St {
        let (cell, st, end) = match s {
            St::C => (xc::C, xs::C, oxs::MOVE),
            _ => (xc::J, xs::J, oxs::LOOP),
        };
        let xf = &self.om.xf;
        let mut path = [
            fm(self.x(i - 1, cell), xf[st][oxs::LOOP]),
            fm(fm(self.x(i, xc::E), xf[xs::E][end]), self.x(i, xc::SCALE)),
        ];
        fnorm(&mut path);
        [s, St::E][rng.fchoose(&path)]
    }

    /// E(i) from any M(i,k) or D(i,k), drawn on the fly with E(i) as the normaliser.
    fn select_e(&self, rng: &mut Rng, i: usize) -> (St, usize) {
        let roll = rng.random();
        self.select_e_roll(i, roll)
    }

    /// [`select_e`](Self::select_e) with the number it drew.
    fn select_e_roll(&self, i: usize, roll: f64) -> (St, usize) {
        let nq = self.nq;
        let mut sum = 0.0f64;
        let norm = self.e_norm(i);
        for pass in 0.. {
            assert!(pass < 1000, "stochastic traceback: E(i) cannot be resolved");
            for q in 0..nq {
                for (s, st) in [(M_, St::M), (D_, St::D)] {
                    let u = self.cell(i, q, s).mul_ftz(norm).to_array();
                    for (r, &v) in u.iter().enumerate() {
                        sum += v as f64;
                        if roll < sum {
                            return (st, r * nq + q + 1);
                        }
                    }
                }
            }
        }
        unreachable!()
    }

    /// The vector E(i)'s cells are scaled by in [`select_e`](Self::select_e).
    #[inline(always)]
    fn e_norm(&self, i: usize) -> F4 {
        F4::splat((1.0 / self.x(i, xc::E) as f64) as f32)
    }

    fn select_b(&self, rng: &mut Rng, i: usize) -> St {
        let xf = &self.om.xf;
        let mut path = [
            fm(self.x(i, xc::N), xf[xs::N][oxs::MOVE]),
            fm(self.x(i, xc::J), xf[xs::J][oxs::MOVE]),
        ];
        fnorm(&mut path);
        [St::N, St::J][rng.fchoose(&path)]
    }
}

/// `p7_StochasticTrace`: a state path sampled from the full Forward matrix `ox` of a sequence of
/// length `ox.l`, into the empty trace `tr`, in forward order. Paths are drawn with their
/// posterior probability; the same `rng` state gives the same path.
///
/// # Panics
///
/// If `ox` is not a full matrix or `tr` is not empty.
pub fn stochastic_trace(rng: &mut Rng, om: &OProfile, ox: &FMatrix, tr: &mut Trace) {
    assert!(ox.full && tr.is_empty());
    let c = Ctx {
        om,
        ox,
        tfv: tvec(om),
        nq: nqf(om.m),
    };
    let (mut i, mut k) = (ox.l, 0usize);
    tr.append(St::T, 0, i as i32, 0.0);
    tr.append(St::C, 0, i as i32, 0.0);
    let mut s0 = St::C;
    while s0 != St::S {
        let s1 = match s0 {
            St::M => {
                let s = c.select_m(rng, i, k);
                k -= 1;
                i -= 1;
                s
            }
            St::D => {
                let s = c.select_d(rng, i, k);
                k -= 1;
                s
            }
            St::I => {
                let s = c.select_i(rng, i, k);
                i -= 1;
                s
            }
            St::N => {
                if i == 0 {
                    St::S
                } else {
                    St::N
                }
            }
            St::C | St::J => c.select_cj(rng, i, s0),
            St::E => {
                let (s, kk) = c.select_e(rng, i);
                k = kk;
                s
            }
            St::B => c.select_b(rng, i),
            St::S | St::T => unreachable!(),
        };
        tr.append(s1, k as i32, i as i32, 0.0);
        if s1 == St::M {
            // the next M states, if the path stays on this diagonal
            if s0 == St::M {
                if i > AHEAD && k > AHEAD {
                    c.prefetch_m(i - AHEAD, k - AHEAD);
                }
            } else {
                for d in 0..=AHEAD.min(i).min(k) {
                    c.prefetch_m(i - d, k - d);
                }
            }
        }
        if matches!(s1, St::N | St::J | St::C) && s1 == s0 {
            i -= 1;
        }
        s0 = s1;
    }
    tr.m = om.m;
    tr.l = ox.l;
    tr.reverse();
}

/// [`Sampler`]'s mark for a row whose E sums can't be kept (a cell is negative or NaN, so the
/// sums might not rise), or that would pass [`E_POOL`]: its E is drawn as HMMER draws it.
const E_UNKEPT: u32 = u32::MAX;

/// Most running sums (f64) a [`Sampler`] keeps for E rows: 16 MB.
const E_POOL: usize = 1 << 21;

/// [`CellCache`]'s mark for an empty slot.
const CELL_EMPTY: u64 = u64::MAX;

/// Fewest and most slots a [`CellCache`] has (the most: 10 MB).
const CELLS_MIN: usize = 1 << 12;
const CELLS_MAX: usize = 1 << 18;

/// The thresholds of the M, D and I choices one region's samples have made so far, by state and
/// cell (open addressing, at most half full). Samples mostly retrace the same cells: 77% of
/// the M, D and I steps on tr52 x four organelle genomes.
#[derive(Clone, Debug, Default)]
struct CellCache {
    keys: Vec<u64>,
    vals: Vec<[f64; 4]>,
    len: usize,
}

impl CellCache {
    /// Empties it (and gives back most of a table a long region grew).
    fn reset(&mut self) {
        let want = (4 * self.len)
            .next_power_of_two()
            .clamp(CELLS_MIN, CELLS_MAX);
        if self.keys.is_empty() || 2 * want < self.keys.len() {
            self.keys = vec![CELL_EMPTY; want];
            self.vals = vec![[0.0; 4]; want];
        } else if self.len > 0 {
            self.keys.fill(CELL_EMPTY);
        }
        self.len = 0;
    }

    #[inline(always)]
    fn home(key: u64, slots: usize) -> usize {
        (key.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> (64 - slots.trailing_zeros())) as usize
    }

    /// The value kept for `key`, or `make`'s, kept if there is room.
    #[inline(always)]
    fn get(&mut self, key: u64, make: impl FnOnce() -> [f64; 4]) -> [f64; 4] {
        let mask = self.keys.len() - 1;
        let mut s = Self::home(key, self.keys.len());
        loop {
            let k = self.keys[s];
            if k == key {
                return self.vals[s];
            }
            if k == CELL_EMPTY {
                break;
            }
            s = (s + 1) & mask;
        }
        let v = make();
        if 2 * (self.len + 1) > self.keys.len() {
            if self.keys.len() >= CELLS_MAX {
                return v;
            }
            self.grow();
            let mask = self.keys.len() - 1;
            s = Self::home(key, self.keys.len());
            while self.keys[s] != CELL_EMPTY {
                s = (s + 1) & mask;
            }
        }
        self.keys[s] = key;
        self.vals[s] = v;
        self.len += 1;
        v
    }

    #[cold]
    fn grow(&mut self) {
        let n = 2 * self.keys.len();
        let keys = std::mem::replace(&mut self.keys, vec![CELL_EMPTY; n]);
        let vals = std::mem::replace(&mut self.vals, vec![[0.0; 4]; n]);
        for (k, v) in keys.into_iter().zip(vals) {
            if k != CELL_EMPTY {
                let mut s = Self::home(k, n);
                while self.keys[s] != CELL_EMPTY {
                    s = (s + 1) & (n - 1);
                }
                self.keys[s] = k;
                self.vals[s] = v;
            }
        }
    }
}

// stochastic_trace without building traces, for src/domaindef's region clustering; not API
#[doc(hidden)]
/// [`stochastic_trace`] then [`Trace::index`], many times from one full Forward matrix, without
/// building the traces: each sample's domains (and, for null2, the residues each domain's
/// nodes emitted), from the same random numbers as the traces, so the same domains.
///
/// What it does that HMMER doesn't, each giving HMMER's choices:
/// - A C, J or B state's choice depends only on its row, so `fchoose`'s thresholds (the running
///   sums of the normalised path probabilities over their total, formed as `fchoose` forms
///   them) are worked out once a row for every sample ([`prepare`](Self::prepare)).
/// - E(i)'s cell is the first whose running sum passes the number drawn. A row's running sums
///   never fall (every term is +0 or more), so once kept, the cell is found by binary search;
///   a number past the last sum (where HMMER goes round the row again) takes HMMER's scan.
/// - A sample stops at its first N state: from there it is N states down to S, with no draws.
/// - An M, D or I state's thresholds depend only on its cell, so they are kept (by cell, for
///   the region's samples) the first time a sample passes there.
#[derive(Clone, Debug, Default)]
pub struct Sampler {
    /// Per row: C's thresholds (C or E), then J's (J or E).
    cj: Vec<[f64; 4]>,
    /// Per row: B's thresholds (N or J).
    b: Vec<[f64; 2]>,
    /// Per row: 0 if its E sums aren't kept yet, [`E_UNKEPT`], or 1 + their slot in `epool`.
    erow: Vec<u32>,
    epool: Vec<f64>,
    /// The domains of the last sample, last first: `[sqfrom, sqto, hmmfrom, hmmto]` as
    /// [`Trace::index`] gives them.
    pub doms: Vec<[i32; 4]>,
    /// With null2, each domain's odds (Kp values a domain) in `doms` order.
    pub null2: Vec<f32>,
    /// M, D and I thresholds kept for this region.
    cells: CellCache,
}

/// `fchoose`'s thresholds for a path of probabilities `p` (normalised here as `fnorm`
/// normalises them): its running sums over their total (which is the last running sum, as
/// `fchoose` adds them up the same way).
#[inline(always)]
fn thresholds<const N: usize>(mut p: [f32; N]) -> [f64; N] {
    fnorm(&mut p);
    let mut s = [0.0f64; N];
    let mut sum = 0.0f64;
    for (s, &v) in s.iter_mut().zip(&p) {
        sum += v as f64;
        *s = sum;
    }
    s.map(|s| s / sum)
}

fn thresholds2(p: [f32; 2]) -> [f64; 2] {
    thresholds(p)
}

/// `fchoose` from its [`thresholds`]: one number drawn.
#[inline(always)]
fn choose(rng: &mut Rng, t: &[f64]) -> usize {
    let roll = rng.random();
    match t.iter().position(|&t| roll < t) {
        Some(z) => z,
        None => panic!("esl_rnd_FChoose: no choice made (thresholds {t:?})"),
    }
}

#[inline(always)]
fn choose2(rng: &mut Rng, t: [f64; 2]) -> usize {
    choose(rng, &t)
}

/// [`CellCache`]'s key for state `s` (0 M, 1 D, 2 I) of cell (i, k).
#[inline(always)]
fn cell_key(s: u64, i: usize, k: usize) -> u64 {
    debug_assert!(i < 1 << 32 && k < 1 << 30);
    ((i as u64) << 32) | ((k as u64) << 2) | s
}

impl Sampler {
    /// Readies the sampler for full Forward matrix `ox` of `om` (as configured for it).
    pub fn prepare(&mut self, om: &OProfile, ox: &FMatrix) {
        assert!(ox.full);
        let (l, xf, x) = (ox.l, &om.xf, &ox.xmx);
        self.cj.clear();
        // (C and J aren't left from row 0: a draw there panics, as HMMER's index would fail)
        self.cj.push([f64::NAN; 4]);
        for i in 1..=l {
            let (a, e, sc) = (&x[i - 1], x[i][xc::E], x[i][xc::SCALE]);
            let c = thresholds2([
                fm(a[xc::C], xf[xs::C][oxs::LOOP]),
                fm(fm(e, xf[xs::E][oxs::MOVE]), sc),
            ]);
            let j = thresholds2([
                fm(a[xc::J], xf[xs::J][oxs::LOOP]),
                fm(fm(e, xf[xs::E][oxs::LOOP]), sc),
            ]);
            self.cj.push([c[0], c[1], j[0], j[1]]);
        }
        self.b.clear();
        self.b.extend(x[..=l].iter().map(|r| {
            thresholds2([
                fm(r[xc::N], xf[xs::N][oxs::MOVE]),
                fm(r[xc::J], xf[xs::J][oxs::MOVE]),
            ])
        }));
        self.erow.clear();
        self.erow.resize(l + 1, 0);
        self.epool.clear();
        self.cells.reset();
    }

    /// One sampled trace's domains into [`doms`](Self::doms) (with `n2w`, their null2 odds
    /// into [`null2`](Self::null2), as `null2_by_trace` gives them from each domain's span of
    /// the trace). `rng` draws what [`stochastic_trace`] draws. [`prepare`](Self::prepare)
    /// must have been called for `om` and `ox`.
    pub fn sample(
        &mut self,
        rng: &mut Rng,
        om: &OProfile,
        ox: &FMatrix,
        mut n2w: Option<&mut Null2Work>,
    ) {
        let c = Ctx {
            om,
            ox,
            tfv: tvec(om),
            nq: nqf(om.m),
        };
        debug_assert_eq!(self.erow.len(), ox.l + 1);
        self.doms.clear();
        self.null2.clear();
        if let Some(w) = n2w.as_deref_mut() {
            w.ready(c.nq);
        }
        let (mut i, mut k) = (ox.l, 0usize);
        let mut s0 = St::C;
        let mut dom = [0i32; 4];
        let (mut seen_m, mut ld) = (false, 0usize);
        loop {
            let s1 = match s0 {
                St::M => {
                    let t = self.cells.get(cell_key(0, i, k), || c.m_thresholds(i, k));
                    let s = [St::B, St::M, St::I, St::D][choose(rng, &t)];
                    k -= 1;
                    i -= 1;
                    s
                }
                St::D => {
                    let t = self.cells.get(cell_key(1, i, k), || c.d_thresholds(i, k));
                    let s = [St::M, St::D][choose(rng, &t[..2])];
                    k -= 1;
                    s
                }
                St::I => {
                    let t = self.cells.get(cell_key(2, i, k), || c.i_thresholds(i, k));
                    let s = [St::M, St::I][choose(rng, &t[..2])];
                    i -= 1;
                    s
                }
                St::C => [St::C, St::E][choose2(rng, [self.cj[i][0], self.cj[i][1]])],
                St::J => [St::J, St::E][choose2(rng, [self.cj[i][2], self.cj[i][3]])],
                St::E => {
                    let (s, kk) = self.select_e(&c, rng, i);
                    k = kk;
                    s
                }
                St::B => [St::N, St::J][choose2(rng, self.b[i])],
                St::N | St::S | St::T => unreachable!(),
            };
            match s1 {
                St::M => {
                    // (going backwards: the first M is the domain's last, the last its first)
                    if !seen_m {
                        (dom[1], dom[3], seen_m) = (i as i32, k as i32, true);
                    }
                    (dom[0], dom[2]) = (i as i32, k as i32);
                    if let Some(w) = n2w.as_deref_mut() {
                        w.count(k);
                        ld += 1;
                    }
                    // the next M states, if the path stays on this diagonal
                    if s0 == St::M {
                        if i > AHEAD && k > AHEAD {
                            c.prefetch_m(i - AHEAD, k - AHEAD);
                        }
                    } else {
                        for d in 0..=AHEAD.min(i).min(k) {
                            c.prefetch_m(i - d, k - d);
                        }
                    }
                }
                St::I => {
                    if let Some(w) = n2w.as_deref_mut() {
                        w.count(k);
                        ld += 1;
                    }
                }
                St::E => (dom, seen_m, ld) = ([0; 4], false, 0),
                St::B => {
                    self.doms.push(dom);
                    if let Some(w) = n2w.as_deref_mut() {
                        let odds = w.odds(om, ld, 0.0, 0.0, 0.0);
                        self.null2.extend_from_slice(odds);
                    }
                }
                // N states down to S: no draws and no domains
                St::N => break,
                _ => {}
            }
            if matches!(s1, St::J | St::C) && s1 == s0 {
                i -= 1;
            }
            s0 = s1;
        }
    }

    /// [`Ctx::select_e`], from row i's running sums once they are kept.
    fn select_e(&mut self, c: &Ctx, rng: &mut Rng, i: usize) -> (St, usize) {
        let roll = rng.random();
        self.select_e_roll(c, i, roll)
    }

    /// [`select_e`](Self::select_e) with the number it drew.
    fn select_e_roll(&mut self, c: &Ctx, i: usize, roll: f64) -> (St, usize) {
        let nq = c.nq;
        let n = 8 * nq;
        let mut slot = self.erow[i];
        if slot == 0 {
            slot = E_UNKEPT;
            if self.epool.len() + n <= E_POOL {
                // the running sums in the order select_e adds the cells
                let norm = c.e_norm(i);
                let at = self.epool.len();
                let (mut sum, mut rising) = (0.0f64, true);
                for q in 0..nq {
                    for s in [M_, D_] {
                        for v in c.cell(i, q, s).mul_ftz(norm).to_array() {
                            rising &= v >= 0.0;
                            sum += v as f64;
                            self.epool.push(sum);
                        }
                    }
                }
                if rising {
                    slot = (at / n) as u32 + 1;
                } else {
                    self.epool.truncate(at);
                }
            }
            self.erow[i] = slot;
        }
        if slot != E_UNKEPT {
            let sums = &self.epool[(slot as usize - 1) * n..][..n];
            let z = sums.partition_point(|&s| s <= roll);
            if z < n {
                let (qs, r) = (z / 4, z % 4);
                return ([St::M, St::D][qs % 2], r * nq + qs / 2 + 1);
            }
        }
        c.select_e_roll(i, roll)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::fwdback::forward;
    use crate::dp::null2::null2_by_trace_into;
    use crate::dp::testrand::{Rand, filter_targets, fixture_models, random_seq};
    use crate::{Bg, Mode, Profile};

    /// Targets with regions of several domains: the filters' targets, and repeats of the
    /// consensus with random residues between them and a few changed.
    fn ensemble_targets(rng: &mut Rand, hmm: &crate::Hmm) -> Vec<Vec<u8>> {
        let mut ts: Vec<Vec<u8>> = filter_targets(rng, hmm)
            .into_iter()
            .filter(|t| t.len() <= 3000)
            .collect();
        let cons: Vec<u8> = (1..=hmm.m)
            .map(|k| {
                let p = hmm.mat(k);
                (0..p.len()).max_by(|&a, &b| p[a].total_cmp(&p[b])).unwrap() as u8
            })
            .collect();
        for copies in [2, 3, 6] {
            let mut t = random_seq(rng, hmm.alphabet, 30);
            for _ in 0..copies {
                let mut c = cons.clone();
                for _ in 0..c.len() / 10 {
                    let z = rng.below(c.len());
                    c[z] = rng.below(hmm.k()) as u8;
                }
                t.extend(&c[rng.below(c.len() / 4 + 1)..]);
                let gap = rng.below(40);
                t.extend(random_seq(rng, hmm.alphabet, gap));
            }
            if t.len() <= 3000 {
                ts.push(t);
            }
        }
        ts
    }

    /// The sampler's domains and null2 odds, and its draws, are those of `stochastic_trace`,
    /// `Trace::index` and `null2_by_trace_into` on the same random numbers: 200 samples a
    /// target (with null2 and without), every fixture model, targets with one to many
    /// domains.
    #[test]
    fn sampler_matches_stochastic_traces() {
        let mut trng = Rand(0x5eed_1234);
        let (mut samples, mut doms, mut multi) = (0usize, 0usize, 0usize);
        let mut smp = Sampler::default();
        let (mut w1, mut w2) = (Null2Work::default(), Null2Work::default());
        let bits = |v: &[f32]| v.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        for hmm in fixture_models() {
            let bg = Bg::new(hmm.alphabet);
            let mut om = OProfile::convert(&Profile::config(&hmm, &bg, 100, Mode::Local));
            let kp = hmm.alphabet.kp();
            let mut fwd = FMatrix::new();
            for (n, dsq) in ensemble_targets(&mut trng, &hmm).iter().enumerate() {
                om.reconfig_multihit(dsq.len());
                if dsq.is_empty() || forward(&om, dsq, &mut fwd, true).is_err() {
                    continue;
                }
                let with_null2 = n % 2 == 0;
                let mut ra = Rng::new(42 + n as u32);
                let mut rb = ra.clone();
                smp.prepare(&om, &fwd);
                let mut tr = Trace::new(false);
                for t in 0..200 {
                    tr.reuse();
                    stochastic_trace(&mut ra, &om, &fwd, &mut tr);
                    tr.index();
                    smp.sample(&mut rb, &om, &fwd, with_null2.then_some(&mut w2));
                    let want: Vec<[i32; 4]> = (0..tr.ndom)
                        .map(|d| [tr.sqfrom[d], tr.sqto[d], tr.hmmfrom[d], tr.hmmto[d]])
                        .collect();
                    let got: Vec<[i32; 4]> = smp.doms.iter().rev().copied().collect();
                    assert_eq!(want, got, "{} target {n} sample {t}", hmm.name);
                    if with_null2 {
                        for d in 0..tr.ndom {
                            let r = tr.ndom - 1 - d;
                            assert_eq!(
                                bits(null2_by_trace_into(
                                    &om,
                                    &tr,
                                    tr.tfrom[d],
                                    tr.tto[d],
                                    &mut w1
                                )),
                                bits(&smp.null2[r * kp..(r + 1) * kp]),
                                "{} target {n} sample {t} domain {d}",
                                hmm.name
                            );
                        }
                    }
                    let next = |r: &Rng| r.clone().random().to_bits();
                    assert_eq!(next(&ra), next(&rb), "{} target {n} sample {t}", hmm.name);
                    samples += 1;
                    doms += tr.ndom;
                    multi += (tr.ndom > 1) as usize;
                }
            }
        }
        assert!(
            samples > 10_000 && multi > 2_000 && doms > samples + samples / 2,
            "{samples} samples, {multi} with several domains, {doms} domains"
        );
    }

    /// E's cell drawn from a row's kept running sums is the scan's, for numbers all over
    /// [0, 1): on real rows, on rows whose sums stop short of 1 (E inflated, so the scan goes
    /// round the row again), and on rows with a negative cell (whose sums can't be kept).
    #[test]
    fn kept_e_sums_draw_as_the_scan() {
        let hmm = &fixture_models()[0];
        let mut trng = Rand(77);
        let dsq = ensemble_targets(&mut trng, hmm).pop().unwrap();
        let bg = Bg::new(hmm.alphabet);
        let mut om = OProfile::convert(&Profile::config(hmm, &bg, 100, Mode::Local));
        om.reconfig_multihit(dsq.len());
        let mut fwd = FMatrix::new();
        forward(&om, &dsq, &mut fwd, true).unwrap();
        let mut inflated = fwd.clone();
        for x in inflated.xmx.iter_mut() {
            x[xc::E] *= 2.0;
        }
        // (a small cell made negative: the sums fall there, but still pass every roll within a
        // few rounds of the row)
        let mut negative = fwd.clone();
        let nq = nqf(om.m);
        let mut negated = 0;
        for i in 1..=dsq.len() {
            let e = negative.xmx[i][xc::E];
            for q in 0..nq {
                let a = negative.at(i, q) + M_;
                let mut v = negative.dp[a].to_array();
                if v[1] > 0.0 && v[1] < e / 1000.0 {
                    v[1] = -v[1];
                    negative.dp[a] = F4::from_array(v);
                    negated += 1;
                    break;
                }
            }
        }
        let (mut drawn, mut kept, mut unkept) = (0, 0, 0);
        for (what, ox) in [
            ("real", &fwd),
            ("inflated", &inflated),
            ("negative", &negative),
        ] {
            let c = Ctx {
                om: &om,
                ox,
                tfv: tvec(&om),
                nq,
            };
            let mut smp = Sampler::default();
            smp.prepare(&om, ox);
            for i in 1..=dsq.len() {
                let e = ox.xmx[i][xc::E];
                if e.is_nan() || e <= 0.0 {
                    continue;
                }
                for z in 0..1000 {
                    let roll = z as f64 / 1000.0 + 1.0 / 3000.0;
                    let want = c.select_e_roll(i, roll);
                    assert_eq!(
                        want,
                        smp.select_e_roll(&c, i, roll),
                        "{what} row {i} roll {roll}"
                    );
                    drawn += 1;
                }
                if smp.erow[i] == E_UNKEPT {
                    unkept += 1;
                } else {
                    kept += 1;
                }
            }
        }
        assert!(
            drawn > 100_000 && kept > 50 && unkept >= negated && negated > 10,
            "{drawn} draws, {kept} rows kept, {unkept} not ({negated} negated)"
        );
    }

    /// The cell cache gives back what it was given, grows, stops keeping new cells at its
    /// largest (still answering), and shrinks again for a small region.
    #[test]
    fn cell_cache_keeps_what_it_was_given() {
        let mut cc = CellCache::default();
        let val = |key: u64| [key as f64, -(key as f64), 0.5, 1.0];
        for round in 0..2 {
            cc.reset();
            let n = if round == 0 { CELLS_MAX } else { 1000 };
            let (mut made, mut asked) = (0usize, 0usize);
            for pass in 0..2 {
                for z in 0..n {
                    let key = cell_key((z % 3) as u64, 7 + z / 300, 1 + z % 300);
                    let mut fresh = false;
                    let got = cc.get(key, || {
                        fresh = true;
                        val(key)
                    });
                    assert_eq!(got, val(key), "round {round} pass {pass} key {key}");
                    made += fresh as usize;
                    asked += 1;
                }
            }
            assert!(cc.len <= cc.keys.len() / 2 && cc.keys.len() <= CELLS_MAX);
            if round == 0 {
                // (half the largest table kept; the rest made again on the second pass)
                assert_eq!(cc.len, CELLS_MAX / 2);
                assert_eq!(made, n + (n - CELLS_MAX / 2));
            } else {
                assert_eq!(cc.keys.len(), CELLS_MAX, "kept from the large round");
                assert_eq!(made, n);
            }
            assert_eq!(asked, 2 * n);
        }
        cc.reset();
        assert_eq!(cc.keys.len(), CELLS_MIN, "shrunk after a small round");
    }

    /// `fnorm` with every step flushed, as HMMER computes it.
    fn fnorm_ftz(v: &mut [f32]) {
        let (mut sum, mut c) = (0.0f32, 0.0f32);
        for &x in v.iter() {
            let y = ftz(x - c);
            let t = ftz(sum + y);
            c = ftz(ftz(t - sum) - y);
            sum = t;
        }
        if sum != 0.0 {
            for x in v.iter_mut() {
                *x = ftz(*x / sum);
            }
        } else {
            let u = (1.0 / v.len() as f32 as f64) as f32;
            v.fill(u);
        }
    }

    /// The unflushed Kahan chain gives HMMER's bits: random vectors of 2 and 4 values over a
    /// wide range of magnitudes (zeros, values near 2^-102 and near the smallest normal, which
    /// take the flushed path, and ratios that make the divisions subnormal).
    #[test]
    fn fnorm_fast_path_is_exact() {
        let mut s = 0x9e3779b97f4a7c15u64;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        let mut fast = 0;
        for t in 0..2_000_000 {
            let n = if t % 2 == 0 { 2 } else { 4 };
            let mut v = [0.0f32; 4];
            for x in v.iter_mut().take(n) {
                let r = next();
                *x = match r % 8 {
                    0 => 0.0,
                    1 => f32::MIN_POSITIVE * (1.0 + (r >> 40) as f32 / (1u64 << 24) as f32),
                    2 => KAHAN_SAFE * (1.0 + (r >> 40) as f32 / (1u64 << 24) as f32),
                    _ => {
                        let e = ((r >> 8) % 140) as i32 - 120;
                        (1.0 + (r >> 40) as f32 / (1u64 << 24) as f32) * 2f32.powi(e)
                    }
                };
                *x = ftz(*x);
            }
            let v = &mut v[..n];
            if v.iter().all(|&x| x == 0.0 || x >= KAHAN_SAFE) {
                fast += 1;
            }
            let mut a = v.to_vec();
            let mut b = v.to_vec();
            fnorm(&mut a);
            fnorm_ftz(&mut b);
            let (a, b): (Vec<u32>, Vec<u32>) = (
                a.iter().map(|x| x.to_bits()).collect(),
                b.iter().map(|x| x.to_bits()).collect(),
            );
            assert_eq!(a, b, "input {v:?}");
        }
        assert!(fast > 500_000, "fast path taken {fast} times");
    }
}
