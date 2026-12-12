//! Domain definition's matrices shared by the threads of a long-target search (nhmmer,
//! nhmmscan) under a memory budget ([`MatPool`]).

use std::sync::{Arc, Condvar, Mutex};

use super::longtarget::{DdefMats, MatLender};

/// The least memory budget for domain definition's matrices, per thread: models of a few
/// hundred nodes (repeats, tRNAs) can have regions many times their length, which shouldn't
/// wait on each other.
pub(crate) const BUDGET_PER_THREAD: u64 = 64 << 20;

/// The default memory budget for domain definition's matrices, in sets for a full-length hit
/// of the longest model.
pub(crate) fn default_sets(threads: usize) -> f64 {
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
pub(crate) fn matrix_need(m: usize, maxlen: usize) -> u64 {
    let rows = maxlen as u64 + 1;
    let full = 2 * (rows * 3 * crate::oprofile::nqf(m) as u64 * 16 + rows * 24);
    full + (6 * full).min(ENVM_GROWTH)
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
pub(crate) struct MatPool {
    budget: u64,
    /// Needs up to this many bytes aren't lent: the workspace uses (and keeps) its own.
    own: u64,
    st: Mutex<PoolState>,
    cv: Condvar,
}

/// How a long-target search shares domain definition's matrices ([`MatPool::for_unit`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct MatBudget {
    /// Sets for a full-length hit of the longest model; `None` for the default.
    pub sets: Option<f64>,
    /// Bytes a workspace may hold of its own: windows needing no more don't borrow.
    pub own: u64,
}

impl MatBudget {
    /// nhmmer's, from `MMHM_MATRIX_SETS=K`: K sets, with windows of small models (or short
    /// regions) on each thread's own matrices, which it reuses (lending those too cost tr52
    /// x Arabidopsis a quarter of its time, in matrices freed and zeroed again). `None`
    /// without it: each thread keeps its own matrices, as HMMER's do. A budget costs time
    /// wherever big models' domain definitions wait for each other (8 threads, against none:
    /// barrnap x Arabidopsis 2.6 GB, 437 s against 4.0 GB, 314 s; HMMER 2.8 GB, 452 s).
    pub(crate) fn nhmmer() -> Option<MatBudget> {
        let sets: f64 = std::env::var("MMHM_MATRIX_SETS").ok()?.parse().ok()?;
        Some(MatBudget {
            sets: Some(sets),
            own: BUDGET_PER_THREAD,
        })
    }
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
    /// A pool whose budget is `sets` (default: [`default_sets`], or `MMHM_MATRIX_SETS`, or
    /// for nhmmscan's sake `MMHM_SCAN_SETS`) times `unit` bytes, the need of one full-length
    /// hit of the longest model, and at least [`BUDGET_PER_THREAD`] a thread of the current
    /// rayon pool; 0 sets lends one set at a time. Windows needing up to `own` bytes use
    /// their workspace's own matrices.
    pub(crate) fn for_unit(unit: u64, sets: Option<f64>, own: u64) -> Arc<dyn MatLender> {
        let threads = rayon::current_num_threads();
        let sets = sets.unwrap_or_else(|| {
            ["MMHM_MATRIX_SETS", "MMHM_SCAN_SETS"]
                .iter()
                .find_map(|k| std::env::var(k).ok().and_then(|v| v.parse().ok()))
                .unwrap_or_else(|| default_sets(threads))
        });
        let budget = if sets > 0.0 {
            ((unit as f64 * sets) as u64).max(threads as u64 * BUDGET_PER_THREAD)
        } else {
            0
        };
        Arc::new(MatPool::new(budget, own))
    }

    fn new(budget: u64, own: u64) -> MatPool {
        MatPool {
            budget,
            own,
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
    fn lends(&self, m: usize, rows: usize) -> bool {
        matrix_need(m, rows) > self.own
    }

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
