//! State paths (`P7_TRACE`, `p7_trace.c`): a traceback through a profile's states, built
//! backwards and then reversed.
//!
//! A [`Trace`] is how an alignment of a sequence to a model is held: each step a state
//! ([`St`]), its model node and the residue it emits. Each hmmsearch or hmmscan domain keeps
//! its optimal accuracy trace ([`crate::domaindef::Domain::tr`]), and hmmalign makes one per
//! sequence.

/// A state of the profile (`p7t_statetype_e`, with the same numbers).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum St {
    /// Match state (`p7T_M`): emits a residue aligned to a node.
    M = 1,
    /// Delete state (`p7T_D`): a node with no residue.
    D = 2,
    /// Insert state (`p7T_I`): emits a residue between two nodes.
    I = 3,
    /// Start state (`p7T_S`).
    S = 4,
    /// N state (`p7T_N`): unaligned residues before the first domain.
    N = 5,
    /// Begin state (`p7T_B`): the start of a domain.
    B = 6,
    /// End state (`p7T_E`): the end of a domain.
    E = 7,
    /// C state (`p7T_C`): unaligned residues after the last domain.
    C = 8,
    /// Terminal state (`p7T_T`).
    T = 9,
    /// J state (`p7T_J`): unaligned residues between two domains.
    J = 10,
}

/// A state path through a profile for one sequence (`P7_TRACE`): parallel vectors of states,
/// nodes, residues and posterior probabilities, one entry per step.
///
/// A traceback appends steps from the end ([`append`](Self::append)), then
/// [`reverse`](Self::reverse) puts them in order, S first and T last. [`index`](Self::index)
/// then finds each domain's span. Residues are numbered from 1.
#[derive(Clone, Debug, Default)]
pub struct Trace {
    /// The state of each step.
    pub st: Vec<St>,
    /// Model node for M, D, I; else 0.
    pub k: Vec<i32>,
    /// Residue emitted (1-based) for M, I and the second and later N, C, J; else 0.
    pub i: Vec<i32>,
    /// Posterior probability of each emitted residue, when built with one.
    pub pp: Vec<f32>,
    /// Whether `pp` is kept (a trace made with posterior probabilities).
    pub with_pp: bool,
    /// The model's length in nodes (`tr->M`), set by the traceback.
    pub m: usize,
    /// The length of the sequence the traceback ran on (`tr->L`). A domain's trace runs on its
    /// envelope, so this can be shorter than the target.
    pub l: usize,
    /// Domain index (`p7_trace_Index`): trace positions of each B and E, and the first and
    /// last M's residue and node.
    pub ndom: usize,
    /// The trace position of each domain's B state ([`index`](Self::index)).
    pub tfrom: Vec<usize>,
    /// The trace position of each domain's E state.
    pub tto: Vec<usize>,
    /// The residue of each domain's first M state.
    pub sqfrom: Vec<i32>,
    /// The residue of each domain's last M state.
    pub sqto: Vec<i32>,
    /// The node of each domain's first M state.
    pub hmmfrom: Vec<i32>,
    /// The node of each domain's last M state.
    pub hmmto: Vec<i32>,
}

impl Trace {
    /// An empty trace, keeping posterior probabilities if `with_pp`.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::trace::{St, Trace};
    ///
    /// // S N B M1(x1) M2(x2) E C T, appended backwards as a traceback does
    /// let mut tr = Trace::new(false);
    /// for (st, k, i) in [(St::T, 0, 0), (St::C, 0, 0), (St::E, 0, 0), (St::M, 2, 2),
    ///                    (St::M, 1, 1), (St::B, 0, 0), (St::N, 0, 0), (St::S, 0, 0)] {
    ///     tr.append(st, k, i, 0.0);
    /// }
    /// tr.reverse();
    /// tr.index();
    /// assert_eq!(tr.st[0], St::S);
    /// assert_eq!((tr.ndom, tr.sqfrom[0], tr.sqto[0]), (1, 1, 2));
    /// assert_eq!(tr.first_domain_span(), Some((3, 4)));
    /// ```
    pub fn new(with_pp: bool) -> Trace {
        Trace {
            with_pp,
            ..Default::default()
        }
    }

    /// The number of steps.
    pub fn len(&self) -> usize {
        self.st.len()
    }

    /// Whether the trace has no steps.
    pub fn is_empty(&self) -> bool {
        self.st.is_empty()
    }

    /// Empties the trace for reuse, keeping its memory (`p7_trace_Reuse`).
    pub fn reuse(&mut self) {
        self.st.clear();
        self.k.clear();
        self.i.clear();
        self.pp.clear();
        self.ndom = 0;
        self.m = 0;
        self.l = 0;
    }

    /// Appends a step (`p7_trace_Append` / `p7_trace_AppendWithPP`): state `st` at node `k`
    /// emitting residue `i` with posterior probability `pp`. Node and residue are kept only
    /// where the state has them (see the fields), and `pp` only if the trace keeps them.
    pub fn append(&mut self, st: St, k: i32, i: i32, pp: f32) {
        let repeat = self.st.last() == Some(&st);
        let (ii, kk, p) = match st {
            St::N | St::C | St::J => {
                if repeat {
                    (i, 0, pp)
                } else {
                    (0, 0, 0.0)
                }
            }
            St::S | St::B | St::E | St::T => (0, 0, 0.0),
            St::D => (0, k, 0.0),
            St::M | St::I => (i, k, pp),
        };
        self.st.push(st);
        self.k.push(kk);
        self.i.push(ii);
        if self.with_pp {
            self.pp.push(p);
        }
    }

    /// `p7_trace_Reverse`: N, C, J runs built backwards as C-,Cx,Cx are shifted to Cx,Cx,C-
    /// before the reversal.
    pub fn reverse(&mut self) {
        let n = self.st.len();
        for z in 0..n.saturating_sub(1) {
            let s = self.st[z];
            if matches!(s, St::N | St::C | St::J)
                && self.st[z + 1] == s
                && self.i[z] == 0
                && self.i[z + 1] > 0
            {
                self.i[z] = self.i[z + 1];
                self.i[z + 1] = 0;
                if self.with_pp {
                    self.pp[z] = self.pp[z + 1];
                    self.pp[z + 1] = 0.0;
                }
            }
        }
        self.st.reverse();
        self.k.reverse();
        self.i.reverse();
        if self.with_pp {
            self.pp.reverse();
        }
    }

    /// Finds each domain (`p7_trace_Index`): fills `ndom`, `tfrom`, `tto`, `sqfrom`, `sqto`,
    /// `hmmfrom` and `hmmto` from a reversed trace.
    ///
    /// # Panics
    ///
    /// If an M or E state lies outside a domain (not after a B state), which no traceback
    /// produces.
    pub fn index(&mut self) {
        self.ndom = 0;
        self.tfrom.clear();
        self.tto.clear();
        self.sqfrom.clear();
        self.sqto.clear();
        self.hmmfrom.clear();
        self.hmmto.clear();
        for z in 0..self.st.len() {
            match self.st[z] {
                St::B => {
                    self.tfrom.push(z);
                    self.tto.push(0);
                    self.sqfrom.push(0);
                    self.sqto.push(0);
                    self.hmmfrom.push(0);
                    self.hmmto.push(0);
                }
                St::M => {
                    let d = self.ndom;
                    if self.sqfrom[d] == 0 {
                        self.sqfrom[d] = self.i[z];
                    }
                    if self.hmmfrom[d] == 0 {
                        self.hmmfrom[d] = self.k[z];
                    }
                    self.sqto[d] = self.i[z];
                    self.hmmto[d] = self.k[z];
                }
                St::E => {
                    self.tto[self.ndom] = z;
                    self.ndom += 1;
                }
                _ => {}
            }
        }
    }

    /// The first domain's aligned span as `p7_alidisplay_Create(tr, 0, ..)` finds it without an
    /// index: from the first M after the first B to the last M before the next E. Returns trace
    /// positions (z1, z2), or None if the domain has no M.
    pub fn first_domain_span(&self) -> Option<(usize, usize)> {
        let n = self.st.len();
        let b = self.st.iter().position(|&s| s == St::B)?;
        let z1 = (b + 1..n).find(|&z| self.st[z] == St::M)?;
        let e = (z1..n).find(|&z| self.st[z] == St::E).unwrap_or(n - 1);
        let z2 = (0..=e).rev().find(|&z| self.st[z] == St::M)?;
        Some((z1, z2))
    }
}
