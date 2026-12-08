//! State paths (`P7_TRACE`, `p7_trace.c`): built backwards by a traceback, then reversed.

/// `p7t_statetype_e`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum St {
    M = 1,
    D = 2,
    I = 3,
    S = 4,
    N = 5,
    B = 6,
    E = 7,
    C = 8,
    T = 9,
    J = 10,
}

#[derive(Clone, Debug, Default)]
pub struct Trace {
    pub st: Vec<St>,
    /// Model node for M, D, I; else 0.
    pub k: Vec<i32>,
    /// Residue emitted (1-based) for M, I and the second and later N, C, J; else 0.
    pub i: Vec<i32>,
    /// Posterior probability of each emitted residue, when built with one.
    pub pp: Vec<f32>,
    pub with_pp: bool,
    pub m: usize,
    pub l: usize,
    /// Domain index (`p7_trace_Index`): trace positions of each B and E, and the first and
    /// last M's residue and node.
    pub ndom: usize,
    pub tfrom: Vec<usize>,
    pub tto: Vec<usize>,
    pub sqfrom: Vec<i32>,
    pub sqto: Vec<i32>,
    pub hmmfrom: Vec<i32>,
    pub hmmto: Vec<i32>,
}

impl Trace {
    pub fn new(with_pp: bool) -> Trace {
        Trace {
            with_pp,
            ..Default::default()
        }
    }

    pub fn len(&self) -> usize {
        self.st.len()
    }

    pub fn is_empty(&self) -> bool {
        self.st.is_empty()
    }

    /// `p7_trace_Reuse`.
    pub fn reuse(&mut self) {
        self.st.clear();
        self.k.clear();
        self.i.clear();
        self.pp.clear();
        self.ndom = 0;
        self.m = 0;
        self.l = 0;
    }

    /// `p7_trace_Append` / `p7_trace_AppendWithPP`.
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

    /// `p7_trace_Index`.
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
