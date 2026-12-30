//! Parse trees (`Parsetree_t`, `cm_parsetree.c`): the alignment of a CM to a sequence as a
//! tree of states, each with the residues it spans.

// public for dev/cmdump_hb_fmt.rs (tests/cm_hb_ref.rs, examples/cmdump_hb.rs), not API
#![doc(hidden)]

/// `TRACE_LEFT_CHILD`, `TRACE_RIGHT_CHILD`: where a node is attached to its parent.
pub const LEFT: i32 = 1;
pub const RIGHT: i32 = 2;

/// Truncation mode of a node (`TRMODE_J`, Infernal's value: the whole subtree is aligned).
pub const TRMODE_J: u8 = 3;

/// A parse tree. Node 0 is the root; `state[n] == M` marks a local end (EL).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Parsetree {
    /// First residue spanned (1-based, in the aligned sequence).
    pub emitl: Vec<i32>,
    /// Last residue spanned.
    pub emitr: Vec<i32>,
    pub state: Vec<i32>,
    pub mode: Vec<u8>,
    /// Left and right children and parent (-1 for none).
    pub nxtl: Vec<i32>,
    pub nxtr: Vec<i32>,
    pub prv: Vec<i32>,
}

impl Parsetree {
    /// Number of nodes.
    pub fn n(&self) -> usize {
        self.state.len()
    }

    /// `InsertTraceNode`: add a node under node `y` (-1 for the root) on side `whichway`;
    /// returns its index.
    pub fn insert(&mut self, y: i32, whichway: i32, emitl: i32, emitr: i32, state: i32) -> i32 {
        self.insert_with_mode(y, whichway, emitl, emitr, state, TRMODE_J)
    }

    /// `InsertTraceNodewithMode`: [`Parsetree::insert`] of a node in truncation mode `mode`
    /// (`trunc::trmode` values).
    pub fn insert_with_mode(
        &mut self,
        y: i32,
        whichway: i32,
        emitl: i32,
        emitr: i32,
        state: i32,
        mode: u8,
    ) -> i32 {
        let n = self.state.len() as i32;
        let a = if y >= 0 {
            if whichway == LEFT {
                self.nxtl[y as usize]
            } else {
                self.nxtr[y as usize]
            }
        } else {
            -1
        };
        self.emitl.push(emitl);
        self.emitr.push(emitr);
        self.state.push(state);
        self.mode.push(mode);
        self.nxtl.push(a);
        self.nxtr.push(-1);
        self.prv.push(y);
        if y >= 0 {
            if whichway == LEFT {
                self.nxtl[y as usize] = n;
            } else {
                self.nxtr[y as usize] = n;
            }
        }
        if a != -1 {
            self.prv[a as usize] = n;
        }
        n
    }
}
