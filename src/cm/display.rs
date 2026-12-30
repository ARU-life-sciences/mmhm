//! Hit alignments as cmsearch shows them: the emit map and consensus structure of a model
//! (`CreateEmitMap()`, `CreateCMConsensus()` in `display.c`) and the alignment display built
//! from a parse tree (`cm_alidisplay_Create()`, `cm_alidisplay_Print()` in `cm_alidisplay.c`).
//!
//! A search returns an [`AliDisplay`] for each reported hit
//! ([`CmResult::ali`](crate::cm::search::CmResult::ali)); [`print_alidisplay`] writes it as
//! the report's alignment block. [`consensus`] and [`emit_map`] give a model's consensus
//! sequence and structure and its nodes' consensus positions. Building a display from a
//! parse tree is the search engine's and hidden from the documentation.
//!
//! # Examples
//!
//! ```
//! use mmhm::cm::display::{consensus, emit_map};
//! use mmhm::cm::{Mode, config::configure, read_cms};
//!
//! # fn main() -> mmhm::Result<()> {
//! # let path = "tests/data/cm/tRNA5.c.cm";
//! let cm = read_cms(path)?.remove(0);
//! let c = configure(&cm, Mode::Glocal, None)?;
//! let cons = consensus(&c);
//! assert_eq!(
//!     String::from_utf8_lossy(&cons.cstr),
//!     "(((((((,,<<<<_______>>>>,<<<<<_______>>>>>,,,,,<<<<<_______>>>>>))))))):"
//! );
//! assert_eq!(
//!     String::from_utf8_lossy(&cons.cseq),
//!     "gCcggcAUAGcgcAgUGGuAgcgCgccagccUgucAagcuggAGgUCCgggGUUCGAUUCcccGUgccgGca"
//! );
//! // the root spans the whole consensus
//! let emap = emit_map(&c);
//! assert_eq!((emap.lpos[0], emap.rpos[0]), (0, cm.clen as i32 + 1));
//! # Ok(())
//! # }
//! ```

use super::config::{Configured, favg, fcount};
use super::parsetree::Parsetree;
use super::trunc::{pass, trmode};
use super::{nd, sid, st};
use crate::alphabet::Alphabet;
use std::fmt::Write as _;

const ABC: Alphabet = Alphabet::Rna;

/// Per-node consensus coordinates of a model (`CMEmitMap_t`): `lpos`/`rpos` are 1-based
/// consensus positions of a node's left and right emissions (or the positions they fall
/// between). Indexed by node, `0..cm.nodes`.
#[derive(Clone, Debug)]
pub struct EmitMap {
    /// Per node, the consensus position (1-based) of its left emission; for a node that emits
    /// nothing on the left, the position before its subtree (0 for the root).
    pub lpos: Vec<i32>,
    /// Per node, the consensus position of its right emission; for a node that emits nothing
    /// on the right, the position after its subtree (`clen + 1` for the root).
    pub rpos: Vec<i32>,
}

/// Computes the consensus positions of every node of a model (`CreateEmitMap()`), walking
/// the guide tree in preorder. See the [module example](self).
///
/// # Panics
///
/// Not for a model from [`crate::cm::config::configure`]; a hand-built model whose node and
/// state tables disagree can index out of bounds.
pub fn emit_map(c: &Configured) -> EmitMap {
    let cm = &c.cm;
    let n = cm.nodes;
    let mut lpos = vec![-1i32; n];
    let mut rpos = vec![-1i32; n];
    let mut cpos = 0i32;
    let mut pda: Vec<usize> = vec![0, 0]; // (on_right, node), node on top
    while let Some(ndx) = pda.pop() {
        let on_right = pda.pop().unwrap();
        let t = cm.ndtype[ndx];
        if on_right == 1 {
            rpos[ndx] = cpos + 1;
            if t == nd::MATP || t == nd::MATR {
                cpos += 1;
            }
        } else {
            if t == nd::MATP || t == nd::MATL {
                cpos += 1;
            }
            lpos[ndx] = cpos;
            let v = cm.nodemap[ndx];
            if t == nd::BIF {
                pda.push(1);
                pda.push(ndx);
                pda.push(0);
                pda.push(cm.ndidx[cm.cnum[v] as usize]);
                pda.push(0);
                pda.push(cm.ndidx[cm.cfirst[v] as usize]);
            } else {
                pda.push(1);
                pda.push(ndx);
                if t != nd::END {
                    pda.push(0);
                    pda.push(ndx + 1);
                }
            }
        }
    }
    EmitMap { lpos, rpos }
}

/// The consensus of a model (`CMConsensus_t`): sequence and structure strings, one byte per
/// consensus position, and each node's 0-based positions in them.
#[derive(Clone, Debug)]
pub struct Consensus {
    /// Consensus sequence, one residue per consensus position (RNA letters): the best
    /// emission of each match state, upper case where it scores at least 3 bits (a pair) or 1
    /// bit (a single residue), else lower case.
    pub cseq: Vec<u8>,
    /// Consensus structure in WUSS, one character per consensus position: `<>`, `()`, `[]` or
    /// `{}` for base pairs by the levels of multifurcation they enclose, `_` hairpin loops,
    /// `-` bulges and interior loops, `,` multifurcation loops and `:` unpaired positions
    /// outside any helix.
    pub cstr: Vec<u8>,
    /// Per node, the 0-based index in `cseq` of its left emission (or where it would be).
    pub lpos: Vec<i32>,
    /// Per node, the 0-based index in `cseq` of its right emission (or where it would be).
    pub rpos: Vec<i32>,
}

/// `createMultifurcationOrderChart()`.
fn multifurcation_order(c: &Configured) -> Vec<i32> {
    let cm = &c.cm;
    let n = cm.nodes;
    let mut height = vec![0i32; n];
    let mut seg_has_pairs = vec![false; n];
    for ndx in (0..n).rev() {
        let v = cm.nodemap[ndx];
        seg_has_pairs[ndx] = match cm.stid[v] {
            sid::MATP_MP => true,
            sid::END_E | sid::BIF_B => false,
            _ => seg_has_pairs[ndx + 1],
        };
        height[ndx] = match cm.stid[v] {
            sid::END_E => 0,
            sid::BIF_B => {
                let left = cm.ndidx[cm.cfirst[v] as usize];
                let right = cm.ndidx[cm.cnum[v] as usize];
                (height[left] + seg_has_pairs[left] as i32)
                    .max(height[right] + seg_has_pairs[right] as i32)
            }
            _ => height[ndx + 1],
        };
    }
    height
}

/// `createFaceCharts()`, including its BEGR case, which reads the B state of the BEGL node
/// processed last (a stale variable in the C).
fn face_charts(c: &Configured) -> (Vec<i32>, Vec<i32>) {
    let cm = &c.cm;
    let n = cm.nodes;
    let mut inface = vec![0i32; n];
    let mut outface = vec![0i32; n];
    for ndx in (0..n).rev() {
        let v = cm.nodemap[ndx];
        inface[ndx] = match cm.ndtype[ndx] {
            nd::END => 0,
            nd::BIF => {
                inface[cm.ndidx[cm.cfirst[v] as usize]] + inface[cm.ndidx[cm.cnum[v] as usize]]
            }
            _ => {
                if cm.ndtype[ndx + 1] == nd::MATP {
                    1
                } else {
                    inface[ndx + 1]
                }
            }
        };
    }
    let mut y = 0usize;
    for ndx in 0..n {
        let v = cm.nodemap[ndx];
        outface[ndx] = match cm.ndtype[ndx] {
            nd::ROOT => 0,
            nd::BEGL => {
                let parent = cm.ndidx[cm.plast[v] as usize];
                y = cm.nodemap[parent];
                let right = cm.ndidx[cm.cnum[y] as usize];
                outface[parent] + inface[right]
            }
            nd::BEGR => {
                let parent = cm.ndidx[cm.plast[v] as usize];
                let left = cm.ndidx[cm.cfirst[y] as usize];
                outface[parent] + inface[left]
            }
            _ => {
                let parent = ndx - 1;
                if cm.ndtype[parent] == nd::MATP {
                    1
                } else {
                    outface[parent]
                }
            }
        };
    }
    (inface, outface)
}

fn argmax(v: &[f32]) -> usize {
    let mut best = 0;
    for i in 1..v.len() {
        if v[i] > v[best] {
            best = i;
        }
    }
    best
}

/// Computes a model's consensus sequence and structure from its configured emission scores
/// (`CreateCMConsensus()`). See the [module example](self).
///
/// # Panics
///
/// Not for a model from [`crate::cm::config::configure`]; a hand-built model whose node and
/// state tables disagree can index out of bounds.
pub fn consensus(c: &Configured) -> Consensus {
    const PDA_RESIDUE: i64 = 0;
    const PDA_STATE: i64 = 1;
    const PDA_MARKER: i64 = 2;
    let cm = &c.cm;
    let sym = ABC.symbols();
    let n = cm.nodes;
    let mut lpos = vec![-1i32; n];
    let mut rpos = vec![-1i32; n];
    let mut cseq = Vec::new();
    let mut cstr = Vec::new();
    let multiorder = multifurcation_order(c);
    let (inface, outface) = face_charts(c);
    let mut pda: Vec<i64> = vec![0, PDA_STATE];
    while let Some(kind) = pda.pop() {
        if kind == PDA_RESIDUE {
            let rchar = pda.pop().unwrap() as u8;
            let rstruc = pda.pop().unwrap() as u8;
            let _pairpartner = pda.pop().unwrap();
            let ndx = pda.pop().unwrap() as usize;
            rpos[ndx] = cseq.len() as i32;
            cseq.push(rchar);
            cstr.push(rstruc);
        } else if kind == PDA_MARKER {
            let ndx = pda.pop().unwrap() as usize;
            rpos[ndx] = cseq.len() as i32 - 1;
        } else {
            let mut v = pda.pop().unwrap() as usize;
            let ndx = cm.ndidx[v];
            let (mut lchar, mut rchar, mut lstruc, mut rstruc) = (0u8, 0u8, 0u8, 0u8);
            let faces = |ndx: usize, hairpin: u8| -> u8 {
                if outface[ndx] == 0 {
                    b':'
                } else if inface[ndx] == 0 && outface[ndx] == 1 {
                    hairpin
                } else if inface[ndx] == 1 && outface[ndx] == 1 {
                    b'-'
                } else {
                    b','
                }
            };
            match cm.stid[v] {
                sid::MATP_MP => {
                    let x = argmax(&c.esc[v][..16]);
                    lchar = sym[x / 4];
                    rchar = sym[x % 4];
                    if c.esc[v][x] < 3.0 {
                        lchar = lchar.to_ascii_lowercase();
                        rchar = rchar.to_ascii_lowercase();
                    }
                    (lstruc, rstruc) = match multiorder[ndx] {
                        0 => (b'<', b'>'),
                        1 => (b'(', b')'),
                        2 => (b'[', b']'),
                        _ => (b'{', b'}'),
                    };
                }
                sid::MATL_ML => {
                    let x = argmax(&c.esc[v][..4]);
                    lchar = sym[x];
                    if c.esc[v][x] < 1.0 {
                        lchar = lchar.to_ascii_lowercase();
                    }
                    lstruc = faces(ndx, b'_');
                    rstruc = b' ';
                }
                sid::MATR_MR => {
                    let x = argmax(&c.esc[v][..4]);
                    rchar = sym[x];
                    if c.esc[v][x] < 1.0 {
                        rchar = rchar.to_ascii_lowercase();
                    }
                    rstruc = faces(ndx, b'?');
                    lstruc = b' ';
                }
                _ => {}
            }
            lpos[ndx] = cseq.len() as i32;
            if lchar != 0 {
                cseq.push(lchar);
                cstr.push(lstruc);
            }
            if rchar != 0 {
                pda.push(ndx as i64);
                pda.push(if lchar != 0 {
                    cseq.len() as i64 - 1
                } else {
                    -1
                });
                pda.push(rstruc as i64);
                pda.push(rchar as i64);
                pda.push(PDA_RESIDUE);
            } else {
                pda.push(ndx as i64);
                pda.push(PDA_MARKER);
            }
            if cm.sttype[v] == st::B {
                pda.push(cm.cnum[v] as i64);
                pda.push(PDA_STATE);
                pda.push(cm.cfirst[v] as i64);
                pda.push(PDA_STATE);
            } else if cm.sttype[v] != st::E {
                v = cm.nodemap[cm.ndidx[(cm.cfirst[v] + cm.cnum[v] - 1) as usize]];
                pda.push(v as i64);
                pda.push(PDA_STATE);
            }
        }
    }
    Consensus {
        cseq,
        cstr,
        lpos,
        rpos,
    }
}

/// What a model needs for alignment displays, computed once per model.
// public for cm::search, cm::cmscan and cm::hmmonly, not API
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct ModelDisplay {
    pub emap: EmitMap,
    pub cons: Consensus,
    /// Consensus residues by consensus position (`cm->consensus`, 1-based), if `CONS yes`.
    pub consensus: Option<Vec<u8>>,
    /// Reference annotation by consensus position (`cm->rf`, 1-based), if `RF yes`.
    pub rf: Option<Vec<u8>>,
}

impl ModelDisplay {
    pub fn new(c: &Configured) -> ModelDisplay {
        let cm = &c.cm;
        let emap = emit_map(c);
        let cons = consensus(c);
        let place = |ann: &[(u8, u8)]| {
            let mut out = vec![b' '; cm.clen + 2];
            for ndx in 0..cm.nodes {
                let t = cm.ndtype[ndx];
                if t == nd::MATP || t == nd::MATL {
                    out[emap.lpos[ndx] as usize] = ann[ndx].0;
                }
                if t == nd::MATP || t == nd::MATR {
                    out[emap.rpos[ndx] as usize] = ann[ndx].1;
                }
            }
            out
        };
        let consensus = cm.has_cons.then(|| place(&cm.node_cons));
        let rf = cm.has_rf.then(|| place(&cm.node_rf));
        ModelDisplay {
            emap,
            cons,
            consensus,
            rf,
        }
    }
}

/// Model coordinates of a parse tree (`ParsetreeToCMBounds()` for the standard pass):
/// `(cfrom_span, cto_span, cfrom_emit, cto_emit)`, the span of the node the tree is rooted at
/// and the first and last consensus positions its states account for.
// public for the search engine, not API
#[doc(hidden)]
pub fn tr_bounds(c: &Configured, md: &ModelDisplay, tr: &Parsetree) -> (i32, i32, i32, i32) {
    cm_bounds(c, md, tr, TrInfo::STD)
}

/// How a hit was found, which its display depends on: the pipeline pass (`tr->pass_idx`)
/// and whether the alignment includes the first (`have_i0`) and the final (`have_j0`)
/// residue of the sequence that pass searched.
// public for the search engine, not API
#[doc(hidden)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TrInfo {
    pub pass: usize,
    pub have_i0: bool,
    pub have_j0: bool,
}

impl TrInfo {
    /// The standard pass (untruncated hits).
    pub const STD: TrInfo = TrInfo {
        pass: pass::STD_ANY,
        have_i0: false,
        have_j0: false,
    };
}

/// `ModeEmitsLeft()`, `ModeEmitsRight()`.
fn mode_emits_left(mode: u8) -> bool {
    mode == trmode::J || mode == trmode::L
}
fn mode_emits_right(mode: u8) -> bool {
    mode == trmode::J || mode == trmode::R
}

// public for the search engine, not API
#[doc(hidden)]
/// `ParsetreeToCMBounds(cm, tr, have_i0, have_j0, ...)`: `(cfrom_span, cto_span, cfrom_emit,
/// cto_emit)`. The emitted span counts each state only on the sides its truncation mode
/// emits. For a truncated alignment the span is a guess at the full hit's: for a hit
/// truncated 5' in pass 2, the subtree of the first node going up (by index) from the root
/// whose span ends elsewhere; for 3' in pass 3, likewise for the start; the whole model for
/// pass 4 with both ends of the sequence in the alignment, and for pass 5.
pub fn cm_bounds(
    c: &Configured,
    md: &ModelDisplay,
    tr: &Parsetree,
    tri: TrInfo,
) -> (i32, i32, i32, i32) {
    let cm = &c.cm;
    let m = cm.m as i32;
    let (mut cfrom, mut cto) = (cm.clen as i32 + 1, 0i32);
    let span = |ndx: usize| {
        let t = cm.ndtype[ndx];
        let l = if t == nd::MATP || t == nd::MATL {
            md.emap.lpos[ndx]
        } else {
            md.emap.lpos[ndx] + 1
        };
        let r = if t == nd::MATP || t == nd::MATR {
            md.emap.rpos[ndx]
        } else {
            md.emap.rpos[ndx] - 1
        };
        (l, r)
    };
    for ti in 0..tr.n() {
        let v = tr.state[ti];
        let (is_left, is_right, insert_sd, lpos, rpos);
        // an EL counts on both sides, whatever the mode
        let (emits_left, emits_right);
        if v != m {
            let v = v as usize;
            let ndx = cm.ndidx[v];
            (lpos, rpos) = span(ndx);
            emits_left = mode_emits_left(tr.mode[ti]);
            emits_right = mode_emits_right(tr.mode[ti]);
            let t = cm.sttype[v];
            let nt = cm.ndtype[ndx];
            (is_left, is_right, insert_sd) = if t == st::IL {
                (true, false, 1)
            } else if t == st::IR {
                (false, true, 1)
            } else if nt == nd::MATP {
                (true, true, 0)
            } else if nt == nd::MATL {
                (true, false, 0)
            } else if nt == nd::MATR {
                (false, true, 0)
            } else {
                (false, false, 0)
            };
        } else {
            // EL: the node it replaced
            let ndx = 1 + cm.ndidx[tr.state[ti - 1] as usize];
            (lpos, rpos) = span(ndx);
            (is_left, is_right, insert_sd) = (true, true, 0);
            (emits_left, emits_right) = (true, true);
        }
        if is_left && emits_left {
            cfrom = cfrom.min(lpos + insert_sd);
            cto = cto.max(lpos);
        }
        if is_right && emits_right {
            cfrom = cfrom.min(rpos + insert_sd);
            cto = cto.max(rpos);
        }
    }
    let mut ndx = cm.ndidx[tr.state[1] as usize];
    let (mut sfrom, mut sto) = span(ndx);
    if tri.pass == pass::P5_ONLY_FORCE && tri.have_i0 {
        // the highest node whose subtree ends elsewhere: where the full hit is guessed to
        // be rooted
        let mut rpos = sto;
        while rpos == sto && ndx > 0 {
            ndx -= 1;
            rpos = span(ndx).1;
        }
        sfrom = span(ndx).0;
    }
    if tri.pass == pass::P3_ONLY_FORCE && tri.have_j0 {
        let mut lpos = sfrom;
        while lpos == sfrom && ndx > 0 {
            ndx -= 1;
            lpos = span(ndx).0;
        }
        sto = span(ndx).1;
    }
    if (tri.pass == pass::P5_AND_3P_FORCE && tri.have_i0 && tri.have_j0)
        || tri.pass == pass::P5_AND_3P_ANY
    {
        // a guess: the full model
        (sfrom, sto) = (1, cm.clen as i32);
    }
    (sfrom, sto, cfrom, cto)
}

/// `bp_is_canonical()`.
fn bp_is_canonical(l: u8, r: u8) -> bool {
    matches!(
        (l.to_ascii_uppercase(), r.to_ascii_uppercase()),
        (b'A', b'U' | b'T')
            | (b'C', b'G')
            | (b'G', b'C' | b'U' | b'T')
            | (b'U', b'A' | b'G')
            | (b'T', b'A' | b'G')
    )
}

/// A hit's alignment display (`CM_ALIDISPLAY`): the lines of the report's alignment block,
/// all the same length, and the hit's coordinates and scores.
///
/// Every reported hit of a search has one, in
/// [`CmResult::ali`](crate::cm::search::CmResult::ali). [`print_alidisplay`] writes it.
///
/// # Examples
///
/// ```
/// use mmhm::Alphabet;
/// use mmhm::cm::search::{SearchOpts, cmsearch};
/// use mmhm::cm::{config::configure, read_cms};
/// use mmhm::seqfile::read_fasta;
///
/// # fn main() -> mmhm::Result<()> {
/// # let (cm_path, fa_path) = ("tests/data/cm/tRNA5.c.cm", "tests/data/cm/targets.fa");
/// let cm = read_cms(cm_path)?.remove(0);
/// let opts = SearchOpts::default();
/// let c = configure(&cm, opts.mode, Some((1e-7, 1e-15)))?;
/// let seqs = read_fasta(fa_path, Alphabet::Rna)?;
/// let res = cmsearch(&cm, &c, &seqs, &opts)?;
/// let best = res.order[0];
/// let ad = res.ali[best].as_ref().expect("reported hits have an alignment");
/// assert_eq!((ad.sqname.as_str(), ad.sqfrom, ad.sqto), ("trna_flank", 301, 373));
/// assert_eq!((ad.cfrom_emit, ad.cto_emit, ad.trunc_str()), (1, 72, "no"));
/// assert_eq!(ad.aseq.len(), ad.model.len());
/// # Ok(())
/// # }
/// ```
#[derive(Clone, Debug)]
pub struct AliDisplay {
    /// The model's reference annotation (`RF`) over the alignment, if the model has one.
    pub rfline: Option<Vec<u8>>,
    /// The NC line: `v` under each base pair whose residues are not canonical (Watson-Crick or
    /// G-U) and score negatively, and under a pair state that aligns one residue only; `?`
    /// where a truncation hides the partner; blank elsewhere.
    pub ncline: Vec<u8>,
    /// The consensus structure over the alignment (from [`Consensus::cstr`]), with `.` at
    /// inserts and the truncation and local-end marks.
    pub csline: Vec<u8>,
    /// The model's consensus sequence over the alignment (from [`Consensus::cseq`]), with `.`
    /// at inserts.
    pub model: Vec<u8>,
    /// The match line: the residue where it is the consensus residue (of either case), `:` for
    /// a base pair that scores 0 or more, `+` for a single residue that scores more than 0,
    /// blank otherwise.
    pub mline: Vec<u8>,
    /// The aligned target residues: upper case at consensus positions, lower case in inserts,
    /// `-` for deletions, and the marks of local ends (`*[n]*`) and truncated begins.
    pub aseq: Vec<u8>,
    /// Posterior probability codes of the aligned residues (`0` to `9` and `*`, as HMMER's),
    /// if the alignment has posteriors.
    pub ppline: Option<Vec<u8>>,
    /// Alignment score in bits (CYK, null3-corrected): the report's `cyksc` column.
    pub sc: f32,
    /// Average posterior probability of the aligned residues (0 without posteriors).
    pub avgpp: f32,
    /// The model's name.
    pub cmname: String,
    /// The model's accession, or empty.
    pub cmacc: String,
    /// The target sequence's name.
    pub sqname: String,
    /// The target sequence's accession, or empty (FASTA targets have none).
    pub sqacc: String,
    /// First aligned residue in the target, 1-based; on the bottom strand the larger
    /// coordinate.
    pub sqfrom: i64,
    /// Last aligned residue in the target, 1-based.
    pub sqto: i64,
    /// First consensus position the alignment accounts for (1-based).
    pub cfrom_emit: i32,
    /// Last consensus position the alignment accounts for.
    pub cto_emit: i32,
    /// First consensus position of the predicted whole hit: `cfrom_emit` unless the hit is
    /// truncated at its 5' end.
    pub cfrom_span: i32,
    /// Last consensus position of the predicted whole hit: `cto_emit` unless the hit is
    /// truncated at its 3' end.
    pub cto_span: i32,
    /// Consensus length of the model.
    pub clen: i32,
    /// G+C fraction of the aligned target residues, from 0 to 1.
    pub gc: f32,
    /// An alignment of the filter HMM (`cm_alidisplay_CreateFromP7()`): no NC line, and
    /// "-" for its truncation.
    pub hmmonly: bool,
}

impl AliDisplay {
    /// The hit's truncation as the report and `--tblout` show it
    /// (`cm_alidisplay_TruncString()`): `no`, `5'`, `3'` or `5'&3'` from where the emitted
    /// and spanned consensus positions differ, or `-` for an HMM-only hit.
    pub fn trunc_str(&self) -> &'static str {
        if self.hmmonly {
            return "-";
        }
        let t5 = self.cfrom_emit != self.cfrom_span;
        let t3 = self.cto_emit != self.cto_span;
        match (t5, t3) {
            (true, true) => "5'&3'",
            (true, false) => "5'",
            (false, true) => "3'",
            _ => "no",
        }
    }
}

// public for the search engine, not API
#[doc(hidden)]
/// `cm_alidisplay_Create()` for a standard-pass alignment of the hit residues `hs`
/// (digital, the strand searched) shown at sequence coordinates `sqfrom..sqto`.
#[allow(clippy::too_many_arguments)]
pub fn alidisplay(
    c: &Configured,
    md: &ModelDisplay,
    tr: &Parsetree,
    ppstr: Option<&[u8]>,
    sc: f32,
    avgpp: f32,
    hs: &[u8],
    sqname: &str,
    sqfrom: i64,
    sqto: i64,
) -> AliDisplay {
    alidisplay_tr(
        c,
        md,
        tr,
        ppstr,
        sc,
        avgpp,
        hs,
        sqname,
        sqfrom,
        sqto,
        TrInfo::STD,
    )
}

// public for the search engine, not API
#[doc(hidden)]
/// `cm_alidisplay_Create()` for an alignment found in the pipeline pass that `tri` gives:
/// states show only the halves their truncation mode emits, and a truncated begin is shown
/// as `<[n]*` before the alignment (5' truncation) or `*[n]>` after it (3'), `n` the
/// consensus positions [`cm_bounds`] guesses are missing.
#[allow(clippy::too_many_arguments)]
pub fn alidisplay_tr(
    c: &Configured,
    md: &ModelDisplay,
    tr: &Parsetree,
    ppstr: Option<&[u8]>,
    sc: f32,
    avgpp: f32,
    hs: &[u8],
    sqname: &str,
    sqfrom: i64,
    sqto: i64,
    tri: TrInfo,
) -> AliDisplay {
    let cm = &c.cm;
    let m = cm.m as i32;
    let sym = ABC.symbols();
    let digits = |mut n: i32| {
        let mut w = 0;
        loop {
            w += 1;
            n /= 10;
            if n == 0 {
                break w;
            }
        }
    };
    // length of the display
    let mut len = 0usize;
    for ti in 0..tr.n() {
        let v = tr.state[ti];
        if v == m {
            let ndx = 1 + cm.ndidx[tr.state[ti - 1] as usize];
            let qinset = md.cons.rpos[ndx] - md.cons.lpos[ndx] + 1;
            let tinset = tr.emitr[ti] - tr.emitl[ti] + 1;
            len += 4 + digits(qinset.max(tinset));
            continue;
        }
        let v = v as usize;
        let ndx = cm.ndidx[v];
        let t = cm.sttype[v];
        let nt = cm.ndtype[ndx];
        let (l, r) = if t == st::IL {
            (true, false)
        } else if t == st::IR {
            (false, true)
        } else {
            (
                nt == nd::MATP || nt == nd::MATL,
                nt == nd::MATP || nt == nd::MATR,
            )
        };
        let mode = tr.mode[ti];
        len += (l && mode_emits_left(mode)) as usize + (r && mode_emits_right(mode)) as usize;
    }
    let (cfrom_span, cto_span, cfrom_emit, cto_emit) = cm_bounds(c, md, tr, tri);
    // truncated begins, shown as local ends are: '<[n]*' (5') and '*[n]>' (3')
    let (mut ntrunc_r, mut wtrunc_r, mut ntrunc_l, mut wtrunc_l) = (0, 0, 0, 0);
    if cfrom_span != cfrom_emit {
        ntrunc_r = cfrom_emit - cfrom_span;
        wtrunc_r = digits(ntrunc_r) + 4;
        len += wtrunc_r;
    }
    if cto_span != cto_emit {
        ntrunc_l = cto_span - cto_emit;
        wtrunc_l = digits(ntrunc_l) + 4;
        len += wtrunc_l;
    }
    let mut ad = AliDisplay {
        rfline: md.rf.as_ref().map(|_| vec![b' '; len]),
        ncline: vec![b' '; len],
        csline: vec![b' '; len],
        model: vec![b' '; len],
        mline: vec![b' '; len],
        aseq: vec![b' '; len],
        ppline: ppstr.map(|_| vec![b' '; len]),
        sc,
        avgpp,
        cmname: cm.name.clone(),
        cmacc: cm.acc.clone().unwrap_or_default(),
        sqname: sqname.to_string(),
        sqacc: String::new(),
        sqfrom,
        sqto,
        cfrom_emit,
        cto_emit,
        cfrom_span,
        cto_span,
        clen: cm.clen as i32,
        gc: 0.0,
        hmmonly: false,
    };
    // residue at 1-based hit position x; positions just outside the hit (a delete state's
    // empty span) read as gaps, as Infernal's sentinels do
    let res = |x: i32| {
        if x >= 1 {
            hs.get((x - 1) as usize).copied().unwrap_or(ABC.gap())
        } else {
            ABC.gap()
        }
    };
    // traverse the tree with a pushdown automaton: states, and right halves held back
    enum Item {
        State(usize),
        Residue {
            rf: u8,
            nc: u8,
            cs: u8,
            cons: u8,
            mid: u8,
            seq: u8,
            pp: u8,
        },
    }
    let mut pos = 0usize;
    if ntrunc_r > 0 {
        let w = wtrunc_r - 4;
        ad.csline[pos..pos + wtrunc_r].fill(b'~');
        let mstr = format!("<[{ntrunc_r:>w$}]*");
        let sstr = format!("<[{:>w$}]*", "0");
        ad.model[pos..pos + wtrunc_r].copy_from_slice(mstr.as_bytes());
        ad.aseq[pos..pos + wtrunc_r].copy_from_slice(sstr.as_bytes());
        if let Some(l) = ad.ppline.as_mut() {
            l[pos..pos + wtrunc_r].fill(b'.');
        }
        pos += wtrunc_r;
    }
    let mut pda = vec![Item::State(0)];
    while let Some(item) = pda.pop() {
        let ti = match item {
            Item::Residue {
                rf,
                nc,
                cs,
                cons,
                mid,
                seq,
                pp,
            } => {
                if let Some(l) = ad.rfline.as_mut() {
                    l[pos] = rf;
                }
                ad.ncline[pos] = nc;
                ad.csline[pos] = cs;
                ad.model[pos] = cons;
                ad.mline[pos] = mid;
                ad.aseq[pos] = seq;
                if let Some(l) = ad.ppline.as_mut() {
                    l[pos] = pp;
                }
                pos += 1;
                continue;
            }
            Item::State(ti) => ti,
        };
        let v = tr.state[ti];
        if v == m {
            let ndx = 1 + cm.ndidx[tr.state[ti - 1] as usize];
            let qinset = md.cons.rpos[ndx] - md.cons.lpos[ndx] + 1;
            let tinset = tr.emitr[ti] - tr.emitl[ti] + 1;
            let numwidth = digits(qinset.max(tinset));
            ad.csline[pos..pos + numwidth + 4].fill(b'~');
            let mstr = format!("*[{qinset:>numwidth$}]*");
            let sstr = format!("*[{tinset:>numwidth$}]*");
            ad.model[pos..pos + numwidth + 4].copy_from_slice(mstr.as_bytes());
            ad.aseq[pos..pos + numwidth + 4].copy_from_slice(sstr.as_bytes());
            if let Some(l) = ad.rfline.as_mut() {
                l[pos..pos + numwidth + 4].fill(b'~');
            }
            if let (Some(l), Some(pp)) = (ad.ppline.as_mut(), ppstr) {
                l[pos] = b'.';
                l[pos + 1] = b'.';
                for x in 0..numwidth - 1 {
                    l[pos + 2 + x] = b'.';
                }
                l[pos + numwidth + 1] = if tr.emitl[ti] <= tr.emitr[ti] {
                    el_pp_code(&pp[(tr.emitl[ti] - 1) as usize..tr.emitr[ti] as usize])
                } else {
                    b'.'
                };
                l[pos + numwidth + 2] = b'.';
                l[pos + numwidth + 3] = b'.';
            }
            pos += 4 + numwidth;
            continue;
        }
        let v = v as usize;
        let ndx = cm.ndidx[v];
        let lc = md.cons.lpos[ndx];
        let rc = md.cons.rpos[ndx];
        let symi = res(tr.emitl[ti]);
        let symj = res(tr.emitr[ti]);
        let t = cm.sttype[v];
        let nt = cm.ndtype[ndx];
        let mode = tr.mode[ti];
        let (eleft, eright) = (mode_emits_left(mode), mode_emits_right(mode));
        let (mut lrf, mut rrf, mut lstr, mut rstr, mut lcons, mut rcons) =
            (0u8, 0u8, 0u8, 0u8, 0u8, 0u8);
        let (mut lseq, mut rseq) = (0u8, 0u8);
        let (mut lpost, mut rpost) = (b'.', b'.');
        let (mut do_left, mut do_right) = (false, false);
        let cons_at = |p: i32| match &md.consensus {
            Some(cs) => cs[(p + 1) as usize],
            None => md.cons.cseq[p as usize],
        };
        let rf_at = |p: i32| md.rf.as_ref().map_or(0, |r| r[(p + 1) as usize]);
        if t == st::IL {
            // (an IL in mode R, of a MATP node, shows nothing)
            if eleft {
                do_left = true;
                lrf = b'.';
                lstr = b'.';
                lcons = b'.';
                lseq = sym[symi as usize].to_ascii_lowercase();
                if let Some(pp) = ppstr {
                    lpost = pp[(tr.emitl[ti] - 1) as usize];
                }
            }
        } else if t == st::IR {
            if eright {
                do_right = true;
                rrf = b'.';
                rstr = b'.';
                rcons = b'.';
                rseq = sym[symj as usize].to_ascii_lowercase();
                if let Some(pp) = ppstr {
                    rpost = pp[(tr.emitr[ti] - 1) as usize];
                }
            }
        } else {
            if (nt == nd::MATP || nt == nd::MATL) && eleft {
                do_left = true;
                lrf = rf_at(lc);
                lstr = md.cons.cstr[lc as usize];
                lcons = cons_at(lc);
                if t == st::MP || t == st::ML {
                    lseq = sym[symi as usize];
                    if let Some(pp) = ppstr {
                        lpost = pp[(tr.emitl[ti] - 1) as usize];
                    }
                } else {
                    lseq = b'-';
                }
            }
            if (nt == nd::MATP || nt == nd::MATR) && eright {
                do_right = true;
                rrf = rf_at(rc);
                rstr = md.cons.cstr[rc as usize];
                rcons = cons_at(rc);
                if t == st::MP || t == st::MR {
                    rseq = sym[symj as usize];
                    if let Some(pp) = ppstr {
                        rpost = pp[(tr.emitr[ti] - 1) as usize];
                    }
                } else {
                    rseq = b'-';
                }
            }
        }
        let (mut lmid, mut rmid, mut lnnc, mut rnnc) = (b' ', b' ', b' ', b' ');
        if t == st::MP {
            if mode == trmode::L {
                if lseq == lcons.to_ascii_uppercase() {
                    lmid = lseq;
                }
                lnnc = b'?';
            } else if mode == trmode::R {
                if rseq == rcons.to_ascii_uppercase() {
                    rmid = rseq;
                }
                rnnc = b'?';
            } else if mode == trmode::J {
                let tmpsc = degenerate_pair(&c.esc[v], symi, symj);
                if lseq == lcons.to_ascii_uppercase() && rseq == rcons.to_ascii_uppercase() {
                    lmid = lseq;
                    rmid = rseq;
                } else if tmpsc >= 0.0 {
                    lmid = b':';
                    rmid = b':';
                }
                if tmpsc < 0.0 && !bp_is_canonical(lseq, rseq) {
                    lnnc = b'v';
                    rnnc = b'v';
                }
            }
        } else if (t == st::ML || t == st::IL) && eleft {
            if lseq == lcons.to_ascii_uppercase() {
                lmid = lseq;
            } else if favg(symi, &c.esc[v][..4]) > 0.0 {
                lmid = b'+';
            }
        } else if (t == st::MR || t == st::IR) && eright {
            if rseq == rcons.to_ascii_uppercase() {
                rmid = rseq;
            } else if favg(symj, &c.esc[v][..4]) > 0.0 {
                rmid = b'+';
            }
        }
        if (cm.stid[v] == sid::MATP_ML || cm.stid[v] == sid::MATP_MR) && mode == trmode::J {
            lnnc = b'v';
            rnnc = b'v';
        }
        if cm.stid[v] == sid::MATP_ML && mode == trmode::L {
            // the right half is truncated away: canonical or not is unknown
            lnnc = b'?';
        }
        if cm.stid[v] == sid::MATP_MR && mode == trmode::R {
            rnnc = b'?';
        }
        if do_left {
            if let Some(l) = ad.rfline.as_mut() {
                l[pos] = lrf;
            }
            ad.ncline[pos] = lnnc;
            ad.csline[pos] = lstr;
            ad.model[pos] = lcons;
            ad.mline[pos] = lmid;
            ad.aseq[pos] = lseq;
            if let Some(l) = ad.ppline.as_mut() {
                l[pos] = lpost;
            }
            pos += 1;
        }
        if do_right {
            pda.push(Item::Residue {
                rf: rrf,
                nc: rnnc,
                cs: rstr,
                cons: rcons,
                mid: rmid,
                seq: rseq,
                pp: rpost,
            });
        }
        if tr.nxtr[ti] != -1 {
            pda.push(Item::State(tr.nxtr[ti] as usize));
        }
        if tr.nxtl[ti] != -1 {
            pda.push(Item::State(tr.nxtl[ti] as usize));
        }
    }
    if ntrunc_l > 0 {
        let w = wtrunc_l - 4;
        ad.csline[pos..pos + wtrunc_l].fill(b'~');
        let mstr = format!("*[{ntrunc_l:>w$}]>");
        let sstr = format!("*[{:>w$}]>", "0");
        ad.model[pos..pos + wtrunc_l].copy_from_slice(mstr.as_bytes());
        ad.aseq[pos..pos + wtrunc_l].copy_from_slice(sstr.as_bytes());
        if let Some(l) = ad.ppline.as_mut() {
            l[pos..pos + wtrunc_l].fill(b'.');
        }
        pos += wtrunc_l;
    }
    // (a guessed span inside the emitted one leaves its width blank at the end, as in C)
    debug_assert!(pos == len || ntrunc_r < 0 || ntrunc_l < 0);
    let mut act = [0.0f32; 4];
    for x in tr.emitl[0]..=tr.emitr[0] {
        let ct = fcount(res(x));
        for k in 0..4 {
            act[k] += ct[k];
        }
    }
    ad.gc = (act[1] + act[2]) / (tr.emitr[0] - tr.emitl[0] + 1) as f32;
    ad
}

/// `DegeneratePairScore()`.
fn degenerate_pair(esc: &[f32; 16], a: u8, b: u8) -> f32 {
    if a < 4 && b < 4 {
        return esc[a as usize * 4 + b as usize];
    }
    if a == ABC.gap() || b == ABC.gap() || a == ABC.missing() || b == ABC.missing() {
        return super::IMPOSSIBLE;
    }
    let l = fcount(a);
    let r = fcount(b);
    let mut sc = 0.0f32;
    for x in 0..4 {
        for y in 0..4 {
            sc += esc[x * 4 + y] * l[x] * r[y];
        }
    }
    sc
}

/// The PP code of a local end's residues (`cm_alidisplay_Create()`): the average of their
/// codes' average posteriors, a float, then `ppavg + 0.05` in double, as C promotes it (in
/// float, an average of 0.95 would round up to '*').
fn el_pp_code(pp: &[u8]) -> u8 {
    let mut ppavg = 0.0f32;
    for &c in pp {
        ppavg += post_code_to_avg_pp(c);
    }
    ppavg /= pp.len() as i32 as f32;
    let p = ppavg as f64 + 0.05;
    if p >= 1.0 {
        b'*'
    } else {
        (p * 10.0) as u8 + b'0'
    }
}

/// `post_code_to_avg_pp()`.
fn post_code_to_avg_pp(c: u8) -> f32 {
    match c {
        b'*' => 0.975,
        b'9' => 0.9,
        b'8' => 0.8,
        b'7' => 0.7,
        b'6' => 0.6,
        b'5' => 0.5,
        b'4' => 0.4,
        b'3' => 0.3,
        b'2' => 0.2,
        b'1' => 0.1,
        b'0' => 0.025,
        _ => 0.0,
    }
}

fn int_width(mut n: i64) -> usize {
    let mut w = usize::from(n < 0);
    while n != 0 {
        n /= 10;
        w += 1;
    }
    w
}

/// Appends a hit's alignment block as the report shows it (`cm_alidisplay_Print(fp, ad,
/// min_aliwidth, linewidth, show_accessions)`): the NC (not for HMM-only hits), CS, model,
/// match, sequence and PP lines, wrapped into blocks separated by blank lines.
///
/// `linewidth` is the width of output lines (0: no wrapping) and `min_aliwidth` the fewest
/// alignment columns per block whatever the width (the report uses 40). `show_acc` shows
/// the accessions instead of the names where there are any.
///
/// # Panics
///
/// If one of the display's lines is shorter than [`AliDisplay::aseq`], or a truncation or
/// local-end mark in it is malformed; displays that a search returns are well formed.
pub fn print_alidisplay(
    out: &mut String,
    ad: &AliDisplay,
    min_aliwidth: usize,
    linewidth: usize,
    show_acc: bool,
) {
    let cmname = if show_acc && !ad.cmacc.is_empty() {
        &ad.cmacc
    } else {
        &ad.cmname
    };
    let sqname = if show_acc && !ad.sqacc.is_empty() {
        &ad.sqacc
    } else {
        &ad.sqname
    };
    let n = ad.aseq.len();
    let namewidth = cmname.len().max(sqname.len());
    let coordwidth = int_width(ad.cfrom_span as i64)
        .max(int_width(ad.cto_span as i64))
        .max(int_width(ad.sqfrom).max(int_width(ad.sqto)));
    let mut aliwidth = if linewidth > 0 {
        (linewidth as i64 - namewidth as i64 - 2 * coordwidth as i64 - 5).max(0) as usize
    } else {
        n
    };
    if aliwidth < n && aliwidth < min_aliwidth {
        aliwidth = min_aliwidth;
    }
    let mut i1 = ad.sqfrom;
    let mut k1 = ad.cfrom_emit as i64;
    let mut pos = 0usize;
    let s = |v: &[u8]| String::from_utf8_lossy(v).into_owned();
    while pos < n {
        if pos > 0 {
            out.push('\n');
        }
        let (mut ni, mut nk) = (0i64, 0i64);
        let mut cur_aliwidth = aliwidth;
        let mut z = pos;
        while z < pos + cur_aliwidth && z < n {
            if (ad.aseq[z] == b'*' && ad.model[z] == b'*')
                || (ad.aseq[z] == b'<' && ad.model[z] == b'<')
            {
                let trunc_at_start = ad.aseq[z] == b'<' && ad.model[z] == b'<';
                let (mut nk_add, mut ni_add) = (0i64, 0i64);
                let mut zp = z + 2;
                while ad.model[zp] == b' ' {
                    zp += 1;
                }
                while ad.model[zp] != b']' {
                    nk_add = nk_add * 10 + (ad.model[zp] - b'0') as i64;
                    zp += 1;
                }
                zp = z + 2;
                while ad.aseq[zp] == b' ' {
                    zp += 1;
                }
                while ad.aseq[zp] != b']' {
                    ni_add = ni_add * 10 + (ad.aseq[zp] - b'0') as i64;
                    zp += 1;
                }
                if zp + 1 >= pos + aliwidth {
                    cur_aliwidth = z - pos;
                } else {
                    nk += nk_add;
                    ni += ni_add;
                    if trunc_at_start {
                        k1 -= nk_add;
                    }
                    z = zp + 1;
                }
            } else {
                if ad.model[z] != b'.' {
                    nk += 1;
                }
                if ad.aseq[z] != b'-' {
                    ni += 1;
                }
            }
            z += 1;
        }
        let end = (pos + cur_aliwidth).min(n);
        let pad = aliwidth - cur_aliwidth;
        let k2 = k1 + nk - 1;
        let i2 = if ad.sqfrom < ad.sqto {
            i1 + ni - 1
        } else {
            i1 - ni + 1
        };
        let w0 = namewidth + coordwidth + 1;
        let blk = |v: &[u8]| s(&v[pos..end]);
        if !ad.hmmonly {
            let _ = writeln!(out, "  {:>w0$} {} {:pad$}NC", "", blk(&ad.ncline), "");
        }
        let _ = writeln!(out, "  {:>w0$} {} {:pad$}CS", "", blk(&ad.csline), "");
        let _ = writeln!(
            out,
            "  {:>namewidth$} {:>coordwidth$} {} {:pad$}{:<coordwidth$}",
            cmname,
            k1,
            blk(&ad.model),
            "",
            k2
        );
        let _ = writeln!(out, "  {:>w0$} {}", " ", blk(&ad.mline));
        if ni > 0 {
            let _ = writeln!(
                out,
                "  {:>namewidth$} {:>coordwidth$} {} {:pad$}{:<coordwidth$}",
                sqname,
                i1,
                blk(&ad.aseq),
                "",
                i2
            );
        } else {
            let _ = writeln!(
                out,
                "  {:>namewidth$} {:>coordwidth$} {} {:pad$}{:>coordwidth$}",
                sqname,
                "-",
                blk(&ad.aseq),
                "",
                "-"
            );
        }
        if let Some(l) = &ad.ppline {
            let _ = writeln!(out, "  {:>w0$} {} {:pad$}PP", "", blk(l), "");
        }
        if let Some(l) = &ad.rfline {
            let _ = writeln!(out, "  {:>w0$} {} {:pad$}RF", "", blk(l), "");
        }
        k1 += nk;
        if ad.sqfrom < ad.sqto {
            i1 += ni;
        } else {
            i1 -= ni;
        }
        pos += cur_aliwidth;
    }
}

#[cfg(test)]
mod tests {
    use super::el_pp_code;

    /// A local end's PP code adds 0.05 in double, as C promotes it: "9**" averages 0.95f,
    /// which stays just under 1.0 that way, so '9' (in float it would be '*'). Found by the
    /// farm differential (TRNAinf-euk, `--rfam`, a 3-residue local end).
    #[test]
    fn el_pp_code_adds_in_double() {
        assert_eq!(el_pp_code(b"9**"), b'9');
        assert_eq!(el_pp_code(b"***"), b'*');
        assert_eq!(el_pp_code(b"5"), b'5');
        assert_eq!(el_pp_code(b"0"), b'0');
    }
}
