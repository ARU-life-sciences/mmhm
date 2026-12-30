//! cmscan's side of Infernal 1.1.5: one query sequence's hits to every model of a database put
//! together as `serial_master()` in `cmscan.c` does after the pipeline, and written as it writes
//! them: the text report (`cm_tophits_Targets()`, `cm_tophits_HitAlignments()`,
//! `cm_pli_Statistics()` in scan mode) and `--tblout` in formats 1, 2 and 3
//! (`cm_tophits_TabularTargets1()`, `...2()`, `...3()`, `cm_tophits_TabularTail()`).
//!
//! The pipeline itself is cmsearch's ([`super::search::cmsearch`]): run on one query with one
//! model, and the search space `Z` cmscan uses (the number of models times the query's
//! length, once per strand searched), it finds the hits cmscan finds with that model, with the
//! same E-values, duplicates removed in the same way and the same reporting and inclusion
//! flags. What is cmscan's own is the order of the hits (each model's on the top strand, model
//! by model, then each model's on the bottom strand), which decides ties when they are
//! sorted, and the marking of hits that overlap a better hit to another model.

use std::collections::HashMap;
use std::fmt::Write as _;

use super::display::{AliDisplay, print_alidisplay};
use super::p7filter::{Counts, Thresholds};
use super::report::{HmmOnlyStats, Layout, hmmonly_statistics};
use super::search::{CmHit, CmResult};
use super::trunc::pass::{HMM_ONLY_ANY, STD_ANY};
use crate::cfmt::{f, g};

const DASHES: &str = "# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -";

/// A model of the database, as the report and tables show it.
#[derive(Clone, Debug)]
pub struct Target {
    /// The model's name (`NAME`).
    pub name: String,
    /// The model's accession (`ACC`), if it has one.
    pub acc: Option<String>,
    /// The model's description (`DESC`), if it has one.
    pub desc: Option<String>,
    /// The model's consensus length (`CLEN`).
    pub clen: usize,
    /// Its clan (`clan_idx`), from `--clanin`.
    pub clan: Option<usize>,
}

impl Target {
    /// The name the report shows: with `--acc`, the accession if there is one.
    fn shown(&self, show_acc: bool) -> &str {
        match &self.acc {
            Some(a) if show_acc && !a.is_empty() => a,
            _ => &self.name,
        }
    }
}

/// One hit of the query to one model (`CM_HIT` in scan mode); its index in
/// [`QueryHits::hits`] is its `hit_idx`.
#[derive(Clone, Debug)]
pub struct ScanHit {
    /// The model (`cm_idx`).
    pub model: usize,
    /// The hit as the model's search found it: coordinates on the query, scores, E-value and
    /// flags.
    pub hit: CmHit,
    /// The alignment display, for every reported hit.
    pub ali: Option<AliDisplay>,
    /// Overlaps a better hit to another model (`CM_HIT_IS_MARKED_OVERLAP`).
    pub marked: bool,
    /// The best hit it overlaps (`any_oidx`), by index into [`QueryHits::hits`].
    pub any: Option<usize>,
    /// The best of the hits it overlaps that overlaps no better hit itself (`win_oidx`), by
    /// index into [`QueryHits::hits`].
    pub win: Option<usize>,
}

/// One query's hits after cmscan's post-processing.
pub struct QueryHits {
    /// Every hit in Infernal's order of discovery (`th->unsrt`), duplicates included.
    pub hits: Vec<ScanHit>,
    /// Indexes into `hits`, sorted by E-value (`th->hit` after `cm_tophits_SortByEvalue()`).
    pub order: Vec<usize>,
    /// Hits reported (duplicates removed).
    pub nreported: usize,
    /// Hits included (duplicates removed).
    pub nincluded: usize,
    /// The query's length (`srcL`).
    pub qlen: i64,
}

/// What the statistics summary adds up over the models (`CM_PLI_ACCT` of the summed pass, for
/// the models searched with their CM, and of the HMM-only pass, for those searched with their
/// filter HMM alone).
#[derive(Clone, Debug)]
pub struct Totals {
    /// Models searched with their CM.
    pub nmodels: usize,
    /// Consensus positions of those models.
    pub nnodes: usize,
    /// Residues searched, summed over the models: the query once per strand per model, and
    /// the residues searched again for truncated hits.
    pub nres: u64,
    /// The residues searched again for truncated hits (the passes after the first).
    pub nres_researched: u64,
    /// Truncated hits were looked for (`do_trunc_ends`, `do_trunc_any`).
    pub trunc: bool,
    /// The thresholds of the CM pipeline (the first model's search's).
    pub th: Thresholds,
    /// Windows and residues that passed each HMM filter stage, summed over the models
    /// searched with their CM.
    pub counts: Counts,
    /// Envelopes that passed the CYK filter, summed over those models.
    pub past_cyk: u64,
    /// Residues in the envelopes that passed the CYK filter.
    pub past_cyk_res: u64,
    /// The models were searched in glocal mode (`-g`).
    pub glocal: bool,
    /// Hits reported or included, and the residues in them; and those of them found by the
    /// truncated passes.
    pub n_output: u64,
    /// Residues in the hits reported or included.
    pub pos_output: u64,
    /// Hits reported or included that the passes of truncated hits found.
    pub n_output_trunc: u64,
    /// Residues in those truncated hits.
    pub pos_output_trunc: u64,
    /// Models searched with their filter HMM alone (`nmodels_hmmonly`).
    pub hmm_nmodels: usize,
    /// Consensus positions of those models (`nnodes_hmmonly`).
    pub hmm_nnodes: usize,
    /// Residues searched by those models, both strands.
    pub hmm_nres: u64,
    /// Windows and residues that passed each stage of the HMM-only pipeline
    /// (`acct[PLI_PASS_HMM_ONLY_ANY]`).
    pub hmm_counts: Counts,
    /// Hits reported or included from those models.
    pub hmm_n_output: u64,
    /// Residues in those hits.
    pub hmm_pos_output: u64,
    /// `--hmmonly` was given (every model searched with its filter HMM alone).
    pub hmm_always: bool,
}

/// Puts one query's searches together, `results[m]` being model `m`'s (each with the query as
/// its only target): the hits in cmscan's order of discovery, overlaps between models marked
/// (`--oclan`: only within a clan; `models` has the clans), sorted by E-value, and the totals
/// for the statistics (`trunc`: the searches looked for truncated hits; `hmm_always`:
/// `--hmmonly`).
///
/// For cmscan's E-values, search with `z` set to cmscan's search space: the number of models
/// times the query's length, times 2 when both strands are searched (or `-Z` times 1e6).
///
/// # Panics
///
/// If `results` is empty, or `models` has fewer entries than `results`.
///
/// # Examples
///
/// `cmscan -g --notrunc` of one tRNA against two tRNA models, as Infernal 1.1.5 reports it
/// (the database had a third model, so the search space counts three):
///
/// ```
/// use mmhm::Alphabet;
/// use mmhm::cm::cmscan::{self, Target};
/// use mmhm::cm::report::Layout;
/// use mmhm::cm::search::{SearchOpts, Strategy, cmsearch};
/// use mmhm::cm::{Mode, config::configure, read_cms};
/// use mmhm::seqfile::read_fasta;
///
/// # fn main() -> mmhm::Result<()> {
/// # let paths = ["tests/data/cm/tRNA5.c.cm", "tests/data/cm/tRNA.c.cm"];
/// # let fa_path = "tests/data/cm/hb_targets.fa";
/// let query = read_fasta(fa_path, Alphabet::Rna)?.remove(0);
/// let qlen = query.dsq.len();
/// let opts = SearchOpts {
///     strategy: Strategy::Default,
///     mode: Mode::Glocal,
///     z: Some(3 * 2 * qlen as i64),
///     ..SearchOpts::default()
/// };
/// let (mut models, mut results) = (Vec::new(), Vec::new());
/// for path in paths {
///     let cm = read_cms(path)?.remove(0);
///     let c = configure(&cm, opts.mode, None)?;
///     results.push(cmsearch(&cm, &c, std::slice::from_ref(&query), &opts)?);
///     let (name, acc, desc, clen) = (cm.name, cm.acc, cm.desc, cm.clen);
///     models.push(Target { name, acc, desc, clen, clan: None });
/// }
/// let (q, _totals) = cmscan::collect(results, &models, qlen as i64, false, true, false, false);
/// assert_eq!(q.nreported, 2);
///
/// let mut text = String::new();
/// cmscan::targets(&mut text, &q, &models, Layout { textw: 120, show_acc: false });
/// let lines: Vec<&str> = text.lines().collect();
/// assert_eq!(
///     lines[3],
///     "  (1) !   1.7e-15   71.5   0.0  tRNA5          1     72 +  cm    no 0.50  -"
/// );
/// assert_eq!(
///     lines[4],
///     "  (2) !     3e-14   68.5   0.0  tRNA           1     72 +  cm    no 0.50  tRNA"
/// );
/// # Ok(())
/// # }
/// ```
pub fn collect(
    results: Vec<CmResult>,
    models: &[Target],
    qlen: i64,
    clans_only: bool,
    glocal: bool,
    trunc: bool,
    hmm_always: bool,
) -> (QueryHits, Totals) {
    let mut tot = Totals {
        nmodels: 0,
        nnodes: 0,
        nres: 0,
        nres_researched: 0,
        trunc,
        th: results[0].th,
        counts: Counts::default(),
        past_cyk: 0,
        past_cyk_res: 0,
        glocal,
        n_output: 0,
        pos_output: 0,
        n_output_trunc: 0,
        pos_output_trunc: 0,
        hmm_nmodels: 0,
        hmm_nnodes: 0,
        hmm_nres: 0,
        hmm_counts: Counts::default(),
        hmm_n_output: 0,
        hmm_pos_output: 0,
        hmm_always,
    };
    // serial_loop() searches the top strand with every model, then the bottom strand with
    // every model; cmsearch() gives a model's hits window by window, top strand then bottom
    let (mut top, mut bot) = (Vec::new(), Vec::new());
    let mut pass5_lost = 0;
    for (m, res) in results.into_iter().enumerate() {
        // cm_pli_NewModel(): the model's pipeline, and its accounting
        if res.hmmonly {
            tot.hmm_nmodels += 1;
            tot.hmm_nnodes += models[m].clen;
            tot.hmm_nres += res.nres_searched;
            tot.hmm_counts.add(&res.counts);
            pass5_lost += res.pass5_overlap;
        } else {
            tot.nmodels += 1;
            tot.nnodes += models[m].clen;
            tot.nres += res.nres_searched;
            tot.nres_researched += res.nres_researched;
            tot.counts.add(&res.counts);
            tot.past_cyk += res.past_cyk;
            tot.past_cyk_res += res.past_cyk_res;
        }
        let n = res.hits.len();
        let alis = res.ali.into_iter().chain(std::iter::repeat(None)).take(n);
        for (h, ali) in res.hits.into_iter().zip(alis) {
            let sh = ScanHit {
                model: m,
                hit: h,
                ali,
                marked: false,
                any: None,
                win: None,
            };
            if sh.hit.in_rc {
                bot.push(sh);
            } else {
                top.push(sh);
            }
        }
    }
    // the HMM-only models' windows' context comes off pass 5's residues, in the summed CM
    // pass ([`CmResult::pass5_overlap`])
    tot.nres = tot.nres.saturating_sub(pass5_lost);
    tot.nres_researched = tot.nres_researched.saturating_sub(pass5_lost);
    top.extend(bot);
    let mut q = QueryHits {
        hits: top,
        order: Vec::new(),
        nreported: 0,
        nincluded: 0,
        qlen,
    };
    // cm_tophits_SortForOverlapRemoval() and cm_tophits_RemoveOrMarkOverlaps() in remove mode
    // are per model, as cmsearch() already did them: hits of one model on one strand keep
    // their order here
    mark_overlaps(&mut q, models, clans_only);
    sort_by_evalue(&mut q);
    // cm_tophits_Threshold(): the flags are cmsearch()'s, with the same thresholds; then the
    // tally of acct[pass_idx].n_output and pos_output
    for h in &q.hits {
        if h.hit.removed {
            continue;
        }
        q.nreported += h.hit.reported as usize;
        q.nincluded += h.hit.included as usize;
        if h.hit.reported || h.hit.included {
            let len = h.hit.start.abs_diff(h.hit.stop) + 1;
            if h.hit.pass == HMM_ONLY_ANY {
                tot.hmm_n_output += 1;
                tot.hmm_pos_output += len;
                continue;
            }
            tot.n_output += 1;
            tot.pos_output += len;
            if h.hit.pass != STD_ANY {
                tot.n_output_trunc += 1;
                tot.pos_output_trunc += len;
            }
        }
    }
    (q, tot)
}

/// `cm_tophits_SortForOverlapMarkup()` and `cm_tophits_RemoveOrMarkOverlaps()` in mark mode:
/// sorted (stably, as glibc's merge sort does) by strand, clan with `--oclan`, E-value, score
/// (high to low), start and model, every hit overlapping a better one on the same strand is
/// marked; removed duplicates take no part.
fn mark_overlaps(q: &mut QueryHits, models: &[Target], clans_only: bool) {
    let hits = &q.hits;
    if hits.len() < 2 {
        return;
    }
    // the sets marked within: strand, and clan (-1: none) with --oclan
    let set_of: Vec<(bool, i64)> = hits
        .iter()
        .map(|h| {
            let clan = if clans_only {
                models[h.model].clan.map_or(-1, |c| c as i64)
            } else {
                0
            };
            (h.hit.in_rc, clan)
        })
        .collect();
    let mut idx: Vec<usize> = (0..hits.len()).collect();
    idx.sort_by(|&a, &b| {
        let (x, y) = (&hits[a].hit, &hits[b].hit);
        set_of[a]
            .cmp(&set_of[b])
            .then(cmp_f64(x.evalue, y.evalue))
            .then(cmp_f64(y.score as f64, x.score as f64))
            .then(x.start.cmp(&y.start))
            .then(hits[a].model.cmp(&hits[b].model))
    });
    let mut i = 0;
    while i < idx.len() {
        let mut j = i + 1;
        while j < idx.len() && set_of[idx[j]] == set_of[idx[i]] {
            j += 1;
        }
        if j != i + 1 && (!clans_only || set_of[idx[i]].1 != -1) {
            let set = idx[i..j].to_vec();
            // the same marks either way; Infernal's choice of method, for its speed
            if set.len() < 5000 || q.qlen > 256_000_000 / 16 {
                mark_memeff(&mut q.hits, &set);
            } else {
                mark_fast(&mut q.hits, &set, q.qlen);
            }
        }
        i = j;
    }
}

/// C's comparison of doubles in the sorters: neither greater nor less is a tie.
fn cmp_f64(a: f64, b: f64) -> std::cmp::Ordering {
    a.partial_cmp(&b).unwrap_or(std::cmp::Ordering::Equal)
}

/// `remove_or_mark_overlaps_one_seq_memeff()` in mark mode, over `set` (hit indexes in
/// sorted order, all on one strand).
fn mark_memeff(hits: &mut [ScanHit], set: &[usize]) {
    for (a, &i) in set.iter().enumerate() {
        if hits[i].hit.removed {
            continue;
        }
        for &j in &set[a + 1..] {
            if hits[j].hit.removed {
                continue;
            }
            let (hi, hj) = (&hits[i].hit, &hits[j].hit);
            let overlap = if !hj.in_rc {
                !(hj.stop < hi.start) && !(hi.stop < hj.start)
            } else {
                !(hj.start < hi.stop) && !(hi.start < hj.stop)
            };
            if overlap {
                let i_marked = hits[i].marked;
                let hj = &mut hits[j];
                hj.marked = true;
                if hj.any.is_none() {
                    hj.any = Some(i);
                }
                if !i_marked && hj.win.is_none() {
                    hj.win = Some(i);
                }
            }
        }
    }
}

/// `remove_or_mark_overlaps_one_seq_fast()` in mark mode: per residue of the query, the first
/// hit (in sorted order) to cover it, and the first unmarked one.
fn mark_fast(hits: &mut [ScanHit], set: &[usize], qlen: i64) {
    let none = usize::MAX;
    let n = qlen as usize + 1;
    let mut covered = vec![false; n];
    let mut any_at = vec![none; n];
    let mut win_at = vec![none; n];
    for (a, &i) in set.iter().enumerate() {
        if hits[i].hit.removed {
            continue;
        }
        let h = &hits[i].hit;
        let (lo, hi) = (h.start.min(h.stop) as usize, h.start.max(h.stop) as usize);
        let overlap = covered[lo..=hi].iter().any(|&c| c);
        if overlap {
            let any = any_at[lo..=hi].iter().copied().min().unwrap_or(none);
            let win = win_at[lo..=hi].iter().copied().min().unwrap_or(none);
            let sh = &mut hits[i];
            sh.marked = true;
            sh.any = (any != none).then(|| set[any]);
            sh.win = (win != none).then(|| set[win]);
        } else {
            for w in &mut win_at[lo..=hi] {
                if *w == none {
                    *w = a;
                }
            }
        }
        for p in lo..=hi {
            if any_at[p] == none {
                any_at[p] = a;
            }
            covered[p] = true;
        }
    }
}

/// `cm_tophits_SortByEvalue()`: E-value, then score (high to low), then start, then the pass
/// (high to low); there is one query (`seq_idx`), and ties keep the order of discovery.
fn sort_by_evalue(q: &mut QueryHits) {
    let hits = &q.hits;
    let mut order: Vec<usize> = (0..hits.len()).collect();
    order.sort_by(|&a, &b| {
        let (x, y) = (&hits[a].hit, &hits[b].hit);
        cmp_f64(x.evalue, y.evalue)
            .then(cmp_f64(y.score as f64, x.score as f64))
            .then(x.start.cmp(&y.start))
            .then(y.pass.cmp(&x.pass))
    });
    q.order = order;
}

/// Appends cmscan's banner (`cm_banner()`); lines 2 to 4 name mmhm, as cmsearch's do.
pub fn banner(out: &mut String) {
    out.push_str("# cmscan :: search sequence(s) against a CM database\n");
    let _ = writeln!(
        out,
        "# mmhm {}, reimplementing INFERNAL 1.1.5 (Sep 2023)",
        env!("CARGO_PKG_VERSION")
    );
    out.push_str("# INFERNAL: Copyright (C) 2023 Howard Hughes Medical Institute.\n");
    out.push_str("# Freely distributed under the BSD open source license.\n");
    out.push_str(DASHES);
    out.push('\n');
}

/// Appends the `Query:` lines at the top of a query's report: name and length, then a
/// `Description:` line if `desc` is not empty.
pub fn query(out: &mut String, name: &str, len: usize, desc: &str) {
    let _ = writeln!(out, "Query:       {name}  [L={len}]");
    if !desc.is_empty() {
        let _ = writeln!(out, "Description: {desc}");
    }
}

/// `integer_textwidth()`
fn int_width(n: i64) -> usize {
    let mut w = usize::from(n < 0);
    let mut n = n;
    loop {
        w += 1;
        n /= 10;
        if n == 0 {
            break w;
        }
    }
}

/// `%-.*s`: at most `n` bytes of `s`.
fn prefix(s: &str, n: usize) -> &str {
    if s.len() <= n {
        return s;
    }
    let mut n = n;
    while !s.is_char_boundary(n) {
        n -= 1;
    }
    &s[..n]
}

fn rank_width(nreported: usize) -> usize {
    4usize.max(int_width(nreported as i64) + 2)
}

/// `cm_tophits_GetMaxPositionLength()`: over every hit.
fn pos_width(q: &QueryHits) -> usize {
    q.hits
        .iter()
        .map(|h| int_width(h.hit.start).max(int_width(h.hit.stop)))
        .max()
        .unwrap_or(0)
}

/// Appends the hit list of one query (`cm_tophits_Targets()` in scan mode): `Hit scores:`,
/// the column headers, then a line per reported hit in E-value order (model names in place
/// of sequence names), with the inclusion threshold line before the first hit that is not
/// included. See [`collect`] for an example.
///
/// # Panics
///
/// If a reported hit has no alignment, or a hit's model index is not in `models`.
pub fn targets(out: &mut String, q: &QueryHits, models: &[Target], lay: Layout) {
    // every hit's name, removed ones too (cm_tophits_GetMaxNameLength(), ...ShownLength())
    let namew = 9usize.max(
        q.hits
            .iter()
            .map(|h| models[h.model].shown(lay.show_acc).len())
            .max()
            .unwrap_or(0),
    );
    let posw = 6usize.max(pos_width(q));
    let descw = if lay.textw > 0 {
        32i64.max(lay.textw as i64 - namew as i64 - 2 * posw as i64 - 31) as usize
    } else {
        0
    };
    let rankw = rank_width(q.nreported);
    out.push_str("Hit scores:\n");
    let _ = writeln!(
        out,
        " {:>rankw$} {:1} {:>9} {:>6} {:>5}  {:<namew$} {:>posw$} {:>posw$} {:1} {:>3} {:>5} {:>4}  description",
        "rank",
        "",
        "E-value",
        " score",
        " bias",
        "modelname",
        "start",
        "end",
        "",
        "mdl",
        "trunc",
        "gc",
    );
    let _ = writeln!(
        out,
        " {:>rankw$} {:1} {:>9} {:>6} {:>5}  {:<namew$} {:>posw$} {:>posw$} {:1} {:>3} {:>5} {:>4}  -----------",
        "-".repeat(rankw),
        "",
        "---------",
        "------",
        "-----",
        "-".repeat(namew),
        "-".repeat(posw),
        "-".repeat(posw),
        "",
        "---",
        "-----",
        "----",
    );
    let mut printed_inc = false;
    let mut nprinted = 0;
    for &i in &q.order {
        let sh = &q.hits[i];
        let h = &sh.hit;
        if !h.reported {
            continue;
        }
        if !h.included && !printed_inc {
            out.push_str(" ------ inclusion threshold ------\n");
            printed_inc = true;
        }
        let ad = sh.ali.as_ref().expect("reported hit without an alignment");
        let m = &models[sh.model];
        nprinted += 1;
        let _ = write!(
            out,
            " {:>rankw$} {} {} {} {}  {:<namew$} {:>posw$} {:>posw$} {} {:>3} {:>5} {}  ",
            format!("({nprinted})"),
            if h.included { '!' } else { '?' },
            g(h.evalue, 9, 2),
            f(h.score as f64, 6, 1),
            f(h.bias as f64, 5, 1),
            m.shown(lay.show_acc),
            h.start,
            h.stop,
            if h.in_rc { '-' } else { '+' },
            h.mdl(),
            ad.trunc_str(),
            f(ad.gc as f64, 4, 2),
        );
        let desc = m.desc.as_deref().unwrap_or("-");
        if lay.textw > 0 {
            out.push_str(prefix(desc, descw));
        } else {
            out.push_str(desc);
        }
        out.push('\n');
    }
    if q.nreported == 0 {
        out.push_str("\n   [No hits detected that satisfy reporting thresholds]\n");
    }
}

/// Appends the hit alignments of one query (`cm_tophits_HitAlignments()` in scan mode): for
/// each reported hit in E-value order its `>>` line (model name and description), its scores
/// and coordinates and its alignment.
///
/// # Panics
///
/// If a reported hit has no alignment, or a hit's model index is not in `models`.
pub fn hit_alignments(out: &mut String, q: &QueryHits, models: &[Target], lay: Layout) {
    let rankw = rank_width(q.nreported);
    out.push_str("Hit alignments:\n");
    let mut nprinted = 0;
    for &i in &q.order {
        let sh = &q.hits[i];
        let h = &sh.hit;
        if !h.reported {
            continue;
        }
        let ad = sh.ali.as_ref().expect("reported hit without an alignment");
        let m = &models[sh.model];
        let name = m.shown(lay.show_acc);
        let desc = m.desc.as_deref().unwrap_or("");
        if lay.textw > 0 {
            let descw = 32i64.max(lay.textw as i64 - name.len() as i64 - 5) as usize;
            let _ = writeln!(out, ">> {name}  {}", prefix(desc, descw));
        } else {
            let _ = writeln!(out, ">> {name}  {desc}");
        }
        let pp = ad.ppline.is_some();
        let _ = write!(
            out,
            " {:>rankw$} {:1} {:>9} {:>6} {:>5} {:<3} {:>8} {:>8} {:>2} {:>11} {:>11} {:1} {:>2}",
            "rank",
            "",
            "E-value",
            "score",
            "bias",
            "mdl",
            "mdl from",
            "mdl to",
            "",
            "seq from",
            "seq to",
            "",
            ""
        );
        if pp {
            let _ = writeln!(out, " {:>4} {:>5} {:>4}", "acc", "trunc", "gc");
        } else {
            let _ = writeln!(out, " {:>6} {:>5} {:>4}", "cyksc", "trunc", "gc");
        }
        let _ = write!(
            out,
            " {:>rankw$} {:1} {:>9} {:>6} {:>5} {:<3} {:>8} {:>8} {:>2} {:>11} {:>11} {:1} {:>2}",
            "-".repeat(rankw),
            "",
            "---------",
            "------",
            "-----",
            "---",
            "--------",
            "--------",
            "",
            "-----------",
            "-----------",
            "",
            ""
        );
        if pp {
            let _ = writeln!(out, " {:>4} {:>5} {:>4}", "----", "-----", "----");
        } else {
            let _ = writeln!(out, " {:>6} {:>5} {:>4}", "------", "-----", "----");
        }
        let src_l = q.qlen;
        let (lmod, lseq) = if ad.cfrom_emit != ad.cfrom_span {
            ('~', '~')
        } else {
            let at_end = if h.in_rc {
                ad.sqfrom == src_l
            } else {
                ad.sqfrom == 1
            };
            (
                if ad.cfrom_emit == 1 { '[' } else { '.' },
                if at_end { '[' } else { '.' },
            )
        };
        let (rmod, rseq) = if ad.cto_emit != ad.cto_span {
            ('~', '~')
        } else {
            let at_end = if h.in_rc {
                ad.sqto == 1
            } else {
                ad.sqto == src_l
            };
            (
                if ad.cto_emit == ad.clen { ']' } else { '.' },
                if at_end { ']' } else { '.' },
            )
        };
        nprinted += 1;
        let _ = write!(
            out,
            " {:>rankw$} {} {} {} {} {:>3} {:>8} {:>8} {lmod}{rmod} {:>11} {:>11} {} {lseq}{rseq}",
            format!("({nprinted})"),
            if h.included { '!' } else { '?' },
            g(h.evalue, 9, 2),
            f(h.score as f64, 6, 1),
            f(h.bias as f64, 5, 1),
            h.mdl(),
            ad.cfrom_emit,
            ad.cto_emit,
            h.start,
            h.stop,
            if h.in_rc { '-' } else { '+' },
        );
        if pp {
            let _ = write!(
                out,
                " {} {:>5} {}",
                f(ad.avgpp as f64, 4, 2),
                ad.trunc_str(),
                f(ad.gc as f64, 4, 2)
            );
        } else {
            let _ = write!(
                out,
                " {} {:>5} {}",
                f(ad.sc as f64, 6, 1),
                ad.trunc_str(),
                f(ad.gc as f64, 4, 2)
            );
        }
        out.push_str("\n\n");
        print_alidisplay(out, ad, 40, lay.textw, lay.show_acc);
        out.push('\n');
    }
    if q.nreported == 0 {
        out.push_str("\n   [No hits detected that satisfy reporting thresholds]\n");
    }
}

/// `cm_pli_Statistics()` in scan mode: the HMM-only pipeline's summary
/// (`pli_hmmonly_pass_statistics()`) if a model was searched with its filter HMM alone, the CM
/// pipeline's (`pli_pass_statistics()` for the summed pass) if one was searched with its CM,
/// and the hits of both if both were, up to and including the blank line before the CPU time
/// line.
pub fn statistics(out: &mut String, t: &Totals) {
    if t.hmm_nmodels > 0 {
        let h = &t.th.hmmonly;
        let k = &t.hmm_counts;
        let flt = |on: bool, n: u64, pos: i64, p: f64| on.then_some((n, pos as u64, p));
        let s = HmmOnlyStats {
            scan: true,
            always: t.hmm_always,
            match_cm: t.nmodels > 0,
            nmodels: t.hmm_nmodels as u64,
            nnodes: t.hmm_nnodes as u64,
            nseqs: 1,
            nres: t.hmm_nres,
            ssv: (k.n_past_msv, k.pos_past_msv as u64, h.f1),
            msvbias: flt(h.do_bias, k.n_past_msvbias, k.pos_past_msvbias, h.f1),
            vit: flt(!h.do_max, k.n_past_vit, k.pos_past_vit, h.f2),
            fwd: flt(!h.do_max, k.n_past_fwd, k.pos_past_fwd, h.f3),
            n_output: t.hmm_n_output,
            pos_output: t.hmm_pos_output,
        };
        hmmonly_statistics(out, &s);
    }
    if t.nmodels > 0 {
        cm_statistics(out, t);
    }
    if t.nmodels > 0 && t.hmm_nmodels > 0 {
        let _ = writeln!(
            out,
            "Total CM and HMM hits reported:                    {:>15}\n",
            t.n_output as i32 + t.hmm_n_output as i32
        );
    }
}

/// `pli_pass_statistics()` for the summed pass in scan mode, and the blank line after it. As
/// in cmsearch's, the fractions are of every residue searched, re-searched ones included, and
/// the hits' one counts the truncated hits' residues twice.
fn cm_statistics(out: &mut String, t: &Totals) {
    let nres = t.nres;
    let frac = |pos: u64| {
        if nres == 0 {
            0.0
        } else {
            pos as f64 / nres as f64
        }
    };
    out.push_str("Internal CM pipeline statistics summary:\n");
    out.push_str("----------------------------------------\n");
    // (int) ((nres_searched - nres_researched) / pli->nmodels)
    let per_model = if t.nmodels == 0 {
        0
    } else {
        ((nres - t.nres_researched) / t.nmodels as u64) as i64 as i32
    };
    // (float) nres_researched / (float) pli->nmodels
    let researched = if t.nmodels == 0 {
        0.0
    } else {
        t.nres_researched as f32 / t.nmodels as f32
    };
    let _ = writeln!(
        out,
        "Query sequence(s):                                 {:>15}  ({per_model} residues searched)",
        1
    );
    let _ = writeln!(
        out,
        "Query sequences re-searched for truncated hits:    {:>15}  ({} residues re-searched, avg per model)",
        t.trunc as i64,
        f(researched as f64, 0, 1)
    );
    let _ = writeln!(
        out,
        "Target model(s):                                   {:>15}  ({} consensus positions)",
        t.nmodels, t.nnodes
    );
    let th = &t.th;
    let k = &t.counts;
    let mut line = |label: &str, on: bool, n: u64, pos: u64, p: f64| {
        if on {
            let _ = writeln!(
                out,
                "{label}{n:>15}  ({}); expected ({})",
                g(frac(pos), 0, 4),
                g(p, 0, 4)
            );
        } else {
            let _ = writeln!(out, "{label}{:>15}  (off)", "");
        }
    };
    let pos = |x: i64| x as u64;
    line(
        "Windows   passing  local HMM SSV           filter: ",
        th.do_msv,
        k.n_past_msv,
        pos(k.pos_past_msv),
        th.f1,
    );
    line(
        "Windows   passing  local HMM Viterbi       filter: ",
        th.do_vit,
        k.n_past_vit,
        pos(k.pos_past_vit),
        th.f2,
    );
    line(
        "Windows   passing  local HMM Viterbi  bias filter: ",
        th.do_vitbias,
        k.n_past_vitbias,
        pos(k.pos_past_vitbias),
        th.f2b,
    );
    line(
        "Windows   passing  local HMM Forward       filter: ",
        th.do_fwd,
        k.n_past_fwd,
        pos(k.pos_past_fwd),
        th.f3,
    );
    line(
        "Windows   passing  local HMM Forward  bias filter: ",
        th.do_fwdbias,
        k.n_past_fwdbias,
        pos(k.pos_past_fwdbias),
        th.f3b,
    );
    line(
        "Windows   passing glocal HMM Forward       filter: ",
        th.do_gfwd,
        k.n_past_gfwd,
        pos(k.pos_past_gfwd),
        th.f4,
    );
    line(
        "Windows   passing glocal HMM Forward  bias filter: ",
        th.do_gfwdbias,
        k.n_past_gfwdbias,
        pos(k.pos_past_gfwdbias),
        th.f4b,
    );
    line(
        "Envelopes passing glocal HMM envelope defn filter: ",
        th.do_edef,
        k.n_past_edef,
        pos(k.pos_past_edef),
        th.f5,
    );
    let cyk_label = format!(
        "Envelopes passing {:>6} CM  CYK           filter: ",
        if t.glocal { "glocal" } else { "local" }
    );
    line(&cyk_label, th.do_fcyk, t.past_cyk, t.past_cyk_res, th.f6);
    let _ = writeln!(
        out,
        "Total CM hits reported:                            {:>15}  ({}); includes {} truncated hit(s)",
        t.n_output as i64 as i32,
        g(frac(t.pos_output + t.pos_output_trunc), 0, 4),
        t.n_output_trunc
    );
    out.push('\n');
}

/// `%-*s`
fn l(s: &str, w: usize) -> String {
    format!("{s:<w$}")
}

/// `%*s`
fn r(s: &str, w: usize) -> String {
    format!("{s:>w$}")
}

/// Column widths the tables share: target (model) name and accession, query name and
/// accession, positions; all over every hit, removed ones too.
struct TabWidths {
    tnamew: usize,
    taccw: usize,
    qnamew: usize,
    qaccw: usize,
    posw: usize,
}

fn tab_widths(q: &QueryHits, models: &[Target], qname: &str) -> TabWidths {
    let over = |w: &dyn Fn(&Target) -> usize| q.hits.iter().map(|h| w(&models[h.model])).max();
    TabWidths {
        tnamew: over(&|m| m.name.len()).unwrap_or(0).max(20),
        taccw: over(&|m| m.acc.as_ref().map_or(0, |a| a.len()))
            .unwrap_or(0)
            .max(9),
        qnamew: qname.len().max(20),
        // FASTA queries have no accession: qacc is ""
        qaccw: 9,
        posw: pos_width(q).max(8),
    }
}

fn acc_or_dash(a: &Option<String>) -> &str {
    match a {
        Some(a) if !a.is_empty() => a,
        _ => "-",
    }
}

/// Widths of the model length and query length columns (`cm_tophits_GetMaxModelLength()`,
/// `cm_tophits_GetMaxTargetLength()`).
fn len_widths(q: &QueryHits, models: &[Target]) -> (usize, usize) {
    let clenw = q
        .hits
        .iter()
        .map(|h| int_width(models[h.model].clen as i64))
        .max()
        .unwrap_or(0)
        .max(7);
    let srclw = if q.hits.is_empty() {
        7
    } else {
        int_width(q.qlen).max(7)
    };
    (clenw, srclw)
}

/// `cm_alidisplay_TruncString()` of a reported hit's alignment.
fn trunc_of(sh: &ScanHit) -> &'static str {
    sh.ali.as_ref().map_or("no", |a| a.trunc_str())
}

/// The columns from `mdl` to `inc` of a format 1 or 3 row.
fn row_middle(s: &mut String, sh: &ScanHit, w: &TabWidths) {
    let h = &sh.hit;
    let _ = write!(
        s,
        " {:>3} {:>8} {:>8} {} {} {:>6} {:>5} {:>4} {} {} {} {} {:<3}",
        h.mdl(),
        h.cfrom,
        h.cto,
        r(&h.start.to_string(), w.posw),
        r(&h.stop.to_string(), w.posw),
        if h.in_rc { "-" } else { "+" },
        trunc_of(sh),
        h.pass,
        f(h.gc as f64, 4, 2),
        f(h.bias as f64, 5, 1),
        f(h.score as f64, 6, 1),
        g(h.evalue, 9, 2),
        if h.included { "!" } else { "?" },
    );
}

/// Appends one query's `--tblout` lines in format 1 (`cm_tophits_TabularTargets1()`), or with
/// `fmt3` in format 3 (`cm_tophits_TabularTargets3()`, with the model and query lengths), in
/// scan mode: the header lines when `header` (the first query), then a line per reported hit
/// in E-value order.
///
/// # Panics
///
/// If a hit's model index is not in `models`.
pub fn tabular13(
    out: &mut String,
    fmt3: bool,
    qname: &str,
    q: &QueryHits,
    models: &[Target],
    header: bool,
) {
    let w = tab_widths(q, models, qname);
    let (clenw, srclw) = len_widths(q, models);
    if header {
        let _ = write!(
            out,
            "#{} {} {} {} {:>3} {:>8} {:>8} {} {} {:>6} {:>5} {:>4} {:>4} {:>5} {:>6} {:>9} {:>3}",
            l("target name", w.tnamew - 1),
            l("accession", w.taccw),
            l("query name", w.qnamew),
            l("accession", w.qaccw),
            "mdl",
            "mdl from",
            "mdl to",
            r("seq from", w.posw),
            r("seq to", w.posw),
            "strand",
            "trunc",
            "pass",
            "gc",
            "bias",
            "score",
            "E-value",
            "inc",
        );
        if fmt3 {
            let _ = write!(out, " {} {}", r("mdl len", clenw), r("seq len", srclw));
        }
        out.push_str(" description of target\n");
        let _ = write!(
            out,
            "#{} {} {} {} {:<3} {:<7} {:<7} {} {} {:>6} {:>5} {:>4} {:>4} {:>5} {:>6} {:>9} {:>3}",
            "-".repeat(w.tnamew - 1),
            "-".repeat(w.taccw),
            "-".repeat(w.qnamew),
            "-".repeat(w.qaccw),
            "---",
            "--------",
            "--------",
            "-".repeat(w.posw),
            "-".repeat(w.posw),
            "------",
            "-----",
            "----",
            "----",
            "-----",
            "------",
            "---------",
            "---",
        );
        if fmt3 {
            let _ = write!(out, " {} {}", "-".repeat(clenw), "-".repeat(srclw));
        }
        out.push_str(" ---------------------\n");
    }
    for &i in &q.order {
        let sh = &q.hits[i];
        let h = &sh.hit;
        if !h.reported {
            continue;
        }
        let m = &models[sh.model];
        let _ = write!(
            out,
            "{} {} {} {}",
            l(&m.name, w.tnamew),
            l(acc_or_dash(&m.acc), w.taccw),
            l(qname, w.qnamew),
            l("-", w.qaccw),
        );
        row_middle(out, sh, &w);
        if fmt3 {
            let _ = write!(
                out,
                " {} {}",
                r(&m.clen.to_string(), clenw),
                r(&q.qlen.to_string(), srclw)
            );
        }
        let _ = writeln!(out, " {}", m.desc.as_deref().unwrap_or("-"));
    }
}

/// Appends one query's `--tblout` lines in format 2 (`cm_tophits_TabularTargets2()`, `--fmt
/// 2`): format 1's columns with the hit's index, clan, overlap annotation and the model and
/// query lengths. `clans` are the clan names (`--clanin`; [`Clans::names`]); `oskip` leaves
/// out hits that overlap a better hit which is not itself marked.
///
/// # Errors
///
/// Infernal's message if a model's clan index is not in `clans`.
///
/// # Panics
///
/// If a hit's model index is not in `models`.
pub fn tabular2(
    out: &mut String,
    qname: &str,
    q: &QueryHits,
    models: &[Target],
    clans: &[String],
    header: bool,
    oskip: bool,
) -> Result<(), String> {
    let n = q.hits.len();
    let w = tab_widths(q, models, qname);
    let (clenw, srclw) = len_widths(q, models);
    let idxw1 = 4usize.max(int_width(n as i64));
    let idxw2 = 6usize.max(int_width(n as i64));
    let clan_name = |c: usize| -> Result<&str, String> {
        clans.get(c).map(|s| s.as_str()).ok_or_else(|| {
            "trying to output tabular output of clans, but clan index is invalid...".to_string()
        })
    };
    let mut clanw = 0;
    for h in &q.hits {
        if let Some(c) = models[h.model].clan {
            clanw = clanw.max(clan_name(c)?.len());
        }
    }
    let clanw = clanw.max(9);
    // position of each hit in the sorted list, whether some hit names it as its any or win
    // overlap, and its index among the hits output
    let mut sorted_at = vec![0usize; n];
    let mut has_overlap = vec![false; n];
    let mut output_idx: Vec<i64> = vec![-1; n];
    let skipped = |sh: &ScanHit| oskip && sh.marked && sh.win.is_some();
    let mut noutput = 0i64;
    for (s, &i) in q.order.iter().enumerate() {
        let sh = &q.hits[i];
        if let Some(a) = sh.any {
            has_overlap[a] = true;
        }
        if let Some(wn) = sh.win {
            has_overlap[wn] = true;
        }
        sorted_at[i] = s;
        if sh.hit.reported && !skipped(sh) {
            noutput += 1;
            output_idx[s] = noutput;
        }
    }
    if header {
        let _ = writeln!(
            out,
            "#{} {} {} {} {} {} {:>3} {:>8} {:>8} {} {} {:>6} {:>5} {:>4} {:>4} {:>5} {:>6} {:>9} {:>3} {:>3} {} {:>6} {:>6} {} {:>6} {:>6} {} {} description of target",
            l("idx", idxw1 - 1),
            l("target name", w.tnamew),
            l("accession", w.taccw),
            l("query name", w.qnamew),
            l("accession", w.qaccw),
            l("clan name", clanw),
            "mdl",
            "mdl from",
            "mdl to",
            r("seq from", w.posw),
            r("seq to", w.posw),
            "strand",
            "trunc",
            "pass",
            "gc",
            "bias",
            "score",
            "E-value",
            "inc",
            "olp",
            r("anyidx", idxw2),
            "afrct1",
            "afrct2",
            r("winidx", idxw2),
            "wfrct1",
            "wfrct2",
            r("mdl len", clenw),
            r("seq len", srclw),
        );
        let dashes: Vec<String> = [
            idxw1 - 1,
            w.tnamew,
            w.taccw,
            w.qnamew,
            w.qaccw,
            clanw,
            3,
            8,
            8,
            w.posw,
            w.posw,
            6,
            5,
            4,
            4,
            5,
            6,
            9,
            3,
            3,
            idxw2,
            6,
            6,
            idxw2,
            6,
            6,
            clenw,
            srclw,
            21,
        ]
        .iter()
        .map(|&n| "-".repeat(n))
        .collect();
        let _ = writeln!(out, "#{}", dashes.join(" "));
    }
    // the overlap's index among the hits output (-1 if it is not output) and the fractions of
    // each hit that the two share: cm_tophits_OverlapNres(), "%6.3f" of floats
    let overlap = |h: &CmHit, o: usize| -> (String, String, String) {
        let ho = &q.hits[o].hit;
        let (lo1, hi1) = (h.start.min(h.stop), h.start.max(h.stop));
        let (lo2, hi2) = (ho.start.min(ho.stop), ho.start.max(ho.stop));
        let (len1, len2) = (hi1 - lo1 + 1, hi2 - lo2 + 1);
        let nres = (hi1.min(hi2) - lo1.max(lo2) + 1).max(0);
        (
            output_idx[sorted_at[o]].to_string(),
            f((nres as f32 / len1 as f32) as f64, 6, 3),
            f((nres as f32 / len2 as f32) as f64, 6, 3),
        )
    };
    for &i in &q.order {
        let sh = &q.hits[i];
        let h = &sh.hit;
        if !h.reported || skipped(sh) {
            continue;
        }
        let m = &models[sh.model];
        let (aidx, a1, a2) = match sh.any {
            Some(a) => overlap(h, a),
            None => ("-".into(), "-".into(), "-".into()),
        };
        let (widx, w1, w2) = match sh.win {
            None => ("-".into(), "-".into(), "-".into()),
            Some(wn) if Some(wn) == sh.any => ("\"".into(), "\"".into(), "\"".into()),
            Some(wn) => overlap(h, wn),
        };
        let olp = if sh.marked {
            if sh.win.is_none() { " $ " } else { " = " }
        } else if has_overlap[i] {
            " ^ "
        } else {
            " * "
        };
        let clan = match m.clan {
            Some(c) => clan_name(c)?,
            None => "-",
        };
        let _ = write!(
            out,
            "{} {} {} {} {} {}",
            l(&output_idx[sorted_at[i]].to_string(), idxw1),
            l(&m.name, w.tnamew),
            l(acc_or_dash(&m.acc), w.taccw),
            l(qname, w.qnamew),
            l("-", w.qaccw),
            l(clan, clanw),
        );
        let _ = writeln!(
            out,
            " {:>3} {:>8} {:>8} {} {} {:>6} {:>5} {:>4} {} {} {} {} {:>3} {:>3} {} {:>6} {:>6} {} {:>6} {:>6} {} {} {}",
            h.mdl(),
            h.cfrom,
            h.cto,
            r(&h.start.to_string(), w.posw),
            r(&h.stop.to_string(), w.posw),
            if h.in_rc { "-" } else { "+" },
            trunc_of(sh),
            h.pass,
            f(h.gc as f64, 4, 2),
            f(h.bias as f64, 5, 1),
            f(h.score as f64, 6, 1),
            g(h.evalue, 9, 2),
            if h.included { " ! " } else { " ? " },
            olp,
            r(&aidx, idxw2),
            a1,
            a2,
            r(&widx, idxw2),
            w1,
            w2,
            r(&m.clen.to_string(), clenw),
            r(&q.qlen.to_string(), srclw),
            m.desc.as_deref().unwrap_or("-"),
        );
    }
    Ok(())
}

/// Appends the end of cmscan's `--tblout` (`cm_tophits_TabularTail()`, pipeline mode `SCAN`).
/// `qfile` is the query sequence file and `tfile` the model database; `options` is the
/// command line as it should be recorded and `date` the time in `ctime()` form.
pub fn tail(out: &mut String, qfile: &str, tfile: &str, options: &str, cwd: &str, date: &str) {
    out.push_str("#\n");
    out.push_str("# Program:         cmscan\n");
    out.push_str("# Version:         1.1.5 (Sep 2023)\n");
    out.push_str("# Pipeline mode:   SCAN\n");
    let _ = writeln!(out, "# Query file:      {qfile}");
    let _ = writeln!(out, "# Target file:     {tfile}");
    let _ = writeln!(out, "# Option settings: {options}");
    let _ = writeln!(out, "# Current dir:     {cwd}");
    let _ = writeln!(out, "# Date:            {date}");
    out.push_str("# [ok]\n");
}

/// Clans of models (`--clanin`, `read_clan_info_file()`): each line is a clan's name and the
/// names of its models.
#[derive(Clone, Debug, Default)]
pub struct Clans {
    /// Clan names, by clan index.
    pub names: Vec<String>,
    /// Each model's clan.
    pub of: HashMap<String, usize>,
}

/// Reads a clan file (`--clanin`) for the models named `models`. As Infernal: every model
/// listed must be in the database, and in one clan only. A clan named twice is refused
/// (Infernal would give the second one a clan index with no name).
///
/// The file has one clan per line: its name, then the names of its models, separated by
/// spaces or tabs. Clan indexes follow the order of the lines.
///
/// # Errors
///
/// A message naming the file if it cannot be read, a clan is listed twice, a model is not in
/// `models` or is listed twice, or there are no clans.
///
/// # Examples
///
/// ```
/// use mmhm::cm::cmscan::read_clans;
///
/// # let path = "tests/data/cm/trio.clanin";
/// let clans = read_clans(path, &["tRNA5", "tRNA", "snR75"]).unwrap();
/// assert_eq!(clans.names, ["CL00001"]);
/// assert_eq!((clans.of["tRNA"], clans.of.get("snR75")), (0, None));
/// assert!(read_clans(path, &["tRNA5"]).is_err());
/// ```
pub fn read_clans(path: &str, models: &[&str]) -> Result<Clans, String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("failed to open {path} for reading clan information: {e}"))?;
    let known: std::collections::HashSet<&str> = models.iter().copied().collect();
    let mut c = Clans::default();
    for line in text.lines() {
        let mut tok = line.split([' ', '\t', '\r']).filter(|t| !t.is_empty());
        let Some(name) = tok.next() else { continue };
        if c.names.iter().any(|n| n == name) {
            return Err(format!(
                "clan {name} is listed twice in {path}, which Infernal does not handle either"
            ));
        }
        let idx = c.names.len();
        c.names.push(name.to_string());
        for fam in tok {
            if !known.contains(fam) {
                return Err(format!(
                    "unable to find model {fam} listed in {path} in the database"
                ));
            }
            if c.of.insert(fam.to_string(), idx).is_some() {
                return Err(format!("model {fam} listed twice in {path}"));
            }
        }
    }
    if c.names.is_empty() {
        return Err(format!("Error reading {path}, no clans present in file"));
    }
    Ok(c)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The fast markup runs only on sets of 5,000 hits or more, which no golden has: it must
    /// mark as the pairwise one, which the goldens check, on dense random hits of either
    /// strand, some already removed.
    #[test]
    fn fast_markup_marks_as_the_pairwise_one() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut rnd = |n: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % n
        };
        for (round, &(nhits, qlen)) in [(50, 200), (400, 3_000), (3_000, 20_000), (6_000, 100_000)]
            .iter()
            .enumerate()
        {
            let in_rc = round % 2 == 1;
            let hits: Vec<ScanHit> = (0..nhits)
                .map(|i| {
                    let len = 1 + rnd(120) as i64;
                    let a = 1 + rnd((qlen - len) as u64) as i64;
                    let (start, stop) = if in_rc {
                        (a + len - 1, a)
                    } else {
                        (a, a + len - 1)
                    };
                    ScanHit {
                        model: i % 7,
                        hit: CmHit {
                            seq: 0,
                            start,
                            stop,
                            in_rc,
                            score: 0.0,
                            bias: 0.0,
                            gc: 0.0,
                            cfrom: 1,
                            cto: 1,
                            pvalue: 1.0,
                            evalue: 1.0,
                            pass: crate::cm::trunc::pass::STD_ANY,
                            removed: rnd(10) == 0,
                            reported: true,
                            included: false,
                        },
                        ali: None,
                        marked: false,
                        any: None,
                        win: None,
                    }
                })
                .collect();
            // the set in a shuffled order, as the sort by E-value leaves it
            let mut set: Vec<usize> = (0..nhits).collect();
            for i in (1..set.len()).rev() {
                set.swap(i, rnd(i as u64 + 1) as usize);
            }
            let (mut slow, mut fast) = (hits.clone(), hits);
            mark_memeff(&mut slow, &set);
            mark_fast(&mut fast, &set, qlen);
            let marks = |h: &[ScanHit]| {
                h.iter()
                    .map(|x| (x.marked, x.any, x.win))
                    .collect::<Vec<_>>()
            };
            assert_eq!(marks(&slow), marks(&fast), "{nhits} hits in {qlen}");
            assert!(slow.iter().any(|x| x.marked && x.win.is_some()));
        }
    }
}
