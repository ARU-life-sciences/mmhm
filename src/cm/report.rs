//! cmsearch's text report (`-o`, or stdout), as Infernal 1.1.5 writes it: the run header
//! (`output_header()` in `cmsearch.c`), and per model the hit list (`cm_tophits_Targets()`),
//! the hit alignments (`cm_tophits_HitAlignments()`), the pipeline statistics
//! (`cm_pli_Statistics()`) and the CPU time line.

use std::fmt::Write as _;

use super::display::{AliDisplay, print_alidisplay};
use super::search::CmResult;
use crate::cfmt::{f, g};
use crate::seqfile::Seq;

const DASHES: &str = "# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -";

/// The banner (`cm_banner()`). Infernal's has its version, copyright and licence on lines 2 to
/// 4; mmhm's names itself there, on as many lines, so that readers that count lines still work.
pub fn banner(out: &mut String) {
    out.push_str("# cmsearch :: search CM(s) against a sequence database\n");
    // "INFERNAL 1.1.5 " as Infernal writes it, for readers that check the version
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

/// One `# label: value` line of the run header, in Infernal's alignment.
pub fn header_line(out: &mut String, label: &str, value: &str) {
    let _ = writeln!(out, "# {:<39}{value}", format!("{label}:"));
}

/// The number of CPUs online, as `esl_threads_GetCPUCount()` (`sysconf(_SC_NPROCESSORS_ONLN)`)
/// counts them: from `/sys/devices/system/cpu/online` (`0-51,64-67`), else the CPUs this
/// process may use.
fn cpus_online() -> usize {
    let count = |s: &str| -> Option<usize> {
        let mut n = 0;
        for r in s.trim().split(',') {
            n += match r.split_once('-') {
                Some((a, b)) => {
                    (b.parse::<usize>().ok()? + 1).checked_sub(a.parse::<usize>().ok()?)?
                }
                None => r.parse::<usize>().map(|_| 1).ok()?,
            };
        }
        Some(n)
    };
    std::fs::read_to_string("/sys/devices/system/cpu/online")
        .ok()
        .and_then(|s| count(&s))
        .filter(|&n| n > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get()))
}

/// The header's `number of worker threads` line, Infernal's whatever mmhm runs on: `--cpu`
/// (default 4, `CMNCPU`) up to the CPUs online, marked `[--cpu]` when it was given another
/// value than the default (`esl_opt_IsUsed()` compares it with the default).
pub fn header_threads(out: &mut String, cpu: Option<usize>) {
    let ncpus = cpu.unwrap_or(4).min(cpus_online());
    let used = if cpu.is_some_and(|n| n != 4) {
        " [--cpu]"
    } else {
        ""
    };
    header_line(out, "number of worker threads", &format!("{ncpus}{used}"));
}

/// The end of the run header.
pub fn header_end(out: &mut String) {
    out.push_str(DASHES);
    out.push_str("\n\n");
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

/// `Query:` lines at the top of a model's report.
pub fn query(out: &mut String, name: &str, clen: usize, acc: Option<&str>, desc: Option<&str>) {
    let _ = writeln!(out, "Query:       {name}  [CLEN={clen}]");
    if let Some(a) = acc {
        let _ = writeln!(out, "Accession:   {a}");
    }
    if let Some(d) = desc {
        let _ = writeln!(out, "Description: {d}");
    }
}

/// The text width of output lines: `--textw` (default 120), 0 for `--notextw`.
#[derive(Clone, Copy, Debug)]
pub struct Layout {
    pub textw: usize,
    pub show_acc: bool,
}

fn rank_width(nreported: usize) -> usize {
    4usize.max(int_width(nreported as i64) + 2)
}

/// `cm_tophits_Targets()`
pub fn targets(
    out: &mut String,
    res: &CmResult,
    ali: &[Option<AliDisplay>],
    seqs: &[Seq],
    lay: Layout,
) {
    let hits = &res.hits;
    // names, positions: every hit, removed ones too (cm_tophits_GetMax*Length())
    let namew = 8usize.max(
        hits.iter()
            .map(|h| seqs[h.seq].name.len())
            .max()
            .unwrap_or(0),
    );
    let posw = 6usize.max(
        hits.iter()
            .map(|h| int_width(h.start).max(int_width(h.stop)))
            .max()
            .unwrap_or(0),
    );
    let descw = if lay.textw > 0 {
        32i64.max(lay.textw as i64 - namew as i64 - 2 * posw as i64 - 31) as usize
    } else {
        0
    };
    let rankw = rank_width(res.nreported);
    out.push_str("Hit scores:\n");
    let _ = writeln!(
        out,
        " {:>rankw$} {:1} {:>9} {:>6} {:>5}  {:<namew$} {:>posw$} {:>posw$} {:1} {:>3} {:>5} {:>4}  description",
        "rank",
        "",
        "E-value",
        " score",
        " bias",
        "sequence",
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
    for &i in &res.order {
        let h = &hits[i];
        if !h.reported {
            continue;
        }
        if !h.included && !printed_inc {
            out.push_str(" ------ inclusion threshold ------\n");
            printed_inc = true;
        }
        let ad = ali[i].as_ref().expect("reported hit without an alignment");
        let sq = &seqs[h.seq];
        nprinted += 1;
        let _ = write!(
            out,
            " {:>rankw$} {} {} {} {}  {:<namew$} {:>posw$} {:>posw$} {} {:>3} {:>5} {}  ",
            format!("({nprinted})"),
            if h.included { '!' } else { '?' },
            g(h.evalue, 9, 2),
            f(h.score as f64, 6, 1),
            f(h.bias as f64, 5, 1),
            sq.name,
            h.start,
            h.stop,
            if h.in_rc { '-' } else { '+' },
            h.mdl(),
            ad.trunc_str(),
            f(ad.gc as f64, 4, 2),
        );
        let desc = if sq.desc.is_empty() {
            "-"
        } else {
            sq.desc.as_str()
        };
        if lay.textw > 0 {
            out.push_str(prefix(desc, descw));
        } else {
            out.push_str(desc);
        }
        out.push('\n');
    }
    if res.nreported == 0 {
        out.push_str("\n   [No hits detected that satisfy reporting thresholds]\n");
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

/// `cm_tophits_HitAlignments()`; `lens[i]` is the length of `seqs[i]` (`hit->srcL`), whose
/// residues may not be held.
pub fn hit_alignments(
    out: &mut String,
    res: &CmResult,
    ali: &[Option<AliDisplay>],
    seqs: &[Seq],
    lens: &[usize],
    lay: Layout,
) {
    let rankw = rank_width(res.nreported);
    out.push_str("Hit alignments:\n");
    let mut nprinted = 0;
    for &i in &res.order {
        let h = &res.hits[i];
        if !h.reported {
            continue;
        }
        let ad = ali[i].as_ref().expect("reported hit without an alignment");
        let sq = &seqs[h.seq];
        let desc = sq.desc.as_str();
        if lay.textw > 0 {
            let descw = 32i64.max(lay.textw as i64 - sq.name.len() as i64 - 5) as usize;
            let _ = writeln!(out, ">> {}  {}", sq.name, prefix(desc, descw));
        } else {
            let _ = writeln!(out, ">> {}  {}", sq.name, desc);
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
        let src_l = lens[h.seq] as i64;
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
    if res.nreported == 0 {
        out.push_str("\n   [No hits detected that satisfy reporting thresholds]\n");
    }
}

/// One filter's line of the statistics: windows (or envelopes) that passed, the residues in
/// them and the filter's P-value threshold; `None` when the filter is off.
pub type Filter = Option<(u64, u64, f64)>;

/// What the statistics summary reports for one model's search (`CM_PLI_ACCT` of the summed
/// pass, and the pipeline's settings).
#[derive(Clone, Debug, Default)]
pub struct Stats {
    pub clen: usize,
    pub nseqs: usize,
    /// Residues searched by every pass, both strands (`nres_top` + `nres_bot` of the summed
    /// pass), and those of them searched again for truncated hits.
    pub nres: u64,
    pub nres_researched: u64,
    /// Whether truncated hits were looked for (at the ends of the targets).
    pub trunc: bool,
    pub ssv: Filter,
    pub vit: Filter,
    pub vitbias: Filter,
    pub fwd: Filter,
    pub fwdbias: Filter,
    pub gfwd: Filter,
    pub gfwdbias: Filter,
    pub edef: Filter,
    pub cyk: Filter,
    pub glocal: bool,
    /// Hits reported or included, and the residues in them; and those found by the passes
    /// of truncated hits.
    pub n_output: u64,
    pub pos_output: u64,
    pub n_output_trunc: u64,
    pub pos_output_trunc: u64,
}

/// `cm_pli_Statistics()` (`pli_pass_statistics()` for the summed pass), up to and including
/// the blank line before the CPU time line. The fractions are of every residue searched,
/// re-searched ones included, and the hits' one counts the truncated hits' residues twice,
/// as Infernal does.
pub fn statistics(out: &mut String, s: &Stats) {
    let frac = |pos: u64| {
        if s.nres == 0 {
            0.0
        } else {
            pos as f64 / s.nres as f64
        }
    };
    out.push_str("Internal CM pipeline statistics summary:\n");
    out.push_str("----------------------------------------\n");
    let _ = writeln!(
        out,
        "Query model(s):                                    {:>15}  ({} consensus positions)",
        1, s.clen
    );
    let _ = writeln!(
        out,
        "Target sequences:                                  {:>15}  ({} residues searched)",
        s.nseqs,
        s.nres - s.nres_researched
    );
    let _ = writeln!(
        out,
        "Target sequences re-searched for truncated hits:   {:>15}  ({} residues re-searched)",
        if s.trunc { s.nseqs } else { 0 },
        s.nres_researched
    );
    let mut line = |label: &str, flt: &Filter| match flt {
        Some((n, pos, p)) => {
            let _ = writeln!(
                out,
                "{label}{n:>15}  ({}); expected ({})",
                g(frac(*pos), 0, 4),
                g(*p, 0, 4)
            );
        }
        None => {
            let _ = writeln!(out, "{label}{:>15}  (off)", "");
        }
    };
    line(
        "Windows   passing  local HMM SSV           filter: ",
        &s.ssv,
    );
    line(
        "Windows   passing  local HMM Viterbi       filter: ",
        &s.vit,
    );
    line(
        "Windows   passing  local HMM Viterbi  bias filter: ",
        &s.vitbias,
    );
    line(
        "Windows   passing  local HMM Forward       filter: ",
        &s.fwd,
    );
    line(
        "Windows   passing  local HMM Forward  bias filter: ",
        &s.fwdbias,
    );
    line(
        "Windows   passing glocal HMM Forward       filter: ",
        &s.gfwd,
    );
    line(
        "Windows   passing glocal HMM Forward  bias filter: ",
        &s.gfwdbias,
    );
    line(
        "Envelopes passing glocal HMM envelope defn filter: ",
        &s.edef,
    );
    let cyk_label = format!(
        "Envelopes passing {:>6} CM  CYK           filter: ",
        if s.glocal { "glocal" } else { "local" }
    );
    line(&cyk_label, &s.cyk);
    let _ = writeln!(
        out,
        "Total CM hits reported:                            {:>15}  ({}); includes {} truncated hit(s)",
        s.n_output,
        g(frac(s.pos_output + s.pos_output_trunc), 0, 4),
        s.n_output_trunc
    );
    out.push('\n');
}

/// What the HMM-only pipeline's statistics summary reports (`CM_PLI_ACCT` of
/// `PLI_PASS_HMM_ONLY_ANY`, and the pipeline's settings).
#[derive(Clone, Debug, Default)]
pub struct HmmOnlyStats {
    /// cmscan's summary (query sequences, target models), not cmsearch's.
    pub scan: bool,
    /// `--hmmonly`, not models without base pairs.
    pub always: bool,
    /// CM models were searched too: the lines are spaced as the CM summary's.
    pub match_cm: bool,
    pub nmodels: u64,
    pub nnodes: u64,
    pub nseqs: usize,
    /// Residues searched, both strands (`nres_top` + `nres_bot`).
    pub nres: u64,
    pub ssv: (u64, u64, f64),
    pub msvbias: Filter,
    pub vit: Filter,
    pub fwd: Filter,
    pub n_output: u64,
    pub pos_output: u64,
}

/// `pli_hmmonly_pass_statistics()`, and the blank line after it.
pub fn hmmonly_statistics(out: &mut String, s: &HmmOnlyStats) {
    let frac = |pos: u64| {
        if s.nres == 0 {
            0.0
        } else {
            pos as f64 / s.nres as f64
        }
    };
    let sp = |w: &'static str| if s.match_cm { w } else { "" };
    if s.always {
        out.push_str("Internal HMM-only pipeline statistics summary: (--hmmonly used)\n");
        out.push_str(&"-".repeat(63));
    } else {
        out.push_str(
            "Internal HMM-only pipeline statistics summary: (run for model(s) with zero basepairs)\n",
        );
        out.push_str(&"-".repeat(86));
    }
    out.push('\n');
    // labels in 43 columns, then the CM summary's extra spaces if it follows
    if s.scan {
        let per_model = s.nres.checked_div(s.nmodels).unwrap_or(0) as i32;
        let _ = writeln!(
            out,
            "{:<43}{}{:>15}  ({per_model} residues searched)",
            "Query sequence(s):",
            sp("        "),
            s.nseqs,
        );
        let _ = writeln!(
            out,
            "{:<43}{}{:>15}  ({} consensus positions)",
            "Target model(s):",
            sp("        "),
            s.nmodels,
            s.nnodes
        );
    } else {
        let _ = writeln!(
            out,
            "{:<43}{}{:>15}  ({} consensus positions)",
            "Query model(s):",
            sp("       "),
            s.nmodels,
            s.nnodes
        );
        let _ = writeln!(
            out,
            "{:<43}{}{:>15}  ({} residues searched)",
            "Target sequences:",
            sp("        "),
            s.nseqs,
            s.nres
        );
    }
    let (a, b, c) = (sp("  "), sp(" "), sp("     "));
    let mut line = |what: &str, flt: &Filter| match flt {
        Some((n, pos, p)) => {
            let _ = writeln!(
                out,
                "Windows {a}passing {b}local HMM {what}filter: {n:>15}  ({}); expected ({})",
                g(frac(*pos), 0, 4),
                g(*p, 0, 4)
            );
        }
        None => {
            let _ = writeln!(
                out,
                "Windows {a}passing {b}local HMM {what}filter: {:>15}  (off)",
                ""
            );
        }
    };
    line(&format!("SSV      {c}"), &Some(s.ssv));
    line(&format!("MSV {c}bias "), &s.msvbias);
    line(&format!("Viterbi  {c}"), &s.vit);
    line(&format!("Forward  {c}"), &s.fwd);
    let _ = writeln!(
        out,
        "{:<43}{}{:>15}  ({})",
        "Total HMM hits reported:",
        sp("        "),
        s.n_output as i32,
        g(frac(s.pos_output), 0, 4)
    );
    out.push('\n');
}

/// `esl_stopwatch_Display(ofp, w, "# CPU time: ")`: process CPU time (user, system) and the
/// wall time, in seconds.
pub fn cpu_time(out: &mut String, user: f64, sys: f64, elapsed: f64) {
    let _ = writeln!(
        out,
        "# CPU time: {:.2}u {:.2}s {} Elapsed: {}",
        user,
        sys,
        time_str(user + sys),
        time_str(elapsed)
    );
}

/// `format_time_string(buf, sec, TRUE)`
fn time_str(sec: f64) -> String {
    let h = (sec / 3600.0) as i64;
    let m = (sec / 60.0) as i64 - h * 60;
    let s = sec as i64 - h * 3600 - m * 60;
    let hs = (sec * 100.0) as i64 - h * 360000 - m * 6000 - s * 100;
    format!("{h:02}:{m:02}:{s:02}.{hs:02}")
}

/// The process's CPU time so far, user and system seconds (`times()`), from `/proc/self/stat`;
/// zero where that is not available.
pub fn process_cpu() -> (f64, f64) {
    let Ok(stat) = std::fs::read_to_string("/proc/self/stat") else {
        return (0.0, 0.0);
    };
    // fields after the command name, which is in parentheses and may contain spaces
    let Some(rest) = stat.rsplit_once(')').map(|(_, r)| r) else {
        return (0.0, 0.0);
    };
    let fields: Vec<&str> = rest.split_whitespace().collect();
    // utime and stime are fields 14 and 15 of the line, 12 and 13 after the name
    let tick = |i: usize| {
        fields
            .get(i)
            .and_then(|x| x.parse::<f64>().ok())
            .unwrap_or(0.0)
            / 100.0
    };
    (tick(11), tick(12))
}
