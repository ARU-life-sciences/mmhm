//! The run statistics (Stats.pm): counts and timers, and the summary written to the -m file.

use std::collections::{BTreeMap, HashMap};
use std::sync::LazyLock;

use regex::bytes::Regex;

use crate::gcode::{ISOTYPES, UNDEF_ISOTYPE, ac_list};
use crate::opts::Opts;
use crate::perl::{fixed, ljust, re, split_byte};
use crate::trna::B;
use crate::utils::trim;

static TAB_LINE: LazyLock<Regex> = LazyLock::new(|| {
    re(r"^(\S+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\S+)\s+(\S+)\s+([0-9\,]+)\s+([0-9\,]+)\s+(\S+)")
});

/// Perl's `(times)[0,2,1,3]`: own user time, children's user time, own and children's system
/// time. This port runs no child processes: the searches' time is in the first.
fn times() -> [f64; 4] {
    let (u, s) = mmhm::cm::report::process_cpu();
    [u, 0.0, s, 0.0]
}

#[derive(Default)]
pub struct Stats {
    pub file_name: B,
    fp_start: [f64; 4],
    fp_end: Option<[f64; 4]>,
    sp_end: [f64; 4],
    pub seqs_hit: i64,
    pub numscanned: i64,
    pub trnatotal: i64,
    pub first_pass_base_ct: i64,
    pub fpass_trna_base_ct: i64,
    pub fpos_base_ct: i64,
    pub secpass_base_ct: i64,
    pub total_secpass_ct: i64,
}

fn isotype_detail(o: &Opts) -> bool {
    (o.euk_mode() || o.bact_mode() || o.arch_mode()) && !o.no_isotype && o.detail
}

impl Stats {
    pub fn start_fp_timer(&mut self) {
        self.fp_start = times();
        self.fp_end = None;
        self.sp_end = [0.0; 4];
    }

    pub fn end_fp_timer(&mut self) {
        self.fp_end = Some(times());
    }

    pub fn start_sp_timer(&mut self) {
        if self.fp_end.is_none() {
            self.fp_end = Some(self.fp_start);
        }
    }

    pub fn end_sp_timer(&mut self) {
        self.sp_end = times();
    }

    /// `save_firstpass_stats`
    pub fn firstpass_stats(&self) -> B {
        let fe = self.fp_end.unwrap_or([0.0; 4]);
        let fs = self.fp_start;
        let mut o = String::new();
        o.push_str("First-pass Stats:\n---------------\n");
        o.push_str(&format!("Sequences read:         {}\n", self.numscanned));
        o.push_str(&format!("Seqs w/at least 1 hit:  {}\n", self.seqs_hit));
        o.push_str(&format!(
            "Bases read:             {} (x2 for both strands)\n",
            self.first_pass_base_ct
        ));
        o.push_str(&format!(
            "Bases in tRNAs:         {}\n",
            self.fpass_trna_base_ct
        ));
        o.push_str(&format!("tRNAs predicted:        {}\n", self.trnatotal));
        o.push_str(&format!(
            "Av. tRNA length:        {}\n",
            self.fpass_trna_base_ct / self.trnatotal.max(1)
        ));
        o.push_str(&format!(
            "Script CPU time:        {} s\n",
            fixed(fe[0] - fs[0], 2)
        ));
        o.push_str(&format!(
            "Scan CPU time:          {} s\n",
            fixed(fe[1] - fs[1], 2)
        ));
        o.push_str(&format!(
            "Scan speed:             {} Kbp/sec\n",
            fixed(
                self.first_pass_base_ct as f64 * 2.0 / (fe[1] - fs[1]).max(0.001) / 1000.0,
                1
            )
        ));
        let mut b = o.into_bytes();
        b.extend_from_slice(b"\nFirst pass search(es) ended: ");
        b.extend_from_slice(&crate::log::date());
        b.push(b'\n');
        b
    }

    /// `save_final_stats`; consumes the tabular result lines, as tRNAscan-SE shifts them off.
    pub fn final_stats(&self, o: &Opts, prescan_count: usize, tab: &mut Vec<B>) -> B {
        let mut b = B::new();
        let label = String::from_utf8_lossy(&o.second_pass_label).into_owned();
        let fe = self.fp_end.unwrap_or([0.0; 4]);
        let se = self.sp_end;
        if !o.cm_mode.is_empty() {
            let mut s = String::new();
            s.push_str(&format!("{label} Stats:\n-----------\n"));
            if o.tscan_mode || o.eufind_mode || o.infernal_fp {
                s.push_str(&format!("Candidate tRNAs read:     {prescan_count}\n"));
            } else {
                s.push_str(&format!("Sequences read:           {}\n", self.numscanned));
            }
            s.push_str(&format!(
                "{label}-confirmed tRNAs:     {}\n",
                self.total_secpass_ct
            ));
            s.push_str(&format!(
                "Bases scanned by {label}:  {}\n",
                self.secpass_base_ct
            ));
            let pct = (self.secpass_base_ct as f64 / ((self.first_pass_base_ct * 2).max(1)) as f64
                * 100.0)
                .min(100.0);
            s.push_str(&format!(
                "% seq scanned by {label}:  {} %\n",
                pad_left(&fixed(pct, 1), 2)
            ));
            s.push_str(&format!(
                "Script CPU time:          {} s\n",
                pad_left(&fixed(se[0] - fe[0], 2), 2)
            ));
            s.push_str(&format!(
                "{label} CPU time:            {} s\n",
                pad_left(&fixed(se[1] - fe[1], 2), 2)
            ));
            s.push_str(&format!(
                "Scan speed:               {} bp/sec\n",
                fixed(self.secpass_base_ct as f64 / (se[1] - fe[1]).max(0.001), 1)
            ));
            b.extend_from_slice(s.as_bytes());
            b.extend_from_slice(format!("\n{label} analysis of tRNAs ended: ").as_bytes());
            b.extend_from_slice(&crate::log::date());
            b.push(b'\n');
            if o.tscan_mode || o.eufind_mode {
                b.extend_from_slice(b"Summary\n--------\n");
            }
        }
        let total = (se[0] - self.fp_start[0]) + (se[1] - self.fp_start[1]);
        let speed =
            ((self.first_pass_base_ct * 2).max(self.secpass_base_ct)) as f64 / total.max(0.001);
        b.extend_from_slice(format!("Overall scan speed: {} bp/sec\n", fixed(speed, 1)).as_bytes());
        b.extend_from_slice(&output_summary(o, tab));
        b
    }
}

fn pad_left(s: &str, w: usize) -> String {
    format!("{s:>w$}")
}

/// `output_summary`
fn output_summary(o: &Opts, tab: &mut Vec<B>) -> B {
    let (
        mut trna_ct,
        mut selcys_ct,
        mut pseudo_ct,
        mut mismatch_ct,
        mut undet_ct,
        mut intron_ct,
        mut stop_sup_ct,
    ) = (0i64, 0i64, 0i64, 0i64, 0i64, 0i64, 0i64);
    let mut iso_ar: HashMap<B, i64> = HashMap::new();
    let mut ac_ar: HashMap<B, HashMap<B, i64>> = HashMap::new();
    let mut intron_ac_ar: BTreeMap<B, HashMap<B, i64>> = BTreeMap::new();
    let mut iso_cm_ar: HashMap<B, i64> = HashMap::new();
    let mut note_col: i64 = -1;
    let mut iso_cm_col: i64 = -1;
    let mut iso_cm: Option<B> = None;
    for line in std::mem::take(tab) {
        if line.is_empty() {
            break;
        }
        if !TAB_LINE.is_match(&line) {
            continue;
        }
        let cols = split_byte(&line, b'\t', true);
        let col = |i: i64| {
            if i >= 0 {
                cols.get(i as usize).cloned()
            } else {
                None
            }
        };
        let iso = col(4).unwrap_or_default();
        let ac = col(5).unwrap_or_default();
        let istart = trim(&col(6).unwrap_or_default());
        if note_col == -1 {
            note_col = cols.len() as i64 - 1;
        }
        if iso_cm_col == -1 {
            if isotype_detail(o) {
                iso_cm_col = note_col - 2;
            }
            if o.euk_mode() && !o.mito_model.is_empty() {
                iso_cm_col -= 1;
            }
        }
        if iso_cm_col > -1 {
            iso_cm = col(iso_cm_col);
        }
        let note = col(note_col).unwrap_or_default();
        let has = |s: &[u8]| memchr::memmem::find(&note, s).is_some();
        let sec = memchr::memmem::find(&iso, b"SeC").is_some();
        if note_col > -1 && has(b"pseudo") {
            pseudo_ct += 1;
            *iso_ar.entry(b"Pseudo".to_vec()).or_default() += 1;
        } else if note_col > -1 && has(b"IPD") {
            mismatch_ct += 1;
        } else if iso == UNDEF_ISOTYPE {
            undet_ct += 1;
        } else if sec {
            selcys_ct += 1;
        } else if iso == b"Sup" {
            stop_sup_ct += 1;
        } else {
            trna_ct += 1;
        }
        let tag: B = if sec {
            b"SelCys".to_vec()
        } else if iso == b"Sup" {
            b"Supres".to_vec()
        } else {
            iso.clone()
        };
        *iso_ar.entry(tag.clone()).or_default() += 1;
        *ac_ar
            .entry(tag.clone())
            .or_default()
            .entry(ac.clone())
            .or_default() += 1;
        if let Some(c) = &iso_cm {
            *iso_cm_ar.entry(c.clone()).or_default() += 1;
        }
        if istart != b"0" {
            let n = split_byte(&istart, b',', false).len() as i64;
            intron_ct += n;
            *intron_ac_ar.entry(tag).or_default().entry(ac).or_default() += n;
        }
    }
    let total = trna_ct + selcys_ct + pseudo_ct + mismatch_ct + undet_ct + stop_sup_ct;
    let mut s = String::new();
    s.push_str(&format!(
        "\ntRNAs decoding Standard 20 AA:              {trna_ct}\n"
    ));
    s.push_str(&format!(
        "Selenocysteine tRNAs (TCA):                 {selcys_ct}\n"
    ));
    s.push_str(&format!(
        "Possible suppressor tRNAs (CTA,TTA,TCA):    {stop_sup_ct}\n"
    ));
    s.push_str(&format!(
        "tRNAs with undetermined/unknown isotypes:   {undet_ct}\n"
    ));
    if isotype_detail(o) {
        s.push_str(&format!(
            "tRNAs with mismatch isotypes:               {mismatch_ct}\n"
        ));
    }
    s.push_str(&format!(
        "Predicted pseudogenes:                      {pseudo_ct}\n"
    ));
    s.push_str("                                            -------\n");
    s.push_str(&format!(
        "Total tRNAs:                                {total}\n\n"
    ));
    s.push_str(&format!("tRNAs with introns:     \t{intron_ct}\n\n"));
    // `defined($intron_ac_AR{$aa}->{$ac})` autovivifies `$intron_ac_AR{$aa}`, so the hash has a
    // key for every isotype with anticodons and the closing bar is printed even with no introns
    let mut vivified = !intron_ac_ar.is_empty();
    for aa in ISOTYPES {
        for ac in ac_list(aa) {
            vivified = true;
            if let Some(n) = intron_ac_ar
                .get(aa.as_bytes())
                .and_then(|m| m.get(ac.as_bytes()))
            {
                s.push_str(&format!("| {aa}-{ac}: {n} "));
            }
        }
    }
    if vivified {
        s.push_str("|\n\n");
    }
    s.push_str("Isotype / Anticodon Counts:\n\n");
    let mut b = s.into_bytes();
    let get = |m: &HashMap<B, i64>, k: &str| m.get(k.as_bytes()).copied();
    for aa in ISOTYPES {
        let mut label = aa.to_string();
        let mut iso_count = get(&iso_ar, aa).unwrap_or(0);
        let mut iso_cm_count = get(&iso_cm_ar, aa).unwrap_or(0);
        if *aa == "Met" {
            if let Some(n) = get(&iso_ar, "iMet") {
                label = "Met/iMet".into();
                iso_count += n;
            } else if let Some(n) = get(&iso_ar, "fMet") {
                label = "Met/fMet".into();
                iso_count += n;
            }
            if let Some(n) = get(&iso_cm_ar, "iMet") {
                iso_cm_count += n;
            } else if let Some(n) = get(&iso_cm_ar, "fMet") {
                iso_cm_count += n;
            }
        } else if *aa == "Ile" {
            if let Some(n) = get(&iso_ar, "Ile2") {
                iso_count += n;
            }
            if let Some(n) = get(&iso_cm_ar, "Ile2") {
                iso_cm_count += n;
            }
        }
        let lab = ljust(label.as_bytes(), 8);
        b.extend_from_slice(&lab);
        if isotype_detail(o) {
            b.extend_from_slice(format!(": {iso_count} ({iso_cm_count})\t").as_bytes());
        } else {
            b.extend_from_slice(format!(": {iso_count}\t").as_bytes());
        }
        let acs = |k: &str, ac: &str| {
            ac_ar
                .get(k.as_bytes())
                .and_then(|m| m.get(ac.as_bytes()))
                .copied()
        };
        for ac in ac_list(aa) {
            if *ac == "&nbsp" {
                b.extend_from_slice(b"             ");
                continue;
            }
            let mut count = acs(aa, ac);
            if *aa == "Met" {
                if let Some(n) = acs("iMet", ac) {
                    count = Some(count.unwrap_or(0) + n);
                } else if let Some(n) = acs("fMet", ac) {
                    count = Some(count.unwrap_or(0) + n);
                }
            } else if *aa == "Ile"
                && let Some(n) = acs("Ile2", ac)
            {
                count = Some(count.unwrap_or(0) + n);
            }
            let c = count.map(|n| n.to_string()).unwrap_or_default();
            b.extend_from_slice(format!("{ac:>5}: {c:<6}").as_bytes());
        }
        b.push(b'\n');
    }
    b.push(b'\n');
    b
}
