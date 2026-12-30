//! The Infernal searches of tRNAscan-SE's CM.pm: the first pass, the second pass's cmsearch and
//! its decoding of each hit (anticodon, intron, isotype, pseudogene check, CCA and fMet/His
//! fixes), the truncation search and the isotype cmscan.

use std::sync::LazyLock;

use regex::bytes::Regex;

use crate::Die;
use crate::cmresult::{ArrayResults, HIT, MergeHit, tab_seq_hit_groups};
use crate::gcode::{UNDEF_ANTICODON, UNDEF_ISOTYPE};
use crate::intresult::IntResults;
use crate::perl::{fmt_nv, index, num, re, substr, substr_from, uc};
use crate::run::Run;
use crate::search::cmd;
use crate::seq::write_fasta;
use crate::trna::{B, Trna};
use crate::utils::{pad_num, rev_comp_seq, seg_overlap};

const REALLY_BIG_NUMBER: i64 = 1_000_000_000;

static ANTILOOP: LazyLock<Regex> =
    LazyLock::new(|| re(r"^([>.]+<[<.]+>[>.]*)>([.]{4,})<+.+[>.]+<[<.]+"));
static TRUNC_START: LazyLock<Regex> = LazyLock::new(|| re(r"^<\[(\d+)\]\*"));
static TRUNC_END: LazyLock<Regex> = LazyLock::new(|| re(r"\*\[(\d+)\]>\z"));
static ISO_PREFIX: LazyLock<Regex> = LazyLock::new(|| re(r"^(?:arch|euk|bact)-(\S+)"));
static DB_NAME: LazyLock<Regex> = LazyLock::new(|| re(r"^NAME\s+(\S+)"));

pub(crate) fn cat(parts: &[&[u8]]) -> B {
    parts.concat()
}

pub(crate) fn len(s: &[u8]) -> i64 {
    s.len() as i64
}

/// `$x =~ /[acgtn][ACGTN]/` and the like: does `pat` (a list of byte classes) occur in `s`?
fn has_run(s: &[u8], pat: &[fn(u8) -> bool]) -> bool {
    s.windows(pat.len())
        .any(|w| w.iter().zip(pat).all(|(&c, f)| f(c)))
}

fn lower_base(c: u8) -> bool {
    matches!(c, b'a' | b'c' | b'g' | b't' | b'n')
}

fn upper_base(c: u8) -> bool {
    matches!(c, b'A' | b'C' | b'G' | b'T' | b'N')
}

/// The fields of a merged hit line as `get_next_cmsearch_hit` sets them; returns the model line
/// (column 8).
fn hit_to_trna(h: &MergeHit, t: &mut Trna) -> B {
    t.clear();
    let c = h.columns();
    let col = |i: usize| c.get(i).cloned().unwrap_or_default();
    t.seqname = col(0);
    t.score = col(4);
    if col(3) == b"+" {
        t.start = num(&col(1)) as i64;
        t.end = num(&col(2)) as i64;
    } else {
        t.start = num(&col(2)) as i64;
        t.end = num(&col(1)) as i64;
    }
    t.strand = col(3);
    t.trunc = col(5);
    t.ss = col(6);
    t.seq = col(7);
    t.model = col(10);
    t.hit_source = b"Inf".to_vec();
    col(8)
}

/// `get_next_cmsearch_hit` over the merged hits: the next one into `t` (cleared, with an empty
/// name, at the end).
pub(crate) fn next_hit(hits: &[MergeHit], i: &mut usize, t: &mut Trna) -> B {
    match hits.get(*i) {
        Some(h) => {
            *i += 1;
            hit_to_trna(h, t)
        }
        None => {
            t.clear();
            B::new()
        }
    }
}

/// `find_anticodon`: (anticodon, loop start, loop end, anticodon position), setting the category
/// when it cannot be found.
pub fn find_anticodon(t: &mut Trna) -> (B, i64, i64, i64) {
    let undef = (UNDEF_ANTICODON.to_vec(), -1, -1, -1);
    let (mut li, mut ll) = (0i64, 0i64);
    if let Some(c) = ANTILOOP.captures(&t.ss) {
        li = c[1].len() as i64 + 1;
        ll = c[2].len() as i64;
    }
    if li != 0 && ll != 0 {
        let le = li + ll - 1;
        let loop_seq: B = substr(&t.seq, li, ll)
            .iter()
            .copied()
            .filter(|&c| c != b'-' && !c.is_ascii_lowercase())
            .collect();
        if loop_seq.len() < 5 || loop_seq.len().is_multiple_of(2) {
            return undef;
        }
        let ac_index = (len(&loop_seq) - 3) / 2;
        let ac = substr(&loop_seq, ac_index, 3).to_vec();
        let verify = substr(&t.seq, ac_index + li, 3);
        if verify != ac.as_slice() {
            t.category = b"undetermined_ac".to_vec();
            return undef;
        }
        (ac, li, le, ac_index + li + 1)
    } else {
        t.category = b"undetermined_ac".to_vec();
        undef
    }
}

impl Run {
    fn intron_re(&mut self) -> Regex {
        if self.intron_re.is_none() {
            let n = String::from_utf8_lossy(&self.cm.min_intron_length).into_owned();
            self.intron_re = Some(re(&format!(r"^(.*[^a-z]+)([a-z]{{{n},}})[^a-z]+")));
        }
        self.intron_re.clone().unwrap()
    }

    /// `find_intron`: the intron and its 1-based start and end in the tRNA, if there is one.
    pub fn find_intron(&mut self, seq: &[u8], li: i64, le: i64) -> Option<(B, i64, i64)> {
        if li == -1 {
            return None;
        }
        let loop_seq = substr(seq, li, le - li + 1).to_vec();
        let r = self.intron_re();
        let c = r.captures(&loop_seq)?;
        let intron = c[2].to_vec();
        let tmp = substr(seq, 0, le + 1);
        let is = index(tmp, &intron, 0) + 1;
        let ie = len(&intron) + is - 1;
        Some((intron, is, ie))
    }

    /// `exec_cmsearch`: the report, or None after logging the failure.
    #[allow(clippy::too_many_arguments)]
    pub fn exec_cmsearch(
        &mut self,
        cm_file: Option<&[u8]>,
        flag: i32,
        tmp_name: &[u8],
        fasta: &[u8],
        seq_name: &[u8],
        out_name: &[u8],
        score_cutoff: &[u8],
    ) -> Option<B> {
        let c = cmd(
            flag,
            &self.cm.infernal_fp_cutoff,
            &self.cm.bhb_cm_cutoff,
            Some(score_cutoff),
            self.cm.infernal_thread,
        );
        let line = cat(&[
            &self.cm.cmsearch_bin,
            b" ",
            c.text.as_bytes(),
            b" ",
            cm_file.unwrap_or(b""),
            b" ",
            tmp_name,
            b" > ",
            out_name,
        ]);
        self.log.broadcast(&mut self.io, &line);
        let t0 = std::time::Instant::now();
        let r = match cm_file {
            Some(f) => self.engine.cmsearch(f, &c, fasta, tmp_name),
            None => Err(b"\nError: no covariance model file\n\n".to_vec()),
        };
        let key = format!(
            "cmsearch {} {}",
            c.text,
            String::from_utf8_lossy(cm_file.unwrap_or(b""))
                .rsplit('/')
                .next()
                .unwrap_or("")
        );
        let e = self.prof.entry(key).or_default();
        e.0 += t0.elapsed().as_secs_f64();
        e.1 += 1;
        match r {
            Ok(t) => Some(t),
            Err(stderr) => {
                self.io.err(&stderr);
                let m = cat(&[
                    b"Infernal cmsearch cannot be completed successfully for ",
                    seq_name,
                    b". ",
                    &line,
                    b" (Exit Code: 256 ",
                    crate::perl::errno_text().as_bytes(),
                    b")",
                ]);
                self.log.error(&mut self.io, &m);
                None
            }
        }
    }

    /// `exec_cmscan` (`--tblout` only: the report itself is not read): the table, or None after
    /// logging the failure.
    pub fn exec_cmscan(
        &mut self,
        db: &[u8],
        flag: i32,
        fasta: &[u8],
        seq_name: &[u8],
        out_name: &[u8],
        tab_name: &[u8],
    ) -> Option<B> {
        let c = cmd(
            flag,
            &self.cm.infernal_fp_cutoff,
            &self.cm.bhb_cm_cutoff,
            None,
            self.cm.infernal_thread,
        );
        let tmp_name = self.conf.gets("tmp_trnaseq_file");
        let line = cat(&[
            &self.cm.cmscan_bin,
            b" ",
            c.text.as_bytes(),
            b" --fmt 2 --tblout ",
            tab_name,
            b" -o ",
            out_name,
            b" ",
            db,
            b" ",
            &tmp_name,
        ]);
        self.log.broadcast(&mut self.io, &line);
        let t0 = std::time::Instant::now();
        let r = self.engine.cmscan_tblout(db, &c, fasta, &tmp_name);
        let key = format!(
            "cmscan {} {}",
            c.text,
            String::from_utf8_lossy(db).rsplit('/').next().unwrap_or("")
        );
        let e = self.prof.entry(key).or_default();
        e.0 += t0.elapsed().as_secs_f64();
        e.1 += 1;
        match r {
            Ok(t) => Some(t),
            Err(stderr) => {
                self.io.err(&stderr);
                let m = cat(&[
                    b"Infernal cmscan cannot be completed successfully for ",
                    seq_name,
                    b". ",
                    &line,
                    b" (Exit Code: 256 ",
                    crate::perl::errno_text().as_bytes(),
                    b")",
                ]);
                self.log.error(&mut self.io, &m);
                None
            }
        }
    }

    pub(crate) fn temp_file(&self, a: &[u8], b: &[u8], c: &[u8]) -> B {
        let mut v = self.temp_name("");
        v.extend_from_slice(a);
        v.extend_from_slice(b);
        v.extend_from_slice(c);
        v
    }

    /// `first_pass_scan` (`run_first_pass_cmsearch`, `process_fp_cmsearch_hits`)
    pub fn first_pass_scan(&mut self, start_index: i64, seq_name: &[u8], fa: B) {
        let mut arr = ArrayResults::default();
        let tmp_name = self.conf.gets("tmp_fa");
        let cutoff = self.cm.infernal_fp_cutoff.clone();
        let cms: Vec<(B, B)> = self
            .cm
            .main_cm_file_path
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();
        for (k, path) in cms {
            let out = self.temp_file(b"_fp_cm_", &k, b".out");
            match self.exec_cmsearch(Some(&path), 3, &tmp_name, &fa, seq_name, &out, &cutoff) {
                Some(text) => {
                    let i = arr.add_file(text, &k);
                    arr.merge_result_file(i, 0);
                }
                None => {
                    self.log
                        .error(&mut self.io, b"Fail to run infernal for first pass scan");
                    return;
                }
            }
        }
        let hits = arr.merge_hits(true);
        let count = arr.count() as i64;
        let mut i: i64 = 0;
        for (ct, h) in hits.iter().enumerate() {
            let ct = ct as i64 + 1;
            let c = h.columns();
            let col = |i: usize| c.get(i).cloned().unwrap_or_default();
            let mut t = Trna::new();
            t.seqname = col(0);
            t.score = col(4);
            let (a, b) = (num(&col(1)) as i64, num(&col(2)) as i64);
            if col(3) == b"+" {
                t.start = a + start_index;
                t.end = b + start_index;
            } else {
                t.start = b + start_index;
                t.end = a + start_index;
            }
            t.strand = col(3);
            t.isotype = b"???".to_vec();
            t.anticodon = b"???".to_vec();
            t.ss = col(5);
            t.seq = col(6);
            t.model = col(10);
            t.position = if t.start < t.end {
                t.start
            } else {
                REALLY_BIG_NUMBER - t.start + 1
            };
            t.hit_source = b"0".to_vec();
            let merged = (ct < 3 || ct > count - 3) && self.merge_repeat_hit(&t);
            if !merged {
                i = (i - 10).max(0);
                while (i as usize) < self.fp_trnas.len()
                    && self.fp_trnas[i as usize].position < t.position
                {
                    i += 1;
                }
                self.fp_trnas.insert(i as usize, t);
                self.stats.trnatotal += 1;
            }
        }
    }

    /// `merge_repeat_hit`
    fn merge_repeat_hit(&mut self, t: &Trna) -> bool {
        let n = self.fp_trnas.len();
        for i in 0..n {
            if t.strand == b"+" {
                let e = &self.fp_trnas[i];
                if e.strand == b"+" && seg_overlap(t.start, t.end, e.start, e.end, 0) {
                    let e = &mut self.fp_trnas[i];
                    e.start = t.start.min(e.start);
                    e.end = t.end.max(e.end);
                    e.isotype = t.isotype.clone();
                    e.score = t.score.clone();
                    if i != n - 1
                        && self.fp_trnas[i + 1].strand == b"+"
                        && self.fp_trnas[i].end >= self.fp_trnas[i + 1].start
                    {
                        let next_end = self.fp_trnas[i + 1].end;
                        let e = &mut self.fp_trnas[i];
                        e.end = e.end.max(next_end);
                        self.fp_trnas.remove(i + 1);
                        self.stats.trnatotal -= 1;
                    }
                    return true;
                }
            } else {
                let e = &self.fp_trnas[i];
                if e.strand == b"-" && seg_overlap(t.end, t.start, e.end, e.start, 0) {
                    let e = &mut self.fp_trnas[i];
                    e.start = t.start.max(e.start);
                    e.end = t.end.min(e.end);
                    e.isotype = t.isotype.clone();
                    e.score = t.score.clone();
                    if i != n - 1 && self.fp_trnas[i].end <= self.fp_trnas[i + 1].start {
                        let next_end = self.fp_trnas[i + 1].end;
                        let e = &mut self.fp_trnas[i];
                        e.end = e.end.min(next_end);
                        self.fp_trnas.remove(i + 1);
                        self.stats.trnatotal -= 1;
                    }
                    return true;
                }
            }
        }
        false
    }

    /// `run_cmsearch`: the merged hits of the main models on `tmp_trnaseq_file`, or None if a
    /// search failed.
    pub(crate) fn run_cmsearch(
        &mut self,
        seq_name: &[u8],
        merge_range: i64,
    ) -> Option<Vec<MergeHit>> {
        let fp = self.opts.tscan_mode || self.opts.eufind_mode || self.opts.infernal_fp;
        let flag = match (fp, self.opts.hmm_filter) {
            (true, false) => 0,
            (true, true) => 2,
            (false, false) => 4,
            (false, true) => 1,
        };
        let cutoff = self.cm.cm_cutoff.clone();
        let tmp_name = self.conf.gets("tmp_trnaseq_file");
        let fasta = self.tmp_trnaseq.clone();
        let mut arr = ArrayResults::default();
        let cms: Vec<(B, B)> = self
            .cm
            .main_cm_file_path
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();
        for (k, path) in cms {
            let out = self.temp_file(b"_cm_", &k, b".out");
            let text = self.exec_cmsearch(
                Some(&path),
                flag,
                &tmp_name,
                &fasta,
                seq_name,
                &out,
                &cutoff,
            )?;
            let i = arr.add_file(text, &k);
            arr.merge_result_file(i, merge_range);
        }
        Some(arr.merge_hits(true))
    }

    fn cca_rules(&self) -> bool {
        let d = self
            .cm
            .main_cm_file_path
            .get(&b"Domain"[..])
            .map(|v| v.as_slice())
            .unwrap_or(b"");
        d != self.conf.sub("cm", "eukaryota").unwrap_or(b"")
            && d != self.conf.sub("cm", "general").unwrap_or(b"")
    }

    /// `analyze_with_cmsearch`: the second pass of the candidates of one sequence; the number of
    /// tRNAs confirmed.
    pub fn analyze_with_cmsearch(
        &mut self,
        seqinfo_flag: bool,
        seq_ct: usize,
        seq_name: &[u8],
        curseq: &mut i64,
    ) -> Result<i64, Die> {
        let mut confirmed = 0i64;
        let Some(hits) = self.run_cmsearch(seq_name, 0) else {
            let m = cat(&[b"Fail to run infernal for ", seq_name]);
            self.log.error(&mut self.io, &m);
            return Ok(0);
        };
        let cca = self.cca_rules();
        let mut hi = 0usize;
        let mut cm = Trna::new();
        let mut prescan = Trna::new();
        let mut trna_desc = B::new();
        let mut cms_hit_count = 0i64;
        self.fp_result.reset_current_seq();
        self.next_candidate(seqinfo_flag, seq_ct, &mut prescan);
        self.fp_result.open_flanking_read();
        self.fp_result.read_trna_flanking(&mut prescan);
        next_hit(&hits, &mut hi, &mut cm);
        while !cm.seqname.is_empty() {
            let mut over_cutoff = 0;
            loop {
                let target = cat(&[&prescan.seqname, b".t", &pad_num(prescan.id, 6)]);
                if cm.seqname.is_empty() || cm.seqname != target {
                    break;
                }
                let mut rescore = false;
                cms_hit_count += 1;
                if !prescan.hit_source.is_empty() {
                    cm.hit_source = prescan.hit_source.clone();
                }
                let subseq_start = cm.start;
                let mut subseq_end = cm.end;
                if self.opts.infernal_fp {
                    cm.strand = prescan.strand.clone();
                    if prescan.strand == b"+" {
                        cm.start += prescan.start - 1;
                        cm.end += prescan.start - 1;
                    } else if prescan.start > prescan.end {
                        cm.start = prescan.start - cm.start + 1;
                        cm.end = prescan.start - cm.end + 1;
                    } else {
                        cm.start = prescan.end - cm.start + 1;
                        cm.end = prescan.end - cm.end + 1;
                    }
                } else {
                    cm.start += prescan.start - 1;
                    cm.end += prescan.start - 1;
                }
                if num(&cm.score) < num(&self.cm.cm_cutoff) {
                    let l = cat(&[
                        b"Low cmsearch score for ",
                        &prescan.trnascan_id,
                        format!(".{cms_hit_count}: ").as_bytes(),
                        &cm.score,
                    ]);
                    self.log.broadcast(&mut self.io, &l);
                    trna_desc.extend_from_slice(
                        format!(
                            "(CMSearch Hit#{cms_hit_count}: {}-{}, Sc: ",
                            cm.start, cm.end
                        )
                        .as_bytes(),
                    );
                    trna_desc.extend_from_slice(&cm.score);
                    trna_desc.extend_from_slice(
                        format!(",  Len: {}) ", (cm.start - cm.end).abs() + 1).as_bytes(),
                    );
                } else {
                    over_cutoff += 1;
                    *curseq += 1;
                    cm.id = *curseq;
                    cm.seqname = prescan.seqname.clone();
                    let sc = cm.score.clone();
                    cm.set_domain_model(b"infernal", &sc);
                    if cm.strand == b"-" {
                        std::mem::swap(&mut cm.start, &mut cm.end);
                    }
                    let plus = cm.strand == b"+";
                    if len(&prescan.seq) >= subseq_end + 2
                        && uc(substr(&prescan.seq, subseq_end, 3)) == b"CCA"
                        && substr_from(&cm.ss, len(&cm.ss) - 4) != b"...."
                        && cca
                    {
                        subseq_end += 3;
                        if plus {
                            cm.end += 3;
                        } else {
                            cm.start -= 3;
                        }
                        cm.seq.extend_from_slice(b"CCA");
                        cm.ss.extend_from_slice(b"...");
                        rescore = true;
                    }
                    let last3 = uc(substr_from(&cm.seq, len(&cm.seq) - 3));
                    let ss4 = substr_from(&cm.ss, len(&cm.ss) - 4).to_vec();
                    let ss6 = substr_from(&cm.ss, len(&cm.ss) - 6).to_vec();
                    let ss7 = substr_from(&cm.ss, len(&cm.ss) - 7).to_vec();
                    let s2 = substr(&cm.seq, len(&cm.seq) - 5, 2).to_vec();
                    let s3 = substr(&cm.seq, len(&cm.seq) - 6, 3).to_vec();
                    let c1 = ss6 == b"<....." && has_run(&s2, &[lower_base, upper_base]);
                    let c2 =
                        ss7 == b"<......" && has_run(&s3, &[upper_base, lower_base, upper_base]);
                    let c3 =
                        ss7 == b"<......" && has_run(&s3, &[lower_base, lower_base, upper_base]);
                    if last3 != b"CCA" && ss4 == b"...." && cca {
                        subseq_end -= 3;
                        if plus {
                            cm.end -= 3;
                        } else {
                            cm.start += 3;
                        }
                        cm.seq = substr(&cm.seq, 0, len(&cm.seq) - 3).to_vec();
                        cm.ss = substr(&cm.ss, 0, len(&cm.ss) - 3).to_vec();
                        rescore = true;
                    } else if last3 == b"CCA" && (c1 || c2 || c3) && cca {
                        let trim = if c3 { 5 } else { 4 };
                        subseq_end -= trim;
                        if plus {
                            cm.end -= trim;
                        } else {
                            cm.start += trim;
                        }
                        cm.seq = substr(&cm.seq, 0, len(&cm.seq) - trim).to_vec();
                        let l = len(&cm.seq);
                        cm.seq = cat(&[substr(&cm.seq, 0, l - 1), &uc(substr(&cm.seq, l - 1, 1))]);
                        cm.ss = substr(&cm.ss, 0, len(&cm.ss) - trim).to_vec();
                        rescore = true;
                    }
                    if rescore {
                        let id = prescan.trnascan_id.clone();
                        self.rescore_trna(&mut cm, &id);
                    }
                    cm.upstream = prescan.upstream.clone();
                    cm.downstream = prescan.downstream.clone();
                    if subseq_start > 1 {
                        cm.upstream
                            .extend_from_slice(substr(&prescan.seq, 0, subseq_start - 1));
                    }
                    if subseq_end < prescan.len() {
                        cm.downstream =
                            cat(&[substr_from(&prescan.seq, subseq_end), &cm.downstream]);
                    }
                    if !self.opts.tscan_mode && !self.opts.eufind_mode && !self.opts.infernal_fp {
                        let ul = num(&self.conf.gets("upstream_len")) as i64;
                        let dl = num(&self.conf.gets("downstream_len")) as i64;
                        cm.upstream =
                            substr_from(&cm.upstream, (len(&cm.upstream) - ul).max(0)).to_vec();
                        cm.downstream =
                            substr(&cm.downstream, 0, len(&cm.downstream).min(dl)).to_vec();
                    }
                    let cm_file = self.cm.main_cm_file_path.get(&cm.model).cloned();
                    self.decode_trna_properties(&mut cm, &prescan, cm_file.as_deref())?;
                    cm.trnascan_id = cat(&[
                        &cm.seqname,
                        format!(".tRNA{}-", *curseq).as_bytes(),
                        &cm.isotype,
                        &cm.anticodon,
                    ]);
                    cm.src_seqlen = prescan.src_seqlen;
                    cm.src_seqid = cm.seqname.clone();
                    cm.ordered_seqname = num(&prescan.src_seqid) as i64;
                    cm.set_default_scores();
                    self.fix_fmet(&mut cm);
                    self.fix_his(&mut cm);
                    cm.set_mature_trna();
                    confirmed += 1;
                    self.sp().write_trna(&cm);
                }
                next_hit(&hits, &mut hi, &mut cm);
            }
            if over_cutoff == 0 {
                if !self.opts.results_to_stdout
                    && (self.opts.eufind_mode || self.opts.tscan_mode || self.opts.use_prev_ts_run)
                {
                    let l = cat(&[
                        b"CMSearch score(s) below cutoff for ",
                        &prescan.trnascan_id,
                        b". Skipping...",
                    ]);
                    self.log.broadcast(&mut self.io, &l);
                }
                if self.opts.save_falsepos {
                    let desc = cat(&[
                        format!(
                            "(Fp Hit: {}-{}, {} bp, Src: ",
                            prescan.start,
                            prescan.end,
                            (prescan.start - prescan.end).abs() + 1
                        )
                        .as_bytes(),
                        &prescan.hit_source,
                        b") ",
                        &trna_desc,
                    ]);
                    self.stats.fpos_base_ct += len(&prescan.seq);
                    let mut fa = B::new();
                    write_fasta(&mut fa, &prescan.trnascan_id, &desc, &prescan.seq);
                    let f = self.opts.falsepos_file.clone();
                    self.io.append_once(&f, &fa)?;
                }
            }
            self.next_candidate(seqinfo_flag, seq_ct, &mut prescan);
            self.fp_result.read_trna_flanking(&mut prescan);
            if prescan.seqname.is_empty() {
                // tRNAscan-SE loops forever on a hit that matches no candidate
                break;
            }
        }
        Ok(confirmed)
    }

    /// `decode_tRNA_properties`
    pub(crate) fn decode_trna_properties(
        &mut self,
        t: &mut Trna,
        prescan: &Trna,
        cm_file: Option<&[u8]>,
    ) -> Result<(), Die> {
        let (ac, li, le, aci) = find_anticodon(t);
        t.anticodon = ac.clone();
        t.add_ac_pos(aci, aci + 2);
        if ac == UNDEF_ANTICODON || t.seq == b"Error" {
            t.anticodon = UNDEF_ANTICODON.to_vec();
            t.isotype = UNDEF_ISOTYPE.to_vec();
            if self.opts.save_odd_struct {
                let b = cat(&[
                    &prescan.trnascan_id,
                    format!(" ({}-{}):\n", t.start, t.end).as_bytes(),
                    &t.seq,
                    b"\n",
                    &t.ss,
                    b"\n\n",
                ]);
                let f = self.opts.odd_struct_file.clone();
                if let Err(mut d) = self.io.append_once(&f, &b) {
                    d.msg = cat(&[
                        b"FATAL: Can't open ",
                        &f,
                        b" to save seconary structures\n\n",
                    ]);
                    return Err(d);
                }
            }
        } else {
            if let Some((intron, is, ie)) = self.find_intron(&t.seq.clone(), li, le) {
                let (s, e) = if t.strand == b"+" {
                    (is + t.start - 1, ie + t.start - 1)
                } else {
                    (t.end - ie + 1, t.end - is + 1)
                };
                t.add_intron(is, ie, s, e, b"CI", &intron);
            }
            t.isotype = self
                .gc
                .trna_type(
                    &t.anticodon,
                    cm_file.unwrap_or(b""),
                    &self.cm.pselc_cm_file_path,
                    &self.cm.eselc_cm_file_path,
                    &t.model,
                )
                .unwrap_or_default();
            if ac != b"TCA" && t.isotype == b"SeC" {
                t.anticodon = UNDEF_ANTICODON.to_vec();
                t.isotype = UNDEF_ISOTYPE.to_vec();
            }
        }
        self.tmp_trnaseq.clear();
        crate::perl::errno_opened();
        write_fasta(&mut self.tmp_trnaseq, &prescan.trnascan_id, b"", &t.seq);
        if t.model != b"SeC"
            && self.is_pseudo_gene(t, &prescan.trnascan_id)
            && !self.cm.skip_pseudo_filter
        {
            t.pseudo = 1;
        }
        Ok(())
    }

    /// `is_pseudo_gene` (Infernal): runs the no-secondary-structure model when the score is low
    /// (or -H asks for the scores).
    pub(crate) fn is_pseudo_gene(&mut self, t: &mut Trna, prescan_id: &[u8]) -> bool {
        let min = num(&self.cm.min_cmsearch_pseudo_filter_score);
        if (num(&t.score) >= min || self.cm.skip_pseudo_filter) && !self.cm.get_hmm_score {
            return false;
        }
        let ns_cm = self.cm.main_ns_cm_file_path.get(&t.model).cloned();
        let out = self.temp_name("_cm_hmm.out");
        let (hmm, _, _, _) = self.cmsearch_scoring(prescan_id, ns_cm.as_deref(), &out);
        let score = t
            .domain_model(b"infernal")
            .map(|d| d.score)
            .unwrap_or_default();
        let ss = num(&score) - num(&hmm);
        let ss_b = fmt_nv(ss).into_bytes();
        t.update_domain_model(b"infernal", &score, &score, &hmm, &ss_b);
        (ss < num(&self.cm.min_ss_score) || num(&hmm) < num(&self.cm.min_hmm_score))
            && num(&score) < min
    }

    /// `cmsearch_scoring`: the best hit's score, start and end, and the number of hits, of the
    /// model on `tmp_trnaseq_file` (score 0 if the search fails or finds nothing).
    fn cmsearch_scoring(
        &mut self,
        seq_name: &[u8],
        cm_file: Option<&[u8]>,
        out: &[u8],
    ) -> (B, B, B, i64) {
        let flag = if self.opts.arch_mode() || self.opts.bact_mode() {
            7
        } else {
            0
        };
        let tmp_name = self.conf.gets("tmp_trnaseq_file");
        let fasta = self.tmp_trnaseq.clone();
        let Some(text) = self.exec_cmsearch(cm_file, flag, &tmp_name, &fasta, seq_name, out, b"0")
        else {
            return (b"0".to_vec(), B::new(), B::new(), 0);
        };
        let mut best: B = b"0".to_vec();
        let (mut bs, mut be) = (B::new(), B::new());
        let mut ct = 0;
        for line in text.split(|&c| c == b'\n') {
            if let Some(c) = HIT.captures(line) {
                ct += 1;
                if num(&c[2]) > num(&best) {
                    best = c[2].to_vec();
                    bs = c[5].to_vec();
                    be = c[6].to_vec();
                }
            }
        }
        (best, bs, be, ct)
    }

    /// `rescore_tRNA`: the Infernal score of the tRNA's (changed) sequence.
    fn rescore_trna(&mut self, t: &mut Trna, prescan_id: &[u8]) {
        self.tmp_trnaseq.clear();
        crate::perl::errno_opened();
        let name = cat(&[&t.seqname, b".trna", &pad_num(t.id, 6)]);
        write_fasta(&mut self.tmp_trnaseq, &name, &t.seqname, &t.seq);
        let cm_file = self.cm.main_cm_file_path.get(&t.model).cloned();
        let out = self.temp_name("_cm_rescore.out");
        let (hit, _, _, _) = self.cmsearch_scoring(prescan_id, cm_file.as_deref(), &out);
        t.update_domain_model(b"infernal", &hit, &hit, b"0", b"0");
    }

    /// `fix_fMet`
    fn fix_fmet(&mut self, t: &mut Trna) {
        let inf = t
            .domain_model(b"infernal")
            .map(|d| d.score)
            .unwrap_or_default();
        if !(num(&inf) > 40.0 && t.isotype == b"Met" && self.opts.bact_mode()) {
            return;
        }
        let mut rescore = false;
        let cca_end = substr_from(&t.seq, len(&t.seq) - 3) == b"CCA"
            && substr_from(&t.ss, len(&t.ss) - 5) == b".....";
        let stem_end = substr_from(&t.ss, len(&t.ss) - 5) == b"<<<..";
        if cca_end || stem_end {
            if substr(&t.ss, 0, 1) != b"." {
                if (t.strand == b"+" && t.start > 1) || (t.strand == b"-" && t.end < t.src_seqlen) {
                    let ul = len(&t.upstream);
                    t.seq = cat(&[substr_from(&t.upstream, ul - 1), &t.seq]);
                    t.upstream = substr(&t.upstream, 0, ul - 1).to_vec();
                    t.ss = cat(&[b".", &t.ss]);
                    if t.strand == b"+" {
                        t.start -= 1;
                    } else {
                        t.end += 1;
                    }
                    if let Some(a) = t.ac_pos.first() {
                        let mut a = a.borrow_mut();
                        a.rel_start += 1;
                        a.rel_end += 1;
                    }
                    rescore = true;
                }
            } else if substr(&t.ss, 0, 4) == b".>.>" && substr(&t.seq, 0, 2) == b"CG" {
                let mut pos71 = B::new();
                if cca_end {
                    pos71 = substr(&t.seq, len(&t.ss) - 6, 1).to_vec();
                } else if stem_end {
                    pos71 = substr(&t.seq, len(&t.ss) - 3, 1).to_vec();
                }
                if rev_comp_seq(&uc(&pos71)) == uc(substr(&t.seq, 2, 1)) {
                    t.seq = cat(&[
                        substr(&t.seq, 1, 1),
                        &uc(substr(&t.seq, 2, 1)),
                        substr_from(&t.seq, 3),
                    ]);
                    t.ss = cat(&[substr(&t.ss, 0, 2), substr_from(&t.ss, 3)]);
                    if t.strand == b"+" {
                        t.start += 1;
                    } else {
                        t.end -= 1;
                    }
                    if let Some(a) = t.ac_pos.first() {
                        let mut a = a.borrow_mut();
                        a.rel_start -= 1;
                        a.rel_end -= 1;
                    }
                    rescore = true;
                }
            }
        }
        if rescore {
            let id = t.trnascan_id.clone();
            self.rescore_trna(t, &id);
        }
    }

    /// `fix_His`
    fn fix_his(&mut self, t: &mut Trna) {
        let inf = t
            .domain_model(b"infernal")
            .map(|d| d.score)
            .unwrap_or_default();
        if !(num(&inf) > 35.0 && t.isotype == b"His" && self.opts.arch_mode()) {
            return;
        }
        let (mut pos5, mut pos68, mut mid) = (B::new(), B::new(), B::new());
        let (sl, ssl) = (len(&t.seq), len(&t.ss));
        if substr(&t.ss, 0, 9) == b">>>>.>>>." && substr_from(&t.ss, ssl - 9) == b"<<<.<<<<." {
            pos5 = uc(substr(&t.seq, 4, 1));
            pos68 = uc(substr(&t.seq, sl - 6, 1));
            mid = substr(&t.seq, 5, sl - 11).to_vec();
        }
        let pair = matches!(
            (pos5.as_slice(), pos68.as_slice()),
            (b"A", b"T") | (b"T", b"A") | (b"G", b"C") | (b"C", b"G") | (b"G", b"T") | (b"T", b"G")
        );
        if pair {
            t.upstream.extend_from_slice(substr(&t.seq, 0, 1));
            t.downstream = cat(&[substr_from(&t.seq, sl - 1), &t.downstream]);
            t.seq = cat(&[
                substr(&t.seq, 1, 3),
                &pos5,
                &mid,
                &pos68,
                substr(&t.seq, sl - 5, 4),
            ]);
            t.ss = cat(&[
                substr(&t.ss, 1, 3),
                b">",
                substr(&t.ss, 5, ssl - 11),
                b"<",
                substr(&t.ss, ssl - 5, 3),
                b".",
            ]);
            t.start += 1;
            t.end -= 1;
            for a in &t.ac_pos {
                let mut a = a.borrow_mut();
                a.rel_start -= 1;
                a.rel_end -= 1;
            }
            let id = t.trnascan_id.clone();
            self.rescore_trna(t, &id);
        }
    }

    /// `write_tRNAs`: the tRNAs of `sp` (of `model` only, unless empty) as FASTA, named
    /// SEQ.tNNNNNN; and their number.
    pub fn write_trnas(sp: &IntResults, mat_seq: bool, model: &[u8]) -> (B, usize) {
        let mut out = B::new();
        let mut count = 0;
        let mut t = Trna::new();
        for i in &sp.indexes {
            sp.get_trna(i.pos, &mut t);
            if model.is_empty() || t.model == model {
                let seq = if mat_seq { &t.mat_seq } else { &t.seq };
                let name = cat(&[&t.seqname, b".t", &pad_num(t.id, 6)]);
                write_fasta(&mut out, &name, b"", seq);
                count += 1;
            }
        }
        (out, count)
    }

    /// `truncated_tRNA_search`: labels the tRNAs that the models find truncated; the results
    /// then stand in for the second pass's.
    pub fn truncated_trna_search(&mut self, seq_name: &[u8]) -> Result<(), Die> {
        let mut arr = ArrayResults::default();
        let cutoff = self.cm.cm_cutoff.clone();
        let tmp_name = self.conf.gets("tmp_trnaseq_file");
        let cms: Vec<(B, B)> = self
            .cm
            .main_cm_file_path
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();
        for (k, path) in cms {
            let (fa, count) = Run::write_trnas(&self.sp_int, true, &k);
            self.tmp_trnaseq = fa;
            crate::perl::errno_opened();
            if count > 0 {
                let out = self.temp_file(b"_trunc_cm_", &k, b".out");
                let fasta = self.tmp_trnaseq.clone();
                let Some(text) =
                    self.exec_cmsearch(Some(&path), 6, &tmp_name, &fasta, seq_name, &out, &cutoff)
                else {
                    return Ok(());
                };
                let i = arr.add_file(text, &k);
                arr.merge_result_file(i, 0);
            }
        }
        let hits = arr.merge_hits(false);
        let mut hi = 0usize;
        let mut cm = Trna::new();
        let mut t = Trna::new();
        self.sp_trunc = IntResults {
            file_name: self.opts.truncated_int_result_file.clone(),
            ..IntResults::default()
        };
        self.sp_trunc.open_write();
        let mut cm_model = next_hit(&hits, &mut hi, &mut cm);
        let positions: Vec<usize> = self.sp_int.indexes.iter().map(|i| i.pos).collect();
        for pos in positions {
            self.sp_int.get_trna(pos, &mut t);
            let target = cat(&[&t.seqname, b".t", &pad_num(t.id, 6)]);
            if !cm.seqname.is_empty() && cm.seqname == target {
                t.trunc = self.check_truncation(&t, &cm, &cm_model);
                cm_model = next_hit(&hits, &mut hi, &mut cm);
            }
            self.sp_trunc.write_trna(&t);
        }
        self.sp_int.clear_index();
        self.use_trunc = true;
        Ok(())
    }

    /// `check_truncation`
    fn check_truncation(&self, t: &Trna, hit: &Trna, model: &[u8]) -> B {
        let mut label = B::new();
        if hit.trunc.is_empty() || hit.trunc == b"no" {
            return label;
        }
        let five = index(&hit.trunc, b"5'", 0) > -1;
        if five && let Some(c) = TRUNC_START.captures(model) {
            label = cat(&[b"trunc_start:", &c[1]]);
        }
        if index(&hit.trunc, b"3'", 0) > -1
            && let Some(c) = TRUNC_END.captures(model)
        {
            let diff = c[1].to_vec();
            let not_cca = uc(substr_from(&t.mat_seq, len(&t.mat_seq) - 3)) != b"CCA";
            if num(&diff) <= 3.0 && ((not_cca && !five) || five) && self.cca_rules() {
            } else {
                if !label.is_empty() {
                    label.push(b',');
                }
                label.extend_from_slice(b"trunc_end:");
                label.extend_from_slice(&diff);
            }
        }
        label
    }

    /// `isotype_cmsearch`: the scores of each tRNA against the isotype models.
    pub fn isotype_cmsearch(&mut self) -> Result<(), Die> {
        let (fa, _) = Run::write_trnas(self.sp_ref(), true, b"");
        self.tmp_trnaseq = fa;
        crate::perl::errno_opened();
        let mut text = b"\n".to_vec();
        let mut seqname = B::new();
        let mut t = Trna::new();
        let sp = self.sp_ref();
        for i in &sp.indexes {
            sp.get_trna(i.pos, &mut t);
            seqname = t.seqname.clone();
            text.extend_from_slice(&cat(&[&t.seqname, b".t", &pad_num(t.id, 6), b"\n"]));
        }
        self.iso_int.text = text;
        let db = self.cm.isotype_cm_db_file_path.clone();
        self.scan_isotype_cm(&db, false, &seqname)?;
        if self.opts.euk_mode() && !self.opts.mito_model.is_empty() {
            let db = self.cm.mito_isotype_cm_db_file_path.clone();
            self.scan_isotype_cm(&db, true, &seqname)?;
        }
        Ok(())
    }

    /// `get_models_from_db`: the names of the models of a CM file, sorted.
    pub fn models_from_db(db: &[u8]) -> Result<Vec<B>, Die> {
        let text = std::fs::read(crate::io::path(db)).map_err(|e| {
            crate::Die::new(
                cat(&[b"Fail to open ", db, b"\n"]),
                e.raw_os_error().unwrap_or(2),
            )
        })?;
        let mut models = Vec::new();
        let mut start = false;
        for line in text.split(|&c| c == b'\n') {
            let line = line.strip_suffix(b"\r").map_or(line, |_| line);
            if line.starts_with(b"INFERNAL") {
                start = true;
            } else if start && let Some(c) = DB_NAME.captures(line) {
                models.push(c[1].to_vec());
                start = false;
            }
        }
        models.sort();
        Ok(models)
    }

    /// `scan_isotype_cm`: adds a column per model of `db` to the isotype results.
    fn scan_isotype_cm(&mut self, db: &[u8], mito: bool, seq_name: &[u8]) -> Result<(), Die> {
        let models = Run::models_from_db(db)?;
        let out = self.temp_name("_iso_cm.out");
        let tab = self.temp_name("_iso_cm.tab");
        let fasta = self.tmp_trnaseq.clone();
        let Some(table) = self.exec_cmscan(db, 2, &fasta, seq_name, &out, &tab) else {
            return Ok(());
        };
        let mut groups = tab_seq_hit_groups(&table).into_iter();
        let iso = &mut self.iso_int;
        iso.open_read();
        let mut res = B::new();
        let mut line = iso.get_line().unwrap_or_default();
        for m in &models {
            let name = match ISO_PREFIX.captures(m) {
                Some(c) => c[1].to_vec(),
                None => m.clone(),
            };
            line.extend_from_slice(if mito { b"\tmito_" } else { b"\t" });
            line.extend_from_slice(&name);
        }
        res.extend_from_slice(&line);
        res.push(b'\n');
        let mut hits = groups.next().unwrap_or_default();
        let (mut id, mut line) = iso.get_next_record();
        while !id.is_empty() {
            let mut found = std::collections::HashSet::new();
            if !hits.is_empty() {
                let mut k = 0usize;
                if id == hits[0].seq {
                    for m in &models {
                        if k < hits.len() {
                            if *m == hits[k].model {
                                if found.insert(m.clone()) {
                                    line.push(b'\t');
                                    line.extend_from_slice(&hits[k].score);
                                }
                                k += 1;
                            } else if *m < hits[k].model {
                                line.push(b'\t');
                            } else {
                                k += 1;
                            }
                        } else {
                            line.push(b'\t');
                        }
                    }
                    res.extend_from_slice(&line);
                    res.push(b'\n');
                    hits = groups.next().unwrap_or_default();
                    (id, line) = iso.get_next_record();
                } else if id < hits[0].seq {
                    line.extend(std::iter::repeat_n(b'\t', models.len()));
                    res.extend_from_slice(&line);
                    res.push(b'\n');
                    (id, line) = iso.get_next_record();
                } else {
                    hits = groups.next().unwrap_or_default();
                }
            } else {
                line.extend(std::iter::repeat_n(b'\t', models.len()));
                res.extend_from_slice(&line);
                res.push(b'\n');
                (id, line) = iso.get_next_record();
            }
        }
        iso.close();
        iso.text = res;
        Ok(())
    }
}
