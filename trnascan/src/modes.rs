//! The second passes of the mitochondrial (-M) and alternate-model (-U) searches, with the mito
//! anticodon and isotype decoding (CM.pm `analyze_mito`, `analyze_alternate`,
//! `find_mito_anticodon`, `decode_mito_tRNA_properties`), and the archaeal non-canonical intron
//! scan (-A).

use std::sync::LazyLock;

use regex::bytes::Regex;

use crate::Die;
use crate::analyze::{cat, find_anticodon, len, next_hit};
use crate::cmresult::{ArrayResults, MergeHit};
use crate::gcode::{UNDEF_ANTICODON, UNDEF_ISOTYPE, vert_mito_type};
use crate::perl::{index, lc, num, re, substr, substr_from, uc};
use crate::run::Run;
use crate::seq::write_fasta;
use crate::trna::{B, Intron, Trna};
use crate::utils::{pad_num, seg_overlap};

static NO_DARM: LazyLock<Regex> = LazyLock::new(|| re(r"^([>.]+)>([.]{4,})<+.+[>.]+<[<.]+"));
static NO_TARM: LazyLock<Regex> =
    LazyLock::new(|| re(r"^([>.]+<[<.]+[>.]*)>([.]{4,})<[<.]+[.]{4,}<[<.]+\z"));
static NO_DARM2: LazyLock<Regex> =
    LazyLock::new(|| re(r"^([>.]+[.]{4,}[>.]+)>([.]{4,})<[<.]+\.+[>.]+<[<.]+\z"));
static MITO_LOOP: LazyLock<Regex> =
    LazyLock::new(|| re(r"^([>.]+<[<.]+[>.]*)>([.]{4,})<+.+[>.]+<[<.]+"));
static MODEL_PREFIX: LazyLock<Regex> = LazyLock::new(|| re(r"^(\S+)_"));
/// the BHB intron hit's structure: before, intron, after
static INTRON_SS: LazyLock<Regex> =
    LazyLock::new(|| re(r"^([<\-.]{11,})(-<[<.]+[_.]{4,}[>.]{9,}-[.]*-)([\-.>]+)\z"));

/// The isotype a mito model stands for, as `find_mito_anticodon` accepts it.
fn mito_model_matches(model: &[u8], iso: &[u8]) -> bool {
    model == iso
        || (model == b"SerGCT" && iso == b"Ser")
        || (model == b"SerTGA" && iso == b"Ser")
        || (model == b"LeuTAG" && iso == b"Leu")
        || (model == b"LeuTAA" && iso == b"Leu")
        || (model == b"Cys_NoDarm" && iso == b"Cys")
}

impl Run {
    /// `analyze_mito`
    pub fn analyze_mito(
        &mut self,
        seqinfo_flag: bool,
        seq_ct: usize,
        seq_name: &[u8],
        curseq: &mut i64,
    ) -> Result<i64, Die> {
        self.analyze_organelle(true, seqinfo_flag, seq_ct, seq_name, curseq)
    }

    /// `analyze_alternate`
    pub fn analyze_alternate(
        &mut self,
        seqinfo_flag: bool,
        seq_ct: usize,
        seq_name: &[u8],
        curseq: &mut i64,
    ) -> Result<i64, Die> {
        self.analyze_organelle(false, seqinfo_flag, seq_ct, seq_name, curseq)
    }

    /// The two subs are the same but for the merge range of the hits (10 for mito) and the
    /// decoding of a hit. The candidates carry no sequence here (their flanking file is not
    /// read), so the CCA extension and the flanks taken from the candidate are empty.
    fn analyze_organelle(
        &mut self,
        mito: bool,
        seqinfo_flag: bool,
        seq_ct: usize,
        seq_name: &[u8],
        curseq: &mut i64,
    ) -> Result<i64, Die> {
        let mut confirmed = 0i64;
        if self.cm.main_cm_file_path.is_empty() {
            let m = cat(&[
                b"No covariance models are found for scanning ",
                seq_name,
                b". Please check the configuration file.",
            ]);
            self.log.error(&mut self.io, &m);
            return Ok(0);
        }
        let Some(hits) = self.run_cmsearch(seq_name, if mito { 10 } else { 0 }) else {
            let m = cat(&[b"Fail to run infernal for ", seq_name]);
            self.log.error(&mut self.io, &m);
            return Ok(0);
        };
        let mut hi = 0usize;
        let mut cm = Trna::new();
        let mut prescan = Trna::new();
        let mut trna_desc = B::new();
        let mut cms_hit_count = 0i64;
        self.fp_result.reset_current_seq();
        self.next_candidate(seqinfo_flag, seq_ct, &mut prescan);
        next_hit(&hits, &mut hi, &mut cm);
        while !cm.seqname.is_empty() {
            let mut over_cutoff = 0;
            loop {
                let target = cat(&[&prescan.seqname, b".t", &pad_num(prescan.id, 6)]);
                if cm.seqname.is_empty() || cm.seqname != target {
                    break;
                }
                cms_hit_count += 1;
                let subseq_start = cm.start;
                let mut subseq_end = cm.end;
                cm.start += prescan.start - 1;
                cm.end += prescan.start - 1;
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
                    if len(&prescan.seq) >= subseq_end + 2
                        && uc(substr(&prescan.seq, subseq_end, 3)) == b"CCA"
                        && substr_from(&cm.ss, len(&cm.ss) - 4) != b"...."
                    {
                        subseq_end += 3;
                        if cm.strand == b"+" {
                            cm.end += 3;
                        } else {
                            cm.start -= 3;
                        }
                        cm.seq.extend_from_slice(b"CCA");
                        cm.ss.extend_from_slice(b"...");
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
                    let ul = num(&self.conf.gets("upstream_len")) as i64;
                    let dl = num(&self.conf.gets("downstream_len")) as i64;
                    cm.upstream =
                        substr_from(&cm.upstream, (len(&cm.upstream) - ul).max(0)).to_vec();
                    cm.downstream = substr(&cm.downstream, 0, len(&cm.downstream).min(dl)).to_vec();
                    let cm_file = self.cm.main_cm_file_path.get(&cm.model).cloned();
                    if mito {
                        self.decode_mito_trna_properties(&mut cm, &prescan, cm_file.as_deref())?;
                    } else {
                        self.decode_trna_properties(&mut cm, &prescan, cm_file.as_deref())?;
                    }
                    cm.trnascan_id = cat(&[
                        &cm.seqname,
                        format!(".tRNA{}-", *curseq).as_bytes(),
                        &cm.isotype,
                        &cm.anticodon,
                    ]);
                    cm.set_mature_trna();
                    cm.src_seqlen = prescan.src_seqlen;
                    cm.src_seqid = cm.seqname.clone();
                    cm.ordered_seqname = num(&prescan.src_seqid) as i64;
                    cm.set_default_scores();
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
            if prescan.seqname.is_empty() {
                // tRNAscan-SE loops forever on a hit that matches no candidate
                break;
            }
        }
        Ok(confirmed)
    }

    /// `get_tRNA_type` as the mito subs call it: the model's own file, no COVE.
    fn mito_isotype(&self, ac: &[u8], model: &[u8]) -> B {
        let f = self
            .cm
            .main_cm_file_path
            .get(model)
            .map(|v| v.as_slice())
            .unwrap_or(b"");
        self.gc
            .trna_type(
                ac,
                f,
                &self.cm.pselc_cm_file_path,
                &self.cm.eselc_cm_file_path,
                model,
            )
            .unwrap_or_default()
    }

    /// `find_mito_anticodon`: (anticodon, loop start, loop end, anticodon position); looks
    /// around the middle of the loop for an anticodon of the model's isotype.
    fn find_mito_anticodon(&self, t: &mut Trna) -> (B, i64, i64, i64) {
        let undef = (UNDEF_ANTICODON.to_vec(), -1, -1, -1);
        let model = t.model.clone();
        let ss = t.ss.clone();
        let (mut li, mut ll) = (0i64, 0i64);
        let mut set = |c: regex::bytes::Captures| {
            li = c[1].len() as i64 + 1;
            ll = c[2].len() as i64;
        };
        if (model == b"SerGCT" || model == b"Cys_NoDarm") && NO_DARM.is_match(&ss) {
            set(NO_DARM.captures(&ss).unwrap());
            t.note = b"No D-arm".to_vec();
        } else if NO_TARM.is_match(&ss) {
            set(NO_TARM.captures(&ss).unwrap());
            t.note = b"No T-arm".to_vec();
        } else if NO_DARM2.is_match(&ss) {
            set(NO_DARM2.captures(&ss).unwrap());
            t.note = b"No D-arm".to_vec();
        } else if let Some(c) = MITO_LOOP.captures(&ss) {
            set(c);
        }
        if li == 0 || ll == 0 {
            t.category = b"undetermined_ac".to_vec();
            return undef;
        }
        let le = li + ll - 1;
        let gapless: B = substr(&t.seq, li, ll)
            .iter()
            .copied()
            .filter(|&c| c != b'-')
            .collect();
        let antiloop = uc(&gapless);
        let l = len(&antiloop);
        let mut ac_index: i64;
        let mut anticodon: B;
        let mut verify: B;
        if l < 5 {
            t.category = b"undetermined_ac".to_vec();
            return undef;
        } else if l % 2 == 0 {
            let mut found = false;
            let mut j: i64 = 0;
            let mut i = (l - 3) / 2;
            ac_index = i;
            anticodon = B::new();
            while i <= l - 3 && i >= 0 {
                ac_index = i;
                anticodon = substr(&antiloop, ac_index, 3).to_vec();
                let iso = self.mito_isotype(&anticodon, &model);
                if mito_model_matches(&model, &iso) {
                    t.category = b"mito_ac_mislocation".to_vec();
                    found = true;
                    break;
                }
                j = j.abs() + 1;
                if j % 2 == 0 {
                    j = -j;
                }
                i += j;
            }
            if !found {
                t.category = b"undetermined_ac".to_vec();
                return undef;
            }
            verify = uc(substr(&t.seq, ac_index + li, 3));
        } else {
            ac_index = (l - 3) / 2;
            anticodon = substr(&antiloop, ac_index, 3).to_vec();
            verify = uc(substr(&t.seq, ac_index + li, 3));
            let iso = self.mito_isotype(&anticodon, &model);
            let model_iso = if len(&model) > 3 {
                substr(&model, 0, 3).to_vec()
            } else {
                model.clone()
            };
            if iso != model_iso {
                verify = B::new();
                let mut found = false;
                let mut j: i64 = 1;
                let mut i = (l - 3) / 2 - 1;
                while i <= l - 3 && i >= 0 {
                    ac_index = i;
                    anticodon = substr(&antiloop, ac_index, 3).to_vec();
                    let iso = self.mito_isotype(&anticodon, &model);
                    if mito_model_matches(&model, &iso) {
                        t.category = b"mito_ac_mislocation".to_vec();
                        found = true;
                        break;
                    }
                    j = j.abs() + 1;
                    if j % 2 == 1 {
                        j = -j;
                    }
                    i += j;
                }
                if found {
                    verify = uc(substr(&t.seq, ac_index + li, 3));
                }
            }
        }
        if verify != anticodon {
            t.category = b"undetermined_ac".to_vec();
            return undef;
        }
        (anticodon, li, le, ac_index + li + 1)
    }

    /// `decode_mito_tRNA_properties`: the isotype is the model's; conflicts with the anticodon
    /// are noted in the category and note.
    fn decode_mito_trna_properties(
        &mut self,
        t: &mut Trna,
        prescan: &Trna,
        cm_file: Option<&[u8]>,
    ) -> Result<(), Die> {
        let (ac, _li, _le, aci) = self.find_mito_anticodon(t);
        t.anticodon = ac.clone();
        t.add_ac_pos(aci, aci + 2);
        if ac == UNDEF_ANTICODON || t.seq == b"Error" {
            t.anticodon = UNDEF_ANTICODON.to_vec();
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
        }
        // find_intron is called here too, but what it finds is not used
        let isotype = self
            .gc
            .trna_type(
                &t.anticodon,
                cm_file.unwrap_or(b""),
                &self.cm.pselc_cm_file_path,
                &self.cm.eselc_cm_file_path,
                &t.model,
            )
            .unwrap_or_default();
        let vert = vert_mito_type(&t.anticodon);
        let mut model_iso = t.model.clone();
        let mut model_ac = B::new();
        if len(&t.model) > 3 {
            model_iso = substr(&t.model, 0, 3).to_vec();
            if let Some(c) = MODEL_PREFIX.captures(&t.model) {
                if c[1].len() > 3 {
                    model_ac = substr_from(&c[1], 3).to_vec();
                }
            } else {
                model_ac = substr_from(&t.model, 3).to_vec();
            }
        }
        if model_iso != isotype {
            if t.category.is_empty() {
                t.category = b"mito_inconsistent_isotype".to_vec();
                t.note = if t.note.is_empty() {
                    cat(&[b"(", &isotype, b")"])
                } else {
                    cat(&[b"(", &isotype, b"); ", &t.note])
                };
            }
            let m = cat(&[
                &prescan.trnascan_id,
                format!(".trna{} - isotype/anticondon conflict\t Model: ", t.id).as_bytes(),
                &t.model,
                b" Detected: ",
                &isotype,
                &ac,
                b"\n",
                &t.seq,
                b"\n",
                &t.ss,
                b"\n",
            ]);
            self.log.broadcast(&mut self.io, &m);
        }
        if !model_ac.is_empty() && model_ac != ac && t.category.is_empty() {
            t.category = b"mito_inconsistent_ac".to_vec();
            t.note = if t.note.is_empty() {
                cat(&[b"(", &model_ac, b")"])
            } else {
                cat(&[b"(", &model_ac, b"); ", &t.note])
            };
        }
        if vert.is_empty() && t.category.is_empty() {
            t.category = b"mito_unexpected_ac".to_vec();
        }
        t.isotype = model_iso;
        Ok(())
    }

    /// `run_cmsearch_intron`: the BHB models on `tmp_trnaseq_file`, hits merged unsorted and
    /// unformatted (alignment gaps kept). tRNAscan-SE goes on after a failed search (it checks
    /// the merge file's name, never empty), reading a merge file that is stale or missing; here
    /// that reads as no hits.
    fn run_cmsearch_intron(&mut self, seq_name: &[u8], round: i32) -> Vec<MergeHit> {
        let tmp_name = self.conf.gets("tmp_trnaseq_file");
        let fasta = self.tmp_trnaseq.clone();
        let bhb = self.cm.bhb_cm_cutoff.clone();
        let mut arr = ArrayResults::default();
        let cms: Vec<(B, B)> = self
            .cm
            .intron_cm_file_path
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();
        for (k, path) in cms {
            let out = self.temp_file(b"_intron_", &k, format!("_rnd{round}.out").as_bytes());
            match self.exec_cmsearch(Some(&path), 5, &tmp_name, &fasta, seq_name, &out, &bhb) {
                Some(text) => {
                    let i = arr.add_file(text, &k);
                    arr.merge_result_file(i, 0);
                }
                None => return Vec::new(),
            }
        }
        arr.merge_hits(false)
    }

    /// The main models on `tmp_trnaseq_file` (cmsearch flag 0), hits merged and sorted; and
    /// whether every search ran.
    fn main_cm_hits(&mut self, seq_name: &[u8], tag: &[u8]) -> (Vec<MergeHit>, bool) {
        let tmp_name = self.conf.gets("tmp_trnaseq_file");
        let fasta = self.tmp_trnaseq.clone();
        let cutoff = self.cm.cm_cutoff.clone();
        let mut ok = true;
        let mut arr = ArrayResults::default();
        let cms: Vec<(B, B)> = self
            .cm
            .main_cm_file_path
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();
        for (k, path) in cms {
            let out = self.temp_file(tag, &k, b".out");
            match self.exec_cmsearch(Some(&path), 0, &tmp_name, &fasta, seq_name, &out, &cutoff) {
                Some(text) => {
                    let i = arr.add_file(text, &k);
                    arr.merge_result_file(i, 0);
                }
                None => ok = false,
            }
        }
        (arr.merge_hits(true), ok)
    }

    /// `scan_noncanonical_introns`: BHB-model searches of each tRNA (with its flanks) for
    /// archaeal non-canonical introns, each checked by a search of the clipped sequence, then a
    /// second round on the clipped sequence; tRNAs with such introns are decoded again.
    pub fn scan_noncanonical_introns(&mut self, seq_name: &[u8]) -> Result<(), Die> {
        let hits1 = self.run_cmsearch_intron(seq_name, 1);
        self.sp_int.clear_index();
        self.sp_int.open_write();
        let mut h1 = 0usize;
        let mut ci = Trna::new();
        next_hit(&hits1, &mut h1, &mut ci);
        for i in 0..self.sp_trnas.len() {
            let mut rnd2 = false;
            let mut add_ci = false;
            let mut prev_len = 0i64;
            let mut t = std::mem::take(&mut self.sp_trnas[i]);
            // `$tRNA_copy->copy($tRNA)`: new lists, entries shared (set_intron shows in both)
            let copy = t.clone();
            let name = cat(&[&t.seqname, b".trna", &pad_num(t.id, 6)]);
            let mut padded = cat(&[&t.upstream, &t.seq, &t.downstream]);
            if ci.seqname != name {
                if t.introns.is_empty() {
                    self.sp_int.write_trna(&t);
                    self.sp_trnas[i] = t;
                    continue;
                }
                padded = cat(&[&t.upstream, &t.mat_seq, &t.downstream]);
                rnd2 = true;
                add_ci = true;
            } else {
                while !ci.seqname.is_empty() && ci.seqname == name {
                    let (ok, dup, clip, ilen) =
                        self.check_intron_validity(&mut t, &mut ci, &padded, prev_len);
                    if ok {
                        padded = clip;
                        prev_len += ilen;
                        rnd2 = true;
                        if dup {
                            add_ci = true;
                        }
                    }
                    next_hit(&hits1, &mut h1, &mut ci);
                }
            }
            if rnd2 {
                self.tmp_trnaseq.clear();
                crate::perl::errno_opened();
                write_fasta(&mut self.tmp_trnaseq, &name, &t.trnascan_id, &padded);
                let id = t.trnascan_id.clone();
                let hits2 = self.run_cmsearch_intron(&id, 2);
                prev_len = 0;
                let mut h2 = 0usize;
                let mut ci2 = Trna::new();
                next_hit(&hits2, &mut h2, &mut ci2);
                while !ci2.seqname.is_empty() {
                    let (ok, dup, clip, ilen) =
                        self.check_intron_validity(&mut t, &mut ci2, &padded, prev_len);
                    if ok {
                        padded = clip;
                        prev_len += ilen;
                        if dup {
                            add_ci = true;
                        }
                    }
                    next_hit(&hits2, &mut h2, &mut ci2);
                }
            }
            let introns: Vec<Intron> = t.introns.iter().map(|x| x.borrow().clone()).collect();
            let nci = introns.iter().filter(|x| x.typ == b"NCI").count();
            let ci_index = introns
                .iter()
                .rposition(|x| x.typ == b"CI")
                .map_or(-1, |k| k as i64);
            if nci > 0 {
                let mut ci_seq = B::new();
                if ci_index > -1 && t.model != b"SeC" {
                    if add_ci {
                        ci_seq = introns[ci_index as usize].seq.clone();
                    }
                    t.remove_intron(ci_index);
                }
                t.sort_introns();
                if add_ci {
                    self.add_canonical_intron(&mut t, &ci_seq);
                }
                self.decode_nci_trna_properties(&mut t)?;
                t.trnascan_id = cat(&[
                    &t.seqname,
                    format!(".tRNA{}-", t.id).as_bytes(),
                    &t.isotype,
                    &t.anticodon,
                ]);
                t.set_default_scores();
                self.sp_int.write_trna(&t);
            } else {
                self.sp_int.write_trna(&copy);
            }
            self.sp_trnas[i] = t;
        }
        Ok(())
    }

    /// `check_intron_validity`: (valid, duplicate, clipped sequence, intron length). The
    /// intron is cut out of `padded` and the rest searched with the main models; a hit that
    /// scores above the tRNA, overlaps it and is long enough makes the intron the tRNA's.
    fn check_intron_validity(
        &mut self,
        t: &mut Trna,
        ci: &mut Trna,
        padded: &[u8],
        prev: i64,
    ) -> (bool, bool, B, i64) {
        let mut ret = true;
        let mut dup = false;
        let Some((pre_l, int_l)) = INTRON_SS
            .captures(&ci.ss)
            .map(|c| (c[1].len() as i64, c[2].len() as i64))
        else {
            let m = cat(&[
                b"Fail to parse intron sequence for ",
                &ci.seqname,
                b" from ",
                &ci.seq,
                b"\t",
                &ci.ss,
            ]);
            self.log.warning(&mut self.io, &m);
            return (false, false, B::new(), 0);
        };
        ci.seq = ci
            .seq
            .iter()
            .map(|&b| match b {
                b'U' => b'T',
                b'u' => b't',
                x => x,
            })
            .collect();
        let strip = |s: &[u8]| -> B { s.iter().copied().filter(|&b| b != b'-').collect() };
        let intron_seq = strip(substr(&ci.seq, pre_l, int_l));
        let pre_seq = strip(substr(&ci.seq, 0, pre_l));
        let post_seq = strip(substr_from(&ci.seq, pre_l + int_l));
        let m = cat(&[b"Found intron ", &intron_seq, b" for ", &t.trnascan_id]);
        self.log.debug(&mut self.io, &m);

        let padded_full = cat(&[&t.upstream, &t.seq, &t.downstream]);
        let (mut us, mut ue, mut ds, mut de) = (0i64, 0i64, 0i64, 0i64);
        if t.strand == b"+" {
            us = t.start - len(&t.upstream);
            de = t.end + len(&t.downstream);
        } else {
            ds = t.start - len(&t.downstream);
            ue = t.end + len(&t.upstream);
        }
        let clip = cat(&[
            substr(padded, 0, ci.start - prev + len(&pre_seq) - 1),
            substr_from(padded, ci.end - prev - len(&post_seq)),
        ]);
        self.tmp_trnaseq.clear();
        crate::perl::errno_opened();
        let name = cat(&[&t.seqname, b".trna", &pad_num(t.id, 6)]);
        write_fasta(&mut self.tmp_trnaseq, &name, &t.trnascan_id, &clip);
        let id = t.trnascan_id.clone();
        let (hits, all_ran) = self.main_cm_hits(&id, b"_clip_intron_");
        ret &= all_ran;
        if !hits.is_empty() && ret {
            let mut hi = 0usize;
            let mut cm = Trna::new();
            next_hit(&hits, &mut hi, &mut cm);
            while !cm.seqname.is_empty() {
                dup = false;
                ret = true;
                trim_cca(&mut cm);
                let upstream_len = cm.start - 1;
                let downstream_len = len(&clip) - cm.end;
                let seq = substr(
                    &padded_full,
                    cm.start - 1,
                    len(&padded_full) - upstream_len - downstream_len,
                )
                .to_vec();
                let useq = uc(&seq);
                let pos = index(&useq, &uc(&intron_seq), 0);
                let (mut is, mut ie) = (0i64, 0i64);
                if pos == -1 {
                    ret = false;
                    let m = cat(&[
                        b"Intron out of boundary for ",
                        &t.trnascan_id,
                        b" ",
                        &intron_seq,
                    ]);
                    self.log.debug(&mut self.io, &m);
                } else {
                    is = pos + 1;
                    ie = len(&intron_seq) + pos;
                    // the introns' positions in this hit's sequence, where it differs
                    let recs: Vec<(i64, i64, B, B)> = t
                        .introns
                        .iter()
                        .map(|x| {
                            let x = x.borrow();
                            if uc(substr(&seq, x.rel_start - 1, x.rel_end - x.rel_start + 1))
                                != uc(&x.seq)
                            {
                                let p = index(&useq, &uc(&x.seq), 0);
                                (p + 1, len(&x.seq) + p, x.typ.clone(), x.seq.clone())
                            } else {
                                (x.rel_start, x.rel_end, x.typ.clone(), x.seq.clone())
                            }
                        })
                        .collect();
                    for (rs, re_, typ, s) in &recs {
                        let (rs, re_) = (*rs, *re_);
                        let what: &[u8] = if rs == is && re_ == ie {
                            dup = true;
                            b"Duplicate intron detected for "
                        } else if typ == b"CI"
                            && len(s) > 40
                            && rs < is
                            && re_ > is
                            && rs < ie
                            && re_ > ie
                        {
                            ret = false;
                            b"Inclusion of intron "
                        } else if typ == b"CI" && rs == is && seg_overlap(rs, re_, is, ie, 0) {
                            ret = false;
                            b"Overlap with intron "
                        } else if typ == b"NCI" && seg_overlap(rs, re_, is, ie, 0) {
                            ret = false;
                            b"Overlap with noncanonical intron "
                        } else {
                            continue;
                        };
                        let m = cat(&[what, &t.trnascan_id, b" ", &intron_seq]);
                        self.log.debug(&mut self.io, &m);
                        break;
                    }
                }
                let (start, end);
                if t.strand == b"+" {
                    ue = us + upstream_len - 1;
                    ds = de - downstream_len + 1;
                    start = ue + 1;
                    end = ds - 1;
                } else {
                    de = ds + downstream_len - 1;
                    us = ue - upstream_len + 1;
                    start = de + 1;
                    end = us - 1;
                }
                let hit_overlap = seg_overlap(t.start, t.end, start, end, 40);
                if ret
                    && hit_overlap
                    && num(&cm.score) > num(&t.score)
                    && len(&cm.seq) as f64 >= num(&self.cm.min_trna_no_intron)
                {
                    let its: Vec<Intron> = t.introns.iter().map(|x| x.borrow().clone()).collect();
                    for (k, x) in its.iter().enumerate() {
                        if uc(substr(&seq, x.rel_start - 1, x.rel_end - x.rel_start + 1))
                            != uc(&x.seq)
                        {
                            let p = index(&useq, &uc(&x.seq), 0);
                            t.set_intron(k, p + 1, len(&x.seq) + p, &x.typ, &x.seq);
                        }
                    }
                    t.upstream = substr(&clip, 0, upstream_len).to_vec();
                    t.downstream = substr_from(&clip, cm.end).to_vec();
                    t.seq = seq;
                    t.ss = cm.ss.clone();
                    t.mat_seq = cm.seq.clone();
                    t.mat_ss = t.ss.clone();
                    t.start = start;
                    t.end = end;
                    t.update_domain_model(b"infernal", &cm.score, &cm.score, b"0", b"0");
                    t.set_default_scores();
                    t.model = cm.model.clone();
                    if !dup {
                        t.add_rel_intron(is, ie, b"NCI", &intron_seq);
                    }
                    break;
                }
                ret = false;
                next_hit(&hits, &mut hi, &mut cm);
            }
        }
        (ret, dup, clip, len(&intron_seq))
    }

    /// `add_canonical_intron`: the canonical intron put back (lower case) into the precursor;
    /// if the mature sequence that gives differs, it is searched again and its structure taken.
    fn add_canonical_intron(&mut self, t: &mut Trna, ci_seq: &[u8]) -> bool {
        let introns: Vec<Intron> = t.introns.iter().map(|x| x.borrow().clone()).collect();
        let mut precursor = t.seq.clone();
        let at = index(&uc(&precursor), &uc(ci_seq), 0);
        if at > -1 {
            precursor = cat(&[
                substr(&precursor, 0, at),
                &lc(ci_seq),
                substr_from(&precursor, at + len(ci_seq)),
            ]);
        }
        let mat = mature(&precursor, &introns);
        if uc(&mat) == uc(&t.mat_seq) {
            return true;
        }
        self.tmp_trnaseq.clear();
        crate::perl::errno_opened();
        let name = cat(&[&t.seqname, b".trna", &pad_num(t.id, 6)]);
        write_fasta(&mut self.tmp_trnaseq, &name, &t.trnascan_id, &mat);
        let id = t.trnascan_id.clone();
        let (hits, ok) = self.main_cm_hits(&id, b"_add_intron_");
        let mut cm = Trna::new();
        let mut hi = 0usize;
        next_hit(&hits, &mut hi, &mut cm);
        if !cm.seqname.is_empty() {
            trim_cca(&mut cm);
            t.ss = cm.ss.clone();
            t.mat_seq = cm.seq.clone();
            t.mat_ss = t.ss.clone();
            t.update_domain_model(b"infernal", &cm.score, &cm.score, b"0", b"0");
            t.model = cm.model.clone();
        }
        ok
    }

    /// `decode_nci_tRNA_properties`: anticodon, canonical intron and isotype of a tRNA with
    /// non-canonical introns, found on its mature sequence and mapped back to the precursor.
    fn decode_nci_trna_properties(&mut self, t: &mut Trna) -> Result<(), Die> {
        let precursor = t.seq.clone();
        let introns: Vec<Intron> = t.introns.iter().map(|x| x.borrow().clone()).collect();
        let mut mat = mature(&precursor, &introns);
        if uc(&mat) == uc(&t.mat_seq) {
            t.seq = t.mat_seq.clone();
        } else {
            let m = cat(&[
                b"Mismatch mature sequence for tRNA for noncanonical intron\t",
                &t.trnascan_id,
            ]);
            self.log.warning(&mut self.io, &m);
        }
        let (ac, li, le, mut aci) = find_anticodon(t);
        let mut aci2 = 0i64;
        let mut ace1 = 0i64;
        t.anticodon = ac.clone();
        for it in &introns {
            if aci >= it.rel_start {
                aci += it.rel_end - it.rel_start + 1;
            } else if aci + 2 >= it.rel_start {
                ace1 = it.rel_start - 1;
                aci2 = it.rel_end + 1;
            } else {
                break;
            }
        }
        if !t.ac_pos.is_empty() {
            t.remove_ac_pos(0);
        }
        if aci2 == 0 {
            t.add_ac_pos(aci, aci + 2);
        } else {
            t.add_ac_pos(aci, ace1);
            t.add_ac_pos(aci2, (3 - (ace1 - aci + 1)) + aci2 - 1);
        }
        if ac == UNDEF_ANTICODON || t.seq == b"Error" {
            t.anticodon = UNDEF_ANTICODON.to_vec();
            t.isotype = UNDEF_ISOTYPE.to_vec();
            if self.opts.save_odd_struct {
                let b = cat(&[
                    &t.trnascan_id,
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
            if let Some((intron, mut is, mut ie)) = self.find_intron(&t.seq.clone(), li, le) {
                mat = cat(&[substr(&t.seq, 0, is - 1), substr_from(&t.seq, ie)]);
                t.mat_ss = cat(&[substr(&t.ss, 0, is - 1), substr_from(&t.ss, ie)]);
                t.ss = t.mat_ss.clone();
                for it in &introns {
                    if is > it.rel_start {
                        is += it.rel_end - it.rel_start + 1;
                        ie += it.rel_end - it.rel_start + 1;
                    } else if ie < it.rel_start {
                        break;
                    }
                }
                let (s, e) = if t.strand == b"+" {
                    (is + t.start - 1, ie + t.start - 1)
                } else {
                    (t.end - ie + 1, t.end - is + 1)
                };
                t.add_intron(is, ie, s, e, b"CI", &intron);
                t.merge_introns();
            }
            let f = self
                .cm
                .main_cm_file_path
                .get(&t.model)
                .cloned()
                .unwrap_or_default();
            t.isotype = self
                .gc
                .trna_type(
                    &t.anticodon,
                    &f,
                    &self.cm.pselc_cm_file_path,
                    &self.cm.eselc_cm_file_path,
                    &t.model,
                )
                .unwrap_or_default();
        }
        // a non-canonical intron where the canonical one would be becomes canonical
        let its: Vec<Intron> = t.introns.iter().map(|x| x.borrow().clone()).collect();
        if !its.iter().any(|x| x.typ == b"CI") {
            let want = if aci2 == 0 {
                aci + 2 + 2
            } else {
                (3 - (ace1 - aci + 1)) + aci2 - 1 + 2
            };
            if let Some(k) = its
                .iter()
                .position(|x| want == x.rel_start && x.typ == b"NCI")
            {
                t.set_intron(k, its[k].rel_start, its[k].rel_end, b"CI", &its[k].seq);
            }
        }
        self.tmp_trnaseq.clear();
        crate::perl::errno_opened();
        write_fasta(&mut self.tmp_trnaseq, &t.trnascan_id, b"", &t.seq);
        let id = t.trnascan_id.clone();
        t.pseudo =
            if t.model != b"SeC" && self.is_pseudo_gene(t, &id) && !self.cm.skip_pseudo_filter {
                1
            } else {
                0
            };
        t.mat_seq = mat;
        t.seq = precursor;
        Ok(())
    }
}

/// The mature sequence: `seq` without the introns (positions relative to `seq`), as the
/// intron subs build it.
fn mature(seq: &[u8], introns: &[Intron]) -> B {
    let mut m = B::new();
    for (i, it) in introns.iter().enumerate() {
        if i == 0 {
            m = substr(seq, 0, it.rel_start - 1).to_vec();
        } else {
            let p = &introns[i - 1];
            m.extend_from_slice(substr(seq, p.rel_end, it.rel_start - p.rel_end - 1));
        }
    }
    // with no introns Perl reads `$introns[-1]->{rel_end}` as undef: 0
    m.extend_from_slice(substr_from(seq, introns.last().map_or(0, |x| x.rel_end)));
    m
}

/// The 3' trim of a hit without CCA whose structure ends in four unpaired bases.
fn trim_cca(cm: &mut Trna) {
    if uc(substr_from(&cm.seq, len(&cm.seq) - 3)) != b"CCA"
        && substr_from(&cm.ss, len(&cm.ss) - 4) == b"...."
    {
        if cm.strand == b"+" {
            cm.end -= 3;
        } else {
            cm.start += 3;
        }
        cm.seq = substr(&cm.seq, 0, len(&cm.seq) - 3).to_vec();
        cm.ss = substr(&cm.ss, 0, len(&cm.ss) - 3).to_vec();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An anticodon loop of even length (8) has no middle triplet: find_mito_anticodon tries
    /// offsets 2, 3, 1, 4, 0, 5 (CM.pm), so of two triplets that fit the model (AGC at 1 and
    /// CGC at 3, both Ala; GCG at 2 is Arg) the one at 3 wins.
    #[test]
    fn mito_even_loop_search_order() {
        let mut run = Run::new();
        run.gc = crate::gcode::GeneticCode::read(None).unwrap();
        run.cm.pselc_cm_file_path = b"pselc.cm".to_vec();
        run.cm.eselc_cm_file_path = b"eselc.cm".to_vec();
        let mut t = Trna {
            model: b"Ala".to_vec(),
            ss: b">>.<<>>>........<<<.>>.<<.".to_vec(),
            seq: b"GGAACCGGTAGCGCTACCCAGGATCC".to_vec(),
            ..Trna::default()
        };
        let (ac, start, end, pos) = run.find_mito_anticodon(&mut t);
        assert_eq!((ac.as_slice(), start, end, pos), (&b"CGC"[..], 8, 15, 12));
        assert_eq!(t.category, b"mito_ac_mislocation");
    }
}
