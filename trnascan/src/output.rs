//! The results of each sequence (ScanResult.pm): the tabular output and its header, the
//! secondary structures (-f), the FASTA (-a), the isotype scores (-s), ACeDB (--acedb), BED (-b)
//! and GFF (-j).

use std::collections::BTreeSet;
use std::sync::LazyLock;

use regex::bytes::Regex;

use crate::Die;
use crate::gcode::{UNDEF_ANTICODON, UNDEF_ISOTYPE};
use crate::io::Fh;
use crate::opts::{Opts, PROGRAM_ID};
use crate::perl::{fixed, fmt_nv, ljust, ljust_int, num, re, substr, uc};
use crate::run::Run;
use crate::trna::{B, Intron, Trna};
use crate::utils::{pad_num, rev_comp_seq};

static ISO_PREFIX: LazyLock<Regex> = LazyLock::new(|| re(r"^(?:arch|euk|bact)-(\S+)"));

fn cat(parts: &[&[u8]]) -> B {
    parts.concat()
}

fn isotype_detail(o: &Opts) -> bool {
    (o.euk_mode() || o.bact_mode() || o.arch_mode()) && !o.no_isotype && o.detail
}

fn introns(t: &Trna) -> Vec<Intron> {
    t.introns.iter().map(|i| i.borrow().clone()).collect()
}

/// `print_results_header` (not for the first pass)
pub fn results_header(o: &Opts, get_hmm_score: bool, w_name: usize, w_len: usize) -> B {
    let mut b = B::new();
    if o.ace_output {
        return b;
    }
    let label: &[u8] = if o.cove_mode() {
        b"\tCove"
    } else if o.infernal_mode() {
        b"\tInf"
    } else if o.eufind_mode && !o.tscan_mode {
        b"\tEufind"
    } else {
        b""
    };
    let codon_label: &[u8] = if o.output_codon { b"   " } else { b"Anti" };
    let iso = isotype_detail(o);
    let mito_type = o.euk_mode() && !o.mito_model.is_empty();
    b.extend_from_slice(&ljust(b"Sequence", w_name));
    b.extend_from_slice(b"\t\t");
    b.extend_from_slice(&ljust(b"tRNA", w_len));
    b.push(b'\t');
    b.extend_from_slice(&ljust(b"Bounds", w_len));
    b.push(b'\t');
    b.extend_from_slice(&cat(&[b"tRNA\t", codon_label, b"\tIntron Bounds", label]));
    if get_hmm_score {
        b.extend_from_slice(b"\tHMM\t2'Str");
    }
    if o.save_source {
        b.extend_from_slice(b"\tHit");
    }
    if iso {
        b.extend_from_slice(b"\tIsotype\tIsotype");
        if mito_type {
            b.extend_from_slice(b"\tType");
        }
    }
    b.extend_from_slice(b"\t      \n");
    b.extend_from_slice(&ljust(b"Name", w_name));
    b.extend_from_slice(b"\ttRNA #\t");
    b.extend_from_slice(&ljust(b"Begin", w_len));
    b.push(b'\t');
    b.extend_from_slice(&ljust(b"End", w_len));
    b.extend_from_slice(b"\tType\tCodon\tBegin\tEnd\tScore");
    if get_hmm_score {
        b.extend_from_slice(b"\tScore\tScore");
    }
    if o.save_source {
        b.extend_from_slice(b"\tOrigin");
    }
    if iso {
        b.extend_from_slice(b"\tCM\tScore");
        if mito_type {
            b.extend_from_slice(b"\t         ");
        }
    }
    b.extend_from_slice(b"\tNote\n");
    b.extend_from_slice(&ljust(b"--------", w_name));
    b.extend_from_slice(b"\t------\t");
    b.extend_from_slice(&ljust(b"-----", w_len));
    b.push(b'\t');
    b.extend_from_slice(&ljust(b"------", w_len));
    b.extend_from_slice(b"\t----\t-----\t-----\t----\t------");
    if get_hmm_score {
        b.extend_from_slice(b"\t-----\t-----");
    }
    if o.save_source {
        b.extend_from_slice(b"\t------");
    }
    if iso {
        b.extend_from_slice(b"\t-------\t-------");
        if mito_type {
            b.extend_from_slice(b"\t---------");
        }
    }
    b.extend_from_slice(b"\t------\n");
    b
}

/// `construct_tab_output`
pub fn tab_line(o: &Opts, get_hmm_score: bool, t: &mut Trna, w_name: usize, w_len: usize) -> B {
    let (typ, model, score, _ss) = t.highest_score_model();
    t.sort_models_by_name();
    let (_iso_model, iso_score, _iso_ss) = t.model_hit(b"cyto", &t.isotype.clone());
    let mut r = ljust(&t.seqname, w_name);
    r.push(b'\t');
    r.extend_from_slice(format!("{}\t", t.id).as_bytes());
    let (a, b) = if t.strand == b"+" {
        (t.start, t.end)
    } else {
        (t.end, t.start)
    };
    r.extend_from_slice(&ljust_int(a, w_len));
    r.push(b'\t');
    r.extend_from_slice(&ljust_int(b, w_len));
    r.push(b'\t');
    r.extend_from_slice(&t.isotype);
    r.push(b'\t');
    if o.output_codon {
        r.extend_from_slice(&rev_comp_seq(&t.anticodon));
    } else {
        r.extend_from_slice(&t.anticodon);
    }
    r.push(b'\t');
    let its = introns(t);
    if its.is_empty() {
        r.extend_from_slice(b"0\t0");
    } else {
        let plus = t.strand == b"+";
        let s: Vec<String> = its
            .iter()
            .map(|i| if plus { i.start } else { i.end }.to_string())
            .collect();
        let e: Vec<String> = its
            .iter()
            .map(|i| if plus { i.end } else { i.start }.to_string())
            .collect();
        r.extend_from_slice(s.join(",").as_bytes());
        r.push(b'\t');
        r.extend_from_slice(e.join(",").as_bytes());
    }
    r.push(b'\t');
    r.extend_from_slice(&t.score);
    if get_hmm_score {
        r.extend_from_slice(
            format!(
                "\t{}\t{}",
                fixed(num(&t.hmm_score), 2),
                fixed(num(&t.ss_score), 2)
            )
            .as_bytes(),
        );
    }
    if o.save_source {
        r.push(b'\t');
        r.extend_from_slice(&t.hit_source);
    }
    if isotype_detail(o) {
        r.push(b'\t');
        r.extend_from_slice(&model);
        r.push(b'\t');
        r.extend_from_slice(&score);
        if o.euk_mode() && !o.mito_model.is_empty() {
            t.category = typ.clone();
            if typ == b"cyto" {
                r.extend_from_slice(b"\tcytosolic");
            } else {
                r.push(b'\t');
                r.extend_from_slice(&typ);
            }
        }
    }
    if !o.mito_mode() {
        let mut note = b"\t".to_vec();
        if t.is_pseudo() {
            note.extend_from_slice(b"pseudo");
        }
        if o.detail {
            let sep = |n: &mut B| {
                if n.as_slice() != b"\t" {
                    n.push(b',');
                }
            };
            if (o.euk_mode() || o.bact_mode() || o.arch_mode())
                && !o.no_isotype
                && !model.is_empty()
                && t.isotype != UNDEF_ISOTYPE
                && model != t.isotype
            {
                let m = model.as_slice();
                let iso = t.isotype.as_slice();
                let skip = (matches!(m, b"iMet" | b"fMet" | b"Ile2") && iso == b"Met")
                    || (matches!(m, b"LeuTAA" | b"LeuTAG")
                        && (iso == b"Leu" || iso == b"Undet")
                        && typ == b"mito")
                    || (matches!(m, b"SerGCT" | b"SerTGA")
                        && (iso == b"Ser" || iso == b"Undet")
                        && typ == b"mito");
                if !skip {
                    sep(&mut note);
                    note.extend_from_slice(
                        format!("IPD:{}", fixed(num(&iso_score) - num(&score), 2)).as_bytes(),
                    );
                }
            }
            if t.is_trunc() {
                sep(&mut note);
                note.extend_from_slice(&t.trunc);
            }
            if o.search_mode == b"archaea" && !its.is_empty() {
                let ci = its.iter().filter(|i| i.typ == b"CI").count();
                let nci = its.iter().filter(|i| i.typ == b"NCI").count();
                if ci > 0 {
                    sep(&mut note);
                    note.extend_from_slice(b"CI");
                }
                if nci > 0 {
                    sep(&mut note);
                    note.extend_from_slice(format!("NCI:{nci}").as_bytes());
                }
            }
        }
        r.extend_from_slice(&note);
    }
    if o.mito_mode() {
        let mut note = B::new();
        if !t.category.is_empty() && o.detail {
            note = replace_all(&t.category, b"mito_", b"");
            if !t.note.is_empty() {
                note.push(if t.note.first() == Some(&b'(') {
                    b' '
                } else {
                    b';'
                });
                note.extend_from_slice(&t.note);
            }
        } else if !t.note.is_empty() && o.detail {
            note = t.note.clone();
        }
        r.push(b'\t');
        r.extend_from_slice(&note);
    }
    r.push(b'\n');
    r
}

fn replace_all(s: &[u8], from: &[u8], to: &[u8]) -> B {
    let mut out = B::new();
    let mut i = 0;
    while i < s.len() {
        if s[i..].starts_with(from) {
            out.extend_from_slice(to);
            i += from.len();
        } else {
            out.push(s[i]);
            i += 1;
        }
    }
    out
}

/// `save_allStruct_output`
pub fn all_struct(o: &Opts, get_hmm_score: bool, t: &mut Trna) -> B {
    let ruler: B = b"    *    |".repeat(20);
    let seqlen = t.seq.len() as i64;
    let _ = t.highest_score_model();
    let plus = t.strand == b"+";
    let mut b = cat(&[&t.seqname, format!(".trna{} ", t.id).as_bytes()]);
    let (a, e) = if plus {
        (t.start, t.end)
    } else {
        (t.end, t.start)
    };
    b.extend_from_slice(format!("({a}-{e})\tLength: {seqlen} bp\nType: ").as_bytes());
    b.extend_from_slice(&t.isotype);
    b.push(b'\t');
    if o.output_codon {
        b.extend_from_slice(b"Codon: ");
        b.extend_from_slice(&rev_comp_seq(&t.anticodon));
        b.extend_from_slice(b" at ");
    } else {
        b.extend_from_slice(b"Anticodon: ");
        b.extend_from_slice(&t.anticodon);
        b.extend_from_slice(b" at ");
    }
    if t.anticodon == UNDEF_ANTICODON {
        b.extend_from_slice(b"0-0 (0-0)\t");
    } else {
        let acs: Vec<(i64, i64)> = t
            .ac_pos
            .iter()
            .map(|a| (a.borrow().rel_start, a.borrow().rel_end))
            .collect();
        let rel: Vec<String> = acs.iter().map(|(s, e)| format!("{s}-{e}")).collect();
        b.extend_from_slice(rel.join(",").as_bytes());
        for (i, (s, _)) in acs.iter().enumerate() {
            b.extend_from_slice(if i == 0 { b" (" } else { b"," });
            if plus {
                b.extend_from_slice(format!("{}-{}", s + t.start - 1, s + t.start + 1).as_bytes());
            } else {
                b.extend_from_slice(format!("{}-{}", t.end - s + 1, t.end - s - 1).as_bytes());
            }
            if i == acs.len() - 1 {
                b.extend_from_slice(b")\t");
            }
        }
    }
    b.extend_from_slice(b"Score: ");
    b.extend_from_slice(&t.score);
    b.push(b'\n');
    let its = introns(t);
    for i in &its {
        b.extend_from_slice(format!("Possible intron: {}-{} ", i.rel_start, i.rel_end).as_bytes());
        if plus {
            b.extend_from_slice(format!("({}-{})\n", i.start, i.end).as_bytes());
        } else {
            b.extend_from_slice(format!("({}-{})\n", i.end, i.start).as_bytes());
        }
    }
    let mut line = B::new();
    let note: &[u8] = match (t.is_pseudo(), t.is_trunc()) {
        (true, true) => b"Possible truncation, pseudogene",
        (true, false) => b"Possible pseudogene",
        (false, true) => b"Possible truncation",
        _ => b"",
    };
    line.extend_from_slice(note);
    if get_hmm_score {
        if !note.is_empty() {
            line.extend_from_slice(b": ");
        }
        line.extend_from_slice(
            format!(
                "HMM Sc={}\tSec struct Sc={}",
                fixed(num(&t.hmm_score), 2),
                fixed(num(&t.ss_score), 2)
            )
            .as_bytes(),
        );
    }
    if o.mito_mode() {
        if !t.category.is_empty() {
            let mut n = replace_all(&t.category, b"_", b" ");
            n = replace_all(&n, b"mito ", b"");
            n = replace_all(&n, b"ac", b"anticodon");
            if let Some(c) = n.first_mut() {
                *c = c.to_ascii_uppercase();
            }
            if !t.note.is_empty() {
                n.push(if t.note.first() == Some(&b'(') {
                    b' '
                } else {
                    b';'
                });
                n.extend_from_slice(&t.note);
            }
            line.extend_from_slice(b"Note: ");
            line.extend_from_slice(&n);
        } else if !t.note.is_empty() {
            line.extend_from_slice(b"Note: ");
            line.extend_from_slice(&t.note);
        }
    }
    if !line.is_empty() {
        b.extend_from_slice(&line);
        b.push(b'\n');
    }
    if !o.arch_mode() {
        b.extend_from_slice(b"     ");
        b.extend_from_slice(substr(&ruler, 0, seqlen - 1));
        b.push(b'\n');
        b.extend_from_slice(&cat(&[b"Seq: ", &t.seq, b"\nStr: ", &t.ss, b"\n\n"]));
    } else {
        b.extend_from_slice(b"     ");
        b.extend_from_slice(substr(&ruler, 0, t.mat_seq.len() as i64 - 1));
        b.push(b'\n');
        b.extend_from_slice(&cat(&[b"Seq: ", &t.mat_seq, b"\nStr: ", &t.mat_ss, b"\n"]));
        if uc(&t.seq) != uc(&t.mat_seq) {
            let mut pre = uc(&t.seq);
            for i in &its {
                let is = uc(substr(&t.seq, i.rel_start - 1, i.rel_end - i.rel_start + 1));
                if !is.is_empty()
                    && let Some(p) = memchr::memmem::find(&pre, &is)
                {
                    pre = cat(&[&pre[..p], b"[", &is, b"]", &pre[p + is.len()..]]);
                }
            }
            b.extend_from_slice(&cat(&[b"Pre: ", &pre, b"\n\n"]));
        } else {
            b.push(b'\n');
        }
    }
    b
}

/// `write_tRNA_sequence`
pub fn trna_fasta(t: &Trna) -> B {
    let mut b = cat(&[
        b">",
        &t.seqname,
        format!(".trna{} ", t.id).as_bytes(),
        &t.seqname,
        format!(":{}-{} (", t.start, t.end).as_bytes(),
        &t.strand,
        b") ",
        &t.isotype,
        b" (",
        &t.anticodon,
        format!(") {} bp Sc: ", t.seq.len()).as_bytes(),
        &t.score,
    ]);
    b.extend_from_slice(if t.is_pseudo() {
        b" Possible pseudogene\n"
    } else {
        b"\n"
    });
    for c in t.seq.chunks(60) {
        b.extend_from_slice(&uc(c));
        b.push(b'\n');
    }
    b
}

/// `save_Acedb_from_secpass`
fn acedb(o: &Opts, one_let: Option<&B>, t: &Trna) -> B {
    let mut b = cat(&[
        b"Sequence\t",
        &t.seqname,
        b"\nSubsequence\t",
        &t.trnascan_id,
        format!(" {} {}\n\n", t.start, t.end).as_bytes(),
        b"Sequence\t",
        &t.trnascan_id,
        b"\nSource\t\t",
        &t.seqname,
        b"\n",
    ]);
    let its = introns(t);
    if let Some(i) = its.first() {
        b.extend_from_slice(format!("Source_Exons\t1 {}\n", i.rel_start - 1).as_bytes());
        b.extend_from_slice(
            format!(
                "Source_Exons\t{} {}\n",
                i.rel_end + 1,
                (t.end - t.start).abs() + 1
            )
            .as_bytes(),
        );
    }
    b.extend_from_slice(&cat(&[
        b"Brief_identification tRNA-",
        &t.isotype,
        b"\nTranscript tRNA \"",
    ]));
    if o.output_codon {
        b.extend_from_slice(&rev_comp_seq(&t.anticodon));
    } else {
        b.extend_from_slice(&t.anticodon);
    }
    b.extend_from_slice(&cat(&[
        b" ",
        &t.isotype,
        b" ",
        one_let.map(|v| v.as_slice()).unwrap_or(b""),
        b"\"\nScore ",
        PROGRAM_ID.as_bytes(),
        b" ",
        &t.score,
        b"\n",
    ]));
    if t.is_pseudo() {
        b.extend_from_slice(
            format!(
                "Remark \"Likely pseudogene (HMM Sc={} / Sec struct Sc={})\"\n",
                fixed(num(&t.hmm_score), 2),
                fixed(num(&t.ss_score), 2)
            )
            .as_bytes(),
        );
    }
    b.push(b'\n');
    b
}

/// The Met/iMet/fMet/Ile2 decision of `output_tRNA`, `write_bed` and `write_gff`; true if the
/// isotype changed.
fn met_isotype(t: &mut Trna) -> bool {
    let (typ, model, score, _) = t.highest_score_model();
    if t.isotype == b"Met"
        && typ == b"cyto"
        && matches!(model.as_slice(), b"iMet" | b"fMet" | b"Ile2")
    {
        t.isotype = model;
        return true;
    }
    if t.isotype == b"Met"
        && typ == b"cyto"
        && !matches!(model.as_slice(), b"Met" | b"iMet" | b"fMet")
    {
        t.sort_models_by_name();
        let (_, met, _) = t.model_hit(b"cyto", &t.isotype.clone());
        let (_, ile2, _) = t.model_hit(b"cyto", b"Ile2");
        let (met, ile2, score) = (num(&met), num(&ile2), num(&score));
        if ile2 > 0.0
            && met > 0.0
            && score - ile2 <= 5.0
            && ile2 - met >= 5.0
            && num(&t.score) > 50.0
        {
            t.isotype = b"Ile2".to_vec();
            return true;
        }
    }
    false
}

impl Run {
    /// `get_models`: the cytosolic isotype model names (without their domain prefix) and the
    /// mitochondrial ones.
    fn iso_model_names(&self) -> Result<(BTreeSet<B>, BTreeSet<B>), Die> {
        let mut cyto = BTreeSet::new();
        for m in Run::models_from_db(&self.cm.isotype_cm_db_file_path)? {
            cyto.insert(match ISO_PREFIX.captures(&m) {
                Some(c) => c[1].to_vec(),
                None => m,
            });
        }
        let mut mito = BTreeSet::new();
        if self.opts.euk_mode() && !self.opts.mito_model.is_empty() {
            for m in Run::models_from_db(&self.cm.mito_isotype_cm_db_file_path)? {
                mito.insert(m);
            }
        }
        Ok((cyto, mito))
    }

    fn isotype_header(&self, cyto: &BTreeSet<B>, mito: &BTreeSet<B>) -> B {
        let mut b = b"tRNAscanID\tAnticodon_predicted_isotype".to_vec();
        for m in cyto {
            b.push(b'\t');
            b.extend_from_slice(m);
        }
        if self.opts.euk_mode() && !self.opts.mito_model.is_empty() {
            for m in mito {
                b.extend_from_slice(b"\tmito_");
                b.extend_from_slice(m);
            }
        }
        b.push(b'\n');
        b
    }

    fn isotype_line(&self, cyto: &BTreeSet<B>, mito: &BTreeSet<B>, t: &mut Trna) -> B {
        let mut b = cat(&[
            &t.seqname,
            format!(".trna{}\t", t.id).as_bytes(),
            &t.isotype,
        ]);
        t.sort_models_by_name();
        for m in cyto {
            let (model, score, _) = t.model_hit(b"cyto", m);
            b.push(b'\t');
            b.extend_from_slice(if model.is_empty() { b"-999" } else { &score });
        }
        if self.opts.euk_mode() && !self.opts.mito_model.is_empty() {
            for m in mito {
                let (model, score, _) = t.model_hit(b"mito", m);
                b.push(b'\t');
                b.extend_from_slice(if model.is_empty() { b"-999" } else { &score });
            }
        }
        b.push(b'\n');
        b
    }

    /// `output_tRNA`: the results of the current sequence.
    pub fn output_trna(&mut self) -> Result<(), Die> {
        let get_hmm = self.cm.get_hmm_score;
        let mut cyto = BTreeSet::new();
        let mut mito = BTreeSet::new();
        if !self.opts.no_isotype {
            self.iso_int.open_read();
            (cyto, mito) = self.iso_model_names()?;
            self.iso_int.read_models();
        }
        let mut iso_fh: Option<Fh> = None;
        let mut ss_fh: Option<Fh> = None;
        if !self.opts.isotype_specific_file.is_empty() {
            iso_fh = Some(
                self.io
                    .open_append(&self.opts.isotype_specific_file.clone())?,
            );
        }
        if self.opts.save_all_struct {
            ss_fh = Some(self.io.open_append(&self.opts.all_struct_file.clone())?);
        }
        let mut out_fh = self.io.open_append(&self.opts.out_file.clone())?;
        if !self.opts.output_fasta_file.is_empty() {
            // tRNAscan-SE never closes this handle: reopening it (here) closes the old one
            self.fasta_fh = None;
            self.fasta_fh = Some(self.io.open_append(&self.opts.output_fasta_file.clone())?);
        }
        let positions: Vec<usize> = self.sp_ref().indexes.iter().map(|i| i.pos).collect();
        let mut t = Trna::new();
        for pos in positions {
            self.sp_ref().get_trna(pos, &mut t);
            if !self.opts.no_isotype {
                self.iso_int.get_next_trna(&mut t);
            }
            met_isotype(&mut t);
            if !self.opts.results_to_stdout {
                let l = cat(&[
                    &t.trnascan_id,
                    b":  ",
                    &self.opts.second_pass_label,
                    b" type= ",
                    &t.isotype,
                    b"\t Score= ",
                    &t.score,
                ]);
                self.log.broadcast(&mut self.io, &l);
            }
            if let Some(h) = ss_fh.as_mut() {
                let b = all_struct(&self.opts, get_hmm, &mut t);
                self.io.write(h, &b);
            }
            if let Some(mut h) = self.fasta_fh.take() {
                let b = trna_fasta(&t);
                self.io.write(&mut h, &b);
                self.fasta_fh = Some(h);
            }
            if !self.printed_header {
                self.max_seq_name_width = (t.src_seqid.len() + 1).max(8);
                self.max_seq_len_width = t.src_seqlen.to_string().len();
            }
            let line = tab_line(
                &self.opts,
                get_hmm,
                &mut t,
                self.max_seq_name_width,
                self.max_seq_len_width,
            );
            self.cm.tab_results.push(line.clone());
            if self.opts.ace_output {
                let b = acedb(&self.opts, self.gc.one_let.get(&t.isotype), &t);
                self.io.write(&mut out_fh, &b);
            } else {
                if !(self.opts.brief_output || self.printed_header) {
                    let h = results_header(
                        &self.opts,
                        get_hmm,
                        self.max_seq_name_width,
                        self.max_seq_len_width,
                    );
                    self.io.write(&mut out_fh, &h);
                    if let Some(f) = iso_fh.as_mut() {
                        let h = self.isotype_header(&cyto, &mito);
                        self.io.write(f, &h);
                    }
                    self.printed_header = true;
                }
                self.io.write(&mut out_fh, &line);
                if let Some(f) = iso_fh.as_mut() {
                    let l = self.isotype_line(&cyto, &mito, &mut t);
                    self.io.write(f, &l);
                }
            }
        }
        self.io.close(out_fh);
        if let Some(h) = ss_fh {
            self.io.close(h);
        }
        if let Some(h) = iso_fh {
            self.io.close(h);
        }
        if !self.opts.no_isotype {
            self.iso_int.close();
        }
        Ok(())
    }

    /// The tRNAs of the current sequence in BED or GFF order, with the isotype decisions of the
    /// output.
    fn sorted_trnas(&mut self) -> Vec<Trna> {
        self.sp().sort_bed();
        let no_iso = self.opts.no_isotype;
        if !no_iso {
            self.iso_int.sort_by_id();
            self.iso_int.open_read();
        }
        let positions: Vec<usize> = self.sp_ref().indexes.iter().map(|i| i.pos).collect();
        let mut v = Vec::new();
        for pos in positions {
            let mut t = Trna::new();
            self.sp_ref().get_trna(pos, &mut t);
            if !no_iso {
                let id = cat(&[&t.seqname, b".t", &pad_num(t.id, 6)]);
                let k = self.iso_int.bsearch(&id);
                if k > -1 {
                    let p = self.iso_int.indexes[k as usize].0;
                    self.iso_int.get_trna(p, &mut t);
                    if met_isotype(&mut t) {
                        t.trnascan_id = cat(&[
                            &t.seqname,
                            format!(".tRNA{}-", t.id).as_bytes(),
                            &t.isotype,
                            &t.anticodon,
                        ]);
                    }
                }
            }
            v.push(t);
        }
        if !no_iso {
            self.iso_int.close();
        }
        v
    }

    /// `write_bed`
    pub fn write_bed(&mut self) -> Result<(), Die> {
        let f = self.opts.bed_file.clone();
        let mut h = self.io.open_append(&f)?;
        let mut b = B::new();
        for t in self.sorted_trnas() {
            let sc = (num(&t.score) * 10.0).clamp(f64::NEG_INFINITY, 1000.0);
            let sc = if sc < 0.0 { 0.0 } else { sc };
            b.extend_from_slice(&t.seqname);
            b.extend_from_slice(format!("\t{}\t{}\t", t.start - 1, t.end).as_bytes());
            b.extend_from_slice(&t.trnascan_id);
            b.extend_from_slice(format!("\t{}\t", fmt_nv(sc)).as_bytes());
            b.extend_from_slice(&t.strand);
            let its = introns(&t);
            b.extend_from_slice(
                format!("\t{}\t{}\t0\t{}\t", t.start - 1, t.end, its.len() + 1).as_bytes(),
            );
            if its.is_empty() {
                b.extend_from_slice(format!("{},\t0,\n", t.end - t.start + 1).as_bytes());
            } else {
                let mut sizes = String::new();
                let mut starts = String::from("0,");
                if t.strand == b"+" {
                    let mut prev = 1;
                    for i in &its {
                        sizes.push_str(&format!("{},", i.rel_start - prev));
                        starts.push_str(&format!("{},", i.rel_end));
                        prev = i.rel_end + 1;
                    }
                    sizes.push_str(&format!("{},", t.end - its[its.len() - 1].end));
                } else {
                    let mut prev = t.seq.len() as i64;
                    for i in its.iter().rev() {
                        sizes.push_str(&format!("{},", prev - i.rel_end));
                        starts.push_str(&format!("{},", prev - i.rel_start + 1));
                        prev = i.rel_start;
                    }
                    sizes.push_str(&format!("{},", its[0].rel_start - 1));
                }
                b.extend_from_slice(format!("{sizes}\t{starts}\n").as_bytes());
            }
        }
        self.io.write(&mut h, &b);
        self.io.close(h);
        Ok(())
    }

    /// `write_gff`
    pub fn write_gff(&mut self) -> Result<(), Die> {
        let f = self.opts.gff_file.clone();
        let mut h = self.io.open_append(&f)?;
        let mut b = b"##gff-version 3\n".to_vec();
        for t in self.sorted_trnas() {
            let biotype: &[u8] = if t.is_pseudo() {
                b"pseudogene"
            } else {
                b"tRNA"
            };
            let id = cat(&[&t.seqname, format!(".trna{}", t.id).as_bytes()]);
            let exon =
                |b: &mut B, s: &dyn std::fmt::Display, e: &dyn std::fmt::Display, n: usize| {
                    b.extend_from_slice(&t.seqname);
                    b.extend_from_slice(format!("\ttRNAscan-SE\texon\t{s}\t{e}\t.\t").as_bytes());
                    b.extend_from_slice(&t.strand);
                    b.extend_from_slice(b"\t.\tID=");
                    b.extend_from_slice(&id);
                    b.extend_from_slice(format!(".exon{n};Parent=").as_bytes());
                    b.extend_from_slice(&id);
                    b.extend_from_slice(b";\n");
                };
            b.extend_from_slice(&cat(&[&t.seqname, b"\ttRNAscan-SE\t", biotype]));
            b.extend_from_slice(format!("\t{}\t{}\t", t.start, t.end).as_bytes());
            b.extend_from_slice(&cat(&[
                &t.score,
                b"\t",
                &t.strand,
                b"\t.\tID=",
                &id,
                b";Name=",
                &t.trnascan_id,
                b";isotype=",
                &t.isotype,
                b";anticodon=",
                &t.anticodon,
                b";gene_biotype=",
                biotype,
                b";\n",
            ]));
            let its = introns(&t);
            if its.is_empty() {
                exon(&mut b, &t.start, &t.end, 1);
            } else if t.strand == b"+" {
                let mut s = t.start;
                for (k, i) in its.iter().enumerate() {
                    exon(&mut b, &s, &(i.start - 1), k + 1);
                    s = i.end + 1;
                }
                exon(&mut b, &s, &t.end, its.len() + 1);
            } else {
                let mut e = t.end;
                for (k, i) in its.iter().enumerate() {
                    exon(&mut b, &(i.end + 1), &e, k + 1);
                    e = i.start - 1;
                }
                exon(&mut b, &t.start, &e, its.len() + 1);
            }
        }
        self.io.write(&mut h, &b);
        self.io.close(h);
        Ok(())
    }
}
