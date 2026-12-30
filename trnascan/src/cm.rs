//! The covariance-model settings of a run (CM.pm: initialize, set_defaults, set_file_paths,
//! check_lib_files): cutoffs from the configuration file and the model files of the search mode.

use std::collections::BTreeMap;

use crate::Die;
use crate::conf::Conf;
use crate::opts::Opts;
use crate::trna::B;

#[derive(Default)]
pub struct Cm {
    pub check_for_introns: bool,
    pub check_for_split_halves: bool,
    pub skip_pseudo_filter: bool,
    pub get_hmm_score: bool,
    pub main_cm_file_path: BTreeMap<B, B>,
    pub main_ns_cm_file_path: BTreeMap<B, B>,
    pub cove_cm_file_path: B,
    pub intron_cm_file_path: BTreeMap<B, B>,
    pub arch_five_half_cm_file_path: B,
    pub arch_three_half_cm_file_path: B,
    pub pselc_cm_file_path: B,
    pub eselc_cm_file_path: B,
    pub isotype_cm_db_file_path: B,
    pub mito_isotype_cm_db_file_path: B,
    pub isotype_cm_file_paths: BTreeMap<B, B>,
    pub isotype_cm_cutoff: BTreeMap<B, B>,
    pub infernal_thread: i64,
    /// the tabular result lines of the run (`tab_results`), for the -m summary
    pub tab_results: Vec<B>,
    pub cm_mode: B,
    pub cm_cutoff: B,
    pub organelle_cm_cutoff: B,
    pub infernal_fp_cutoff: B,
    pub max_trna_length: B,
    pub max_cove_trna_length: i64,
    pub max_cmsearch_trna_length: B,
    pub min_trna_no_intron: B,
    pub min_intron_length: B,
    pub min_cove_pseudo_filter_score: B,
    pub min_cmsearch_pseudo_filter_score: B,
    pub min_ss_score: B,
    pub min_hmm_score: B,
    pub nci_scan_cutoff: B,
    pub bhb_cm_cutoff: B,
    pub split_trna_scan_cutoff: B,
    pub half_trna_cutoff: B,
    pub left_splicing_len: B,
    pub right_splicing_len: B,
    /// `$cm->CM_mode`, set from the options at the end of set_options
    pub mode: B,
    /// infernal_dir/cmsearch and infernal_dir/cmscan, as the logged command lines name them
    pub cmsearch_bin: B,
    pub cmscan_bin: B,
}

impl Cm {
    pub fn new() -> Cm {
        Cm {
            infernal_thread: -1,
            cmsearch_bin: b"cmsearch".to_vec(),
            cmscan_bin: b"cmscan".to_vec(),
            ..Cm::default()
        }
    }

    pub fn infernal_mode(&self) -> bool {
        self.mode == b"infernal"
    }

    pub fn cove_mode(&self) -> bool {
        self.mode == b"cove"
    }

    /// `set_defaults`
    pub fn set_defaults(&mut self, c: &Conf) {
        self.cm_mode = c.gets("cm_mode");
        self.cm_cutoff = c.gets("cm_cutoff");
        self.organelle_cm_cutoff = c.gets("organelle_cm_cutoff");
        self.infernal_fp_cutoff = c.gets("infernal_fp_cutoff");
        self.max_trna_length = c.gets("max_tRNA_length");
        self.max_cove_trna_length = crate::perl::num(&c.gets("max_cove_tRNA_length")) as i64;
        self.max_cmsearch_trna_length = c.gets("max_cmsearch_tRNA_length");
        self.min_trna_no_intron = c.gets("min_tRNA_no_intron");
        self.min_intron_length = c.gets("min_intron_length");
        self.min_cove_pseudo_filter_score = c.gets("min_cove_pseudo_filter_score");
        self.min_cmsearch_pseudo_filter_score = c.gets("min_cmsearch_pseudo_filter_score");
        self.min_ss_score = c.gets("min_ss_score");
        self.min_hmm_score = c.gets("min_hmm_score");
        self.nci_scan_cutoff = c.gets("nci_scan_cutoff");
        self.bhb_cm_cutoff = c.gets("BHB_cm_cutoff");
        self.split_trna_scan_cutoff = c.gets("split_tRNA_scan_cutoff");
        self.half_trna_cutoff = c.gets("half_tRNA_cutoff");
        self.left_splicing_len = c.gets("left_splicing_len");
        self.right_splicing_len = c.gets("right_splicing_len");
        if let Some(t) = c.table(b"isotype_cm_cutoff") {
            for (k, v) in t {
                self.isotype_cm_cutoff.insert(k.clone(), v.clone());
            }
        }
    }

    /// `set_infernal_bin`, without its checks of the executables (this port runs none).
    pub fn set_infernal_bin(&mut self, dir: &[u8]) {
        let mut s = dir.to_vec();
        s.extend_from_slice(b"/cmsearch");
        self.cmsearch_bin = s;
        let mut s = dir.to_vec();
        s.extend_from_slice(b"/cmscan");
        self.cmscan_bin = s;
    }

    /// `set_file_paths`
    pub fn set_file_paths(&mut self, o: &Opts, c: &Conf) {
        let sub = |k: &str, s: &str| c.sub(k, s).map(|v| v.to_vec()).unwrap_or_default();
        let inf = self.infernal_mode();
        let cove = self.cove_mode();
        let put = |m: &mut BTreeMap<B, B>, k: &str, v: B| {
            m.insert(k.as_bytes().to_vec(), v);
        };
        if o.euk_mode() {
            if inf {
                put(
                    &mut self.main_cm_file_path,
                    "Domain",
                    sub("cm", "eukaryota"),
                );
                put(&mut self.main_cm_file_path, "SeC", sub("euk_cm", "SeC"));
                put(
                    &mut self.main_ns_cm_file_path,
                    "Domain",
                    sub("cm", "eukaryota-ns"),
                );
                self.cove_cm_file_path = sub("cove_cm", "eukaryota");
            } else if cove {
                put(
                    &mut self.main_cm_file_path,
                    "Domain",
                    sub("cove_cm", "eukaryota"),
                );
                put(
                    &mut self.main_ns_cm_file_path,
                    "Domain",
                    sub("cove_cm", "eukaryota-ns"),
                );
            }
            self.isotype_cm_db_file_path = sub("isotype_cm", "eukaryota");
            if !o.mito_model.is_empty() {
                self.mito_isotype_cm_db_file_path = c
                    .table(b"mito_cm")
                    .and_then(|t| t.get(&o.mito_model))
                    .cloned()
                    .unwrap_or_default();
            }
        } else if o.bact_mode() {
            if inf {
                put(&mut self.main_cm_file_path, "Domain", sub("cm", "bacteria"));
                put(&mut self.main_cm_file_path, "SeC", sub("bact_cm", "SeC"));
                put(
                    &mut self.main_ns_cm_file_path,
                    "Domain",
                    sub("cm", "bacteria-ns"),
                );
                self.cove_cm_file_path = sub("cove_cm", "bacteria");
            } else if cove {
                put(
                    &mut self.main_cm_file_path,
                    "Domain",
                    sub("cove_cm", "bacteria"),
                );
                put(
                    &mut self.main_ns_cm_file_path,
                    "Domain",
                    sub("cove_cm", "bacteria-ns"),
                );
            }
            self.isotype_cm_db_file_path = sub("isotype_cm", "bacteria");
        } else if o.arch_mode() {
            if let Some(t) = c.table(b"nci_cm") {
                for (k, v) in t {
                    self.intron_cm_file_path.insert(k.clone(), v.clone());
                }
            }
            self.arch_five_half_cm_file_path = sub("cm", "arch_5h");
            self.arch_three_half_cm_file_path = sub("cm", "arch_3h");
            if inf {
                put(&mut self.main_cm_file_path, "Domain", sub("cm", "archaea"));
                put(&mut self.main_cm_file_path, "SeC", sub("arch_cm", "SeC"));
                put(
                    &mut self.main_ns_cm_file_path,
                    "Domain",
                    sub("cm", "archaea-ns"),
                );
                self.cove_cm_file_path = sub("cove_cm", "archaea");
            } else if o.cove_mode() {
                put(
                    &mut self.main_cm_file_path,
                    "Domain",
                    sub("cove_cm", "archaea"),
                );
                put(
                    &mut self.main_ns_cm_file_path,
                    "Domain",
                    sub("cove_cm", "archaea-ns"),
                );
            }
            self.isotype_cm_db_file_path = sub("isotype_cm", "archaea");
        } else if o.mito_mode() {
            if inf {
                let mut k = b"mito_cm_".to_vec();
                k.extend_from_slice(&o.mito_model);
                if let Some(t) = c.table(&k) {
                    for (iso, v) in t {
                        self.main_cm_file_path.insert(iso.clone(), v.clone());
                    }
                }
            }
        } else if o.general_mode() {
            if inf {
                put(&mut self.main_cm_file_path, "general", sub("cm", "general"));
                put(
                    &mut self.main_ns_cm_file_path,
                    "general",
                    sub("cm", "general-ns"),
                );
                self.cove_cm_file_path = sub("cove_cm", "general");
            } else if cove {
                put(
                    &mut self.main_cm_file_path,
                    "general",
                    sub("cove_cm", "general"),
                );
                put(
                    &mut self.main_ns_cm_file_path,
                    "general",
                    sub("cove_cm", "general-ns"),
                );
            }
        } else if o.organelle_mode() {
            if inf {
                put(
                    &mut self.main_cm_file_path,
                    "general",
                    sub("cm", "general1415"),
                );
                put(
                    &mut self.main_ns_cm_file_path,
                    "general",
                    sub("cm", "general1415-ns"),
                );
                self.cove_cm_file_path = sub("cove_cm", "general");
            } else if cove {
                put(
                    &mut self.main_cm_file_path,
                    "general",
                    sub("cove_cm", "general"),
                );
                put(
                    &mut self.main_ns_cm_file_path,
                    "general",
                    sub("cove_cm", "general-ns"),
                );
            }
        } else if o.alternate_mode()
            && let Some(t) = c.table(b"alt_cm")
        {
            for (k, v) in t {
                self.main_cm_file_path.insert(k.clone(), v.clone());
            }
        }
        if inf {
            let s = self
                .main_cm_file_path
                .get(&b"SeC"[..])
                .cloned()
                .unwrap_or_default();
            self.pselc_cm_file_path = s.clone();
            self.eselc_cm_file_path = s;
        } else if cove {
            self.pselc_cm_file_path = sub("cove_cm", "PSELC");
            self.eselc_cm_file_path = sub("cove_cm", "ESELC");
        }
    }

    /// `check_lib_files`
    pub fn check_lib_files(&self, o: &Opts) -> Result<(), Die> {
        let readable = |p: &[u8]| std::fs::File::open(crate::io::path(p)).is_ok();
        let fail = |p: &[u8]| {
            let mut m = b"FATAL: Unable to open ".to_vec();
            m.extend_from_slice(p);
            m.extend_from_slice(b" covariance model file\n\n");
            Die::new(m, crate::ERRNO_DIE)
        };
        let one = |p: &[u8]| {
            if !p.is_empty() && !readable(p) {
                Err(fail(p))
            } else {
                Ok(())
            }
        };
        for p in self.main_cm_file_path.values() {
            one(p)?;
        }
        for p in self.main_ns_cm_file_path.values() {
            one(p)?;
        }
        one(&self.cove_cm_file_path)?;
        one(&self.pselc_cm_file_path)?;
        one(&self.eselc_cm_file_path)?;
        for db in [
            &self.isotype_cm_db_file_path,
            &self.mito_isotype_cm_db_file_path,
        ] {
            if !db.is_empty() {
                let mut i1f = db.clone();
                i1f.extend_from_slice(b".i1f");
                if !readable(db) || !crate::io::path(&i1f).exists() {
                    return Err(fail(db));
                }
            }
        }
        for p in self.isotype_cm_file_paths.values() {
            one(p)?;
        }
        if o.arch_mode() && (self.infernal_mode() || self.cove_mode()) {
            for p in self.intron_cm_file_path.values() {
                one(p)?;
            }
            one(&self.arch_five_half_cm_file_path)?;
            one(&self.arch_three_half_cm_file_path)?;
        }
        Ok(())
    }
}
