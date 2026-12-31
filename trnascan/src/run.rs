//! A run of tRNAscan-SE: the main script's flow (the first pass, then the second pass sequence by
//! sequence), with its state in one place.

use crate::Die;
use crate::cm::Cm;
use crate::conf::Conf;
use crate::fpresult::FpResult;
use crate::gcode::GeneticCode;
use crate::intresult::IntResults;
use crate::io::{Fh, Io};
use crate::log::Log;
use crate::multiresult::MultiResults;
use crate::opts::{CREDITS, Opts, RELEASE_DATE, VERSION};
use crate::search::Engine;
use crate::seq::{SeqFile, write_fasta};
use crate::stats::Stats;
use crate::trna::{B, Trna};
use crate::utils::pad_num;

pub struct Run {
    pub io: Io,
    pub log: Log,
    pub opts: Opts,
    pub conf: Conf,
    pub cm: Cm,
    pub gc: GeneticCode,
    pub stats: Stats,
    pub seq_file: SeqFile,
    pub fp_result: FpResult,
    /// the second pass's tRNAs of the current sequence (`$sp_int_results`)
    pub sp_int: IntResults,
    /// the same after the truncation search (`$sp_trunc_int_results`), which then stands in
    /// for it (`$global_vars->{sp_int_results}`)
    pub sp_trunc: IntResults,
    pub use_trunc: bool,
    pub iso_int: MultiResults,
    pub fp_trnas: Vec<Trna>,
    pub engine: Engine,
    pub pid: u32,
    pub keep_tscan_repeats: bool,
    pub wrote_pid_file: bool,
    /// ScanResult.pm's globals: header printed, column widths
    pub printed_header: bool,
    pub max_seq_name_width: usize,
    pub max_seq_len_width: usize,
    /// the content of `tmp_trnaseq_file`
    pub tmp_trnaseq: B,
    /// the -a output, which tRNAscan-SE never closes between sequences
    pub fasta_fh: Option<Fh>,
    /// the input files when there are several (read as one)
    pub inputs: Vec<B>,
    /// output files `check_output_file` has yet to create (see `set_options`)
    pub deferred_outputs: Option<Vec<B>>,
    /// wall time and count of each kind of search (`print_profile`)
    pub prof: std::collections::BTreeMap<String, (f64, u64)>,
    started: std::time::Instant,
    /// the tRNAs of the intron scan (`$sp_tRNAs`)
    pub sp_trnas: Vec<Trna>,
    /// `find_intron`'s pattern (it depends on the configuration)
    pub intron_re: Option<regex::bytes::Regex>,
}

impl Run {
    pub fn new() -> Run {
        Run {
            io: Io::new(),
            log: Log::default(),
            opts: Opts::default(),
            conf: Conf::new(),
            cm: Cm::new(),
            gc: GeneticCode::default(),
            stats: Stats::default(),
            seq_file: SeqFile::new(b"\\S*", false),
            fp_result: FpResult::new(),
            sp_int: IntResults::default(),
            sp_trunc: IntResults::default(),
            use_trunc: false,
            iso_int: MultiResults::default(),
            fp_trnas: Vec::new(),
            engine: Engine::default(),
            pid: std::process::id(),
            keep_tscan_repeats: false,
            wrote_pid_file: false,
            printed_header: false,
            max_seq_name_width: 0,
            max_seq_len_width: 0,
            tmp_trnaseq: B::new(),
            fasta_fh: None,
            inputs: Vec::new(),
            deferred_outputs: None,
            prof: Default::default(),
            started: std::time::Instant::now(),
            sp_trnas: Vec::new(),
            intron_re: None,
        }
    }

    /// The current second-pass results (`$global_vars->{sp_int_results}`).
    pub fn sp(&mut self) -> &mut IntResults {
        if self.use_trunc {
            &mut self.sp_trunc
        } else {
            &mut self.sp_int
        }
    }

    pub fn sp_ref(&self) -> &IntResults {
        if self.use_trunc {
            &self.sp_trunc
        } else {
            &self.sp_int
        }
    }

    pub fn conf_s(&self, key: &str) -> B {
        self.conf.gets(key)
    }

    /// `temp_dir/tscanPID` followed by `rest`.
    pub fn temp_name(&self, rest: &str) -> B {
        let mut v = self.conf.gets("temp_dir");
        v.extend_from_slice(format!("/tscan{}{}", self.pid, rest).as_bytes());
        v
    }

    /// The whole run; the exit status.
    pub fn main(&mut self, args: Vec<B>) -> Result<i32, Die> {
        if let Some(code) = self.set_options(args)? {
            return Ok(code);
        }
        let (k, s) = (self.opts.seq_key.clone(), self.opts.start_at_key);
        self.seq_file.set_key(&k, s);
        if let Some(flag) = self.opts.legacy {
            let m = format!(
                "mmhm-trnascan: {flag} runs tRNAscan-SE's legacy search (tRNAscan 1.4, EufindtRNA or COVE), which this port does not include.\nUse the Infernal searches (the default), or tRNAscan-SE itself for the legacy modes.\n"
            );
            return Err(Die::new(m.into_bytes(), 3));
        }
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(self.search_threads())
            .build_global();
        let (o, c) = (&self.opts, &self.conf);
        self.cm.set_file_paths(o, c);
        self.cm.check_lib_files(&self.opts)?;
        let idir = self.conf.gets("infernal_dir");
        self.cm.set_infernal_bin(&idir);
        let gcf = self.opts.gc_file.clone();
        self.gc = GeneticCode::read(if self.opts.alt_gcode {
            Some(&gcf)
        } else {
            None
        })?;
        if self.opts.save_stats {
            self.stats.file_name = self.opts.stats_file.clone();
        }
        self.initialize_process()?;
        if self.opts.tscan_mode || self.opts.eufind_mode || self.opts.infernal_fp {
            self.first_pass_prescan()?;
        }
        if self.stats.numscanned == 0
            && (self.opts.eufind_mode || self.opts.tscan_mode || self.opts.infernal_fp)
        {
            let mut m;
            if self.opts.seq_key != b"\\S*" {
                m = b"\nNo FASTA sequences matching '".to_vec();
                m.extend_from_slice(&self.opts.raw_seq_key);
                m.extend_from_slice(b"' key found\n\n");
            } else if self.opts.multiple_files {
                m = b"\nFATAL: No sequences in FASTA format found in ".to_vec();
                m.extend_from_slice(&self.opts.argv.join(&b", "[..]));
                m.extend_from_slice(b"\n\n");
            } else {
                m = b"\nFATAL: No sequences in FASTA format found in file ".to_vec();
                m.extend_from_slice(&self.opts.fasta_file);
                m.extend_from_slice(b"\n\n");
            }
            return Err(Die::new(m, 255));
        } else if self.opts.cove_mode() || self.opts.infernal_mode() {
            self.run_cm_scan()?;
        }
        self.stats.end_sp_timer();
        if self.opts.save_stats {
            let hits = self.fp_result.get_hit_count();
            let mut tab = std::mem::take(&mut self.cm.tab_results);
            let b = self.stats.final_stats(&self.opts, hits, &mut tab);
            self.cm.tab_results = tab;
            let f = self.stats.file_name.clone();
            self.io.append_once(&f, &b)?;
        }
        self.log.finish_process(&mut self.io);
        self.cleanup();
        Ok(0)
    }

    /// The threads the searches run on, as Infernal's: `--cpu` (tRNAscan-SE's --thread) or
    /// Infernal's default of 4 ($INFERNAL_NCPU), at most the machine's CPUs; 0 is serial.
    pub fn search_threads(&self) -> usize {
        let cpus = std::thread::available_parallelism().map_or(1, |n| n.get());
        let want = if self.cm.infernal_thread >= 0 {
            self.cm.infernal_thread as usize
        } else {
            std::env::var("INFERNAL_NCPU")
                .ok()
                .and_then(|v| v.trim().parse().ok())
                .unwrap_or(4)
        };
        want.min(cpus).max(1)
    }

    /// With $MMHM_TRNASCAN_PROFILE set: the wall time of each kind of search, on stderr.
    pub fn print_profile(&mut self) {
        if std::env::var_os("MMHM_TRNASCAN_PROFILE").is_none() {
            return;
        }
        let mut s = format!(
            "# search wall time ({} threads)\n",
            rayon::current_num_threads()
        );
        let mut tot = 0.0;
        for (k, (t, n)) in &self.prof {
            s.push_str(&format!("{t:10.3} s {n:7} x {k}\n"));
            tot += t;
        }
        s.push_str(&format!(
            "{tot:10.3} s searches\n{:10.3} s run\n",
            self.started.elapsed().as_secs_f64()
        ));
        self.io.err(s.as_bytes());
    }

    /// `initialize_process`
    fn initialize_process(&mut self) -> Result<(), Die> {
        if !self.opts.quiet_mode {
            let mut m = format!(
                "\ntRNAscan-SE v.{VERSION} ({RELEASE_DATE}) - scan sequences for transfer RNAs\n"
            )
            .into_bytes();
            m.extend_from_slice(CREDITS.as_bytes());
            self.io.err(&m);
            let r = self.display_run_options();
            self.io.err(&r);
        }
        self.stats.start_fp_timer();
        if self.opts.save_stats {
            let mut host = crate::log::hostname();
            crate::perl::chomp(&mut host);
            let mut b =
                format!("\ntRNAscan-SE v.{VERSION} ({RELEASE_DATE}) scan results (on host ")
                    .into_bytes();
            b.extend_from_slice(&host);
            b.extend_from_slice(b")\nStarted: ");
            b.extend_from_slice(&crate::log::date());
            b.push(b'\n');
            b.extend_from_slice(&self.display_run_options());
            let f = self.stats.file_name.clone();
            self.io.append_once(&f, &b)?;
        }
        Ok(())
    }

    /// The files the sequence file reads: the input, or the inputs one after another.
    fn open_seq_file(&mut self) -> Result<(), Die> {
        let shown = self.opts.fasta_file.clone();
        let paths = if self.opts.multiple_files {
            self.inputs.clone()
        } else {
            vec![shown.clone()]
        };
        self.seq_file.open(&shown, &paths)
    }

    /// `first_pass_prescan` (the Infernal first pass)
    fn first_pass_prescan(&mut self) -> Result<(), Die> {
        self.log.status(
            &mut self.io,
            b"Phase I: Searching for tRNAs with HMM-enabled Infernal",
        );
        self.open_seq_file()?;
        let mut start_index: i64 = 1;
        while self.seq_file.read_fasta(0) {
            if self.opts.cove_mode() || self.opts.infernal_mode() {
                let mut l = format!("Scanned seqs: {} (at ", self.stats.numscanned).into_bytes();
                l.extend_from_slice(&self.seq_file.seq_name);
                l.push(b')');
                self.log.broadcast(&mut self.io, &l);
            }
            self.stats.numscanned += 1;
            self.stats.first_pass_base_ct += self.seq_file.seq_length;
            loop {
                let mut fa = B::new();
                crate::perl::errno_opened();
                write_fasta(
                    &mut fa,
                    &self.seq_file.seq_name,
                    &self.seq_file.seq_description,
                    &self.seq_file.sequence,
                );
                let name = self.seq_file.seq_name.clone();
                self.first_pass_scan(start_index, &name, fa);
                let mut scanned = true;
                if self.seq_file.seq_buf_overrun {
                    start_index = self.seq_file.buffer_end_index + 1;
                    if self.seq_file.read_more_fasta() {
                        scanned = false;
                    }
                }
                if scanned {
                    break;
                }
            }
            if !self.fp_trnas.is_empty() {
                self.stats.seqs_hit += 1;
                let len = self.seq_file.seq_length;
                let id = self.seq_file.seq_id;
                self.save_firstpass_output(len, id)?;
                self.fp_trnas.clear();
            } else if self.opts.save_missed {
                let mut fa = B::new();
                crate::perl::errno_opened();
                write_fasta(
                    &mut fa,
                    &self.seq_file.seq_name,
                    &self.seq_file.seq_description,
                    &self.seq_file.sequence,
                );
                let f = self.opts.missed_seq_file.clone();
                self.io.append_once(&f, &fa)?;
            }
            self.seq_file.reset_buffer_ct();
            start_index = 1;
        }
        self.seq_file.close();
        self.seq_file.release_memory();
        let l = format!(
            "\n{} seqs scanned, {} seqs had at least one hit.\n{} total tRNAs predicted in first pass scans",
            self.stats.numscanned, self.stats.seqs_hit, self.stats.trnatotal
        );
        self.log.broadcast(&mut self.io, l.as_bytes());
        self.stats.end_fp_timer();
        if self.opts.save_stats {
            let b = self.stats.firstpass_stats();
            let f = self.stats.file_name.clone();
            self.io.append_once(&f, &b)?;
        }
        Ok(())
    }

    /// `save_firstpass_output` (in a CM mode: to the first-pass result file)
    fn save_firstpass_output(&mut self, seq_len: i64, seq_id: i64) -> Result<(), Die> {
        let mut out = B::new();
        for (i, t) in self.fp_trnas.iter().enumerate() {
            let mut triplet = crate::perl::uc(&t.anticodon);
            if self.opts.output_codon {
                triplet = crate::utils::rev_comp_seq(&triplet);
            }
            out.extend_from_slice(&crate::perl::ljust(&t.seqname, 10));
            out.extend_from_slice(format!("\t{}\t{}\t{}\t", i + 1, t.start, t.end).as_bytes());
            out.extend_from_slice(&t.isotype);
            out.push(b'\t');
            out.extend_from_slice(&triplet);
            out.push(b'\t');
            out.extend_from_slice(
                format!(
                    "{seq_id}\t{seq_len}\t{}",
                    crate::perl::fixed(crate::perl::num(&t.score), 2)
                )
                .as_bytes(),
            );
            out.push(b'\t');
            if !t.model.is_empty() {
                out.extend_from_slice(&t.model);
            } else {
                out.extend_from_slice(b"none");
            }
            if self.opts.save_source {
                const SRC: [&str; 4] = ["Inf", "Ts", "Eu", "Bo"];
                let k = crate::perl::num(&t.hit_source) as usize;
                out.push(b'\t');
                out.extend_from_slice(SRC.get(k).copied().unwrap_or("").as_bytes());
            }
            out.push(b'\n');
            self.stats.fpass_trna_base_ct += (t.end - t.start).abs() + 1;
        }
        self.fp_result.append(&mut self.io, &out)
    }

    /// `prep_for_secpass_only`
    fn prep_for_secpass_only(&mut self) -> Result<(), Die> {
        self.open_seq_file()?;
        let mut out = B::new();
        while self.seq_file.read_fasta(0) {
            if self.seq_file.seq_length == 0 {
                // tRNAscan-SE writes a candidate for an empty record too, and its second pass
                // then loops for ever looking for its sequence (Sequence.pm:376-378). Left out,
                // the record is read and counted but not scanned, as when a first pass finds
                // nothing in it (-E, -B, -A).
                self.stats.numscanned += 1;
                continue;
            }
            out.extend_from_slice(&self.seq_file.seq_name);
            out.extend_from_slice(
                format!(
                    "\t1\t1\t{}\t???\t???\t{}\t{} C none\n",
                    self.seq_file.seq_length, self.seq_file.seq_id, self.seq_file.seq_length
                )
                .as_bytes(),
            );
            self.stats.numscanned += 1;
        }
        self.fp_result.append(&mut self.io, &out)?;
        self.seq_file.close();
        Ok(())
    }

    pub fn next_candidate(&mut self, seqinfo_flag: bool, seq_ct: usize, t: &mut Trna) {
        let pad = self.opts.padding;
        let pad_mode = self.opts.eufind_mode || self.opts.infernal_fp;
        self.fp_result.get_next_trna_candidate(
            &mut self.io,
            pad,
            pad_mode,
            seqinfo_flag,
            seq_ct,
            t,
        );
    }

    /// `get_tRNA_sequence` with its messages when the sequence cannot be found.
    pub fn get_trna_sequence(&mut self, t: &mut Trna) -> Result<bool, Die> {
        let up = crate::perl::num(&self.conf.gets("upstream_len")) as i64;
        let down = crate::perl::num(&self.conf.gets("downstream_len")) as i64;
        let lib_dir = self.conf.gets("lib_dir");
        if self.seq_file.get_trna_sequence(up, down, t, &lib_dir)? {
            return Ok(true);
        }
        let mut l = b"Missed ".to_vec();
        l.extend_from_slice(&t.seqname);
        l.extend_from_slice(
            b" using quick index. Rewinding seq file and trying again with slow search...",
        );
        self.log.broadcast(&mut self.io, &l);
        self.seq_file.seekpos(0);
        let mut l = b"Could not find ".to_vec();
        l.extend_from_slice(&t.seqname);
        l.extend_from_slice(b" in ");
        l.extend_from_slice(&self.opts.fasta_file);
        self.log.warning(&mut self.io, &l);
        self.log
            .broadcast(&mut self.io, b"Skipping to next tRNA hit...");
        Ok(false)
    }

    /// `run_cm_scan`
    fn run_cm_scan(&mut self) -> Result<(), Die> {
        self.stats.start_sp_timer();
        let label = self.opts.second_pass_label.clone();
        if self.opts.tscan_mode || self.opts.eufind_mode || self.opts.infernal_fp {
            let mut l = b"Phase II: ".to_vec();
            l.extend_from_slice(&label);
            l.extend_from_slice(b" verification of candidate tRNAs detected with first-pass scan");
            self.log.status(&mut self.io, &l);
        } else {
            let mut l = b"Running ".to_vec();
            l.extend_from_slice(&label);
            l.extend_from_slice(b" analysis");
            self.log.status(&mut self.io, &l);
            if !self.opts.use_prev_ts_run {
                self.prep_for_secpass_only()?;
            }
        }
        let mut seqinfo_flag = false;
        let mut curseq_trnact: i64 = 0;
        self.open_seq_file()?;
        self.fp_result.index_results(&mut seqinfo_flag);
        let indexes: Vec<B> = self.fp_result.indexes.iter().map(|r| r.1.clone()).collect();
        self.fp_result.open_file();
        for (seq_ct, seq_name) in indexes.iter().enumerate() {
            self.use_trunc = false;
            self.sp_int.open_write();
            let mut l = b"Scanning ".to_vec();
            l.extend_from_slice(seq_name);
            self.log.broadcast(&mut self.io, &l);
            self.prepare_multi_trnas_to_scan(seqinfo_flag, seq_ct)?;
            let found = if self.opts.mito_mode() {
                self.analyze_mito(seqinfo_flag, seq_ct, seq_name, &mut curseq_trnact)?
            } else if self.opts.alternate_mode() {
                self.analyze_alternate(seqinfo_flag, seq_ct, seq_name, &mut curseq_trnact)?
            } else if self.opts.infernal_mode() {
                self.analyze_with_cmsearch(seqinfo_flag, seq_ct, seq_name, &mut curseq_trnact)?
            } else {
                0
            };
            self.stats.total_secpass_ct += found;
            if curseq_trnact > 0 && self.cm.check_for_introns && self.prepare_intron_scan()? {
                self.scan_noncanonical_introns(seq_name)?;
            }
            if curseq_trnact > 0 {
                if self.opts.euk_mode() || self.opts.bact_mode() || self.opts.arch_mode() {
                    self.truncated_trna_search(seq_name)?;
                    if !self.opts.no_isotype {
                        self.isotype_cmsearch()?;
                    }
                }
                self.output_trna()?;
            }
            if !self.opts.bed_file.is_empty() && curseq_trnact > 0 {
                self.write_bed()?;
            }
            if !self.opts.gff_file.is_empty() && curseq_trnact > 0 {
                self.write_gff()?;
            }
            self.sp_int.clear_index();
            curseq_trnact = 0;
        }
        self.fp_result.close_file();
        self.seq_file.close();
        if self.stats.total_secpass_ct == 0 && !self.opts.quiet_mode {
            self.io.err(b"No tRNAs found.\n\n");
        }
        Ok(())
    }

    /// `prepare_multi_tRNAs_to_scan`: the candidates' sequences into `tmp_trnaseq_file`, their
    /// flanks into the flanking file.
    fn prepare_multi_trnas_to_scan(
        &mut self,
        seqinfo_flag: bool,
        seq_ct: usize,
    ) -> Result<(), Die> {
        self.tmp_trnaseq.clear();
        crate::perl::errno_opened();
        let mut t = Trna::new();
        self.fp_result.reset_current_seq();
        self.next_candidate(seqinfo_flag, seq_ct, &mut t);
        self.fp_result.open_flanking_write();
        while !t.seqname.is_empty() {
            self.get_trna_sequence(&mut t)?;
            self.stats.secpass_base_ct += t.len();
            let mut name = t.seqname.clone();
            name.extend_from_slice(b".t");
            name.extend_from_slice(&pad_num(t.id, 6));
            let desc = self.seq_file.seq_description.clone();
            write_fasta(&mut self.tmp_trnaseq, &name, &desc, &t.seq);
            self.fp_result.write_trna_flanking(&t);
            self.seq_file.release_memory();
            self.next_candidate(seqinfo_flag, seq_ct, &mut t);
        }
        self.fp_result.close_flanking();
        Ok(())
    }

    /// `prepare_intron_scan`: each tRNA with its flanks into `tmp_trnaseq_file`.
    fn prepare_intron_scan(&mut self) -> Result<bool, Die> {
        let mut ret = true;
        self.tmp_trnaseq.clear();
        crate::perl::errno_opened();
        let idx: Vec<usize> = self.sp_int.indexes.iter().map(|i| i.pos).collect();
        let mut sp_trnas = Vec::new();
        for pos in idx {
            let mut t = Trna::new();
            self.sp_int.get_trna(pos, &mut t);
            let orig = t.seq.clone();
            self.get_trna_sequence(&mut t)?;
            if crate::perl::uc(&orig) != crate::perl::uc(&t.seq) {
                ret = false;
                let mut l = b"tRNA sequence does not match for intron scan: ".to_vec();
                l.extend_from_slice(&t.trnascan_id);
                l.push(b' ');
                l.extend_from_slice(&t.seqname);
                l.extend_from_slice(format!(":{}-{}", t.start, t.end).as_bytes());
                self.log.error(&mut self.io, &l);
            }
            let mut padded = t.upstream.clone();
            padded.extend_from_slice(&t.seq);
            padded.extend_from_slice(&t.downstream);
            let mut name = t.seqname.clone();
            name.extend_from_slice(b".trna");
            name.extend_from_slice(&pad_num(t.id, 6));
            let id = t.trnascan_id.clone();
            write_fasta(&mut self.tmp_trnaseq, &name, &id, &padded);
            sp_trnas.push(t);
            self.seq_file.release_memory();
        }
        self.sp_trnas = sp_trnas;
        Ok(ret)
    }

    /// `cleanup`: the temporary files (none on disk here) and the -Y file. tRNAscan-SE runs
    /// `rm -f PREFIX.pid` whether or not it wrote that file (tRNAscan-SE:607), so it deletes
    /// any file of that name; the port removes it only when this run wrote it.
    fn cleanup(&mut self) {
        if !self.wrote_pid_file {
            return;
        }
        let mut pidf = self.opts.fafile.clone();
        pidf.extend_from_slice(b".pid");
        let _ = std::fs::remove_file(crate::io::path(&pidf));
    }
}

impl Default for Run {
    fn default() -> Self {
        Self::new()
    }
}
