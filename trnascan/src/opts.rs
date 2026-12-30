//! The command line (set_options in tRNAscan-SE, Options.pm): every option, its checks and
//! their messages in tRNAscan-SE's order, and the run summary printed at the start.

use crate::Die;
use crate::getopt::{self, Kind, Spec, Val};
use crate::perl::{lc, num};
use crate::run::Run;
use crate::trna::B;
use crate::utils::print_filename;

pub const VERSION: &str = "2.0.12";
pub const RELEASE_DATE: &str = "Nov 2022";
pub const PROGRAM_ID: &str = "tRNAscan-SE-2.0.12";
pub const DEFAULT_CONF: &str = "/usr/local/bin/tRNAscan-SE.conf";

pub const USAGE: &str = include_str!("text/usage.txt");
pub const ALL_OPTIONS: &str = include_str!("text/help.txt");

pub const CREDITS: &str = "Copyright (C) 2022 Patricia Chan and Todd Lowe\n                   University of California Santa Cruz\nFreely distributed under the GNU General Public License (GPLv3)\n\n";

/// The errno Perl's die leaves as exit status after the configuration file was read
/// (the terminal check of the last successful open: ENOTTY).
pub const ENOTTY: i32 = 25;

/// Whether two names are one existing file (same device and inode, so links and other
/// spellings of the path count).
fn same_file(a: &[u8], b: &[u8]) -> bool {
    use std::os::unix::fs::MetadataExt;
    match (
        std::fs::metadata(crate::io::path(a)),
        std::fs::metadata(crate::io::path(b)),
    ) {
        (Ok(x), Ok(y)) => x.dev() == y.dev() && x.ino() == y.ino(),
        _ => false,
    }
}

#[derive(Clone, Debug)]
pub struct Opts {
    pub fafile: B,
    pub fasta_file: B,
    /// the input files as given (Perl's @ARGV after option parsing)
    pub argv: Vec<B>,
    /// every file the run reads that an output name could name: the sequence files, the
    /// configuration file and the -g genetic code file (see `refuse_input_as_output`)
    pub inputs: Vec<B>,
    pub multiple_files: bool,
    pub out_file: B,
    pub results_to_stdout: bool,
    pub ace_output: bool,
    pub brief_output: bool,
    pub quiet_mode: bool,
    pub display_progress: bool,
    pub save_progress: bool,
    pub log_file: B,
    pub seq_key: B,
    pub raw_seq_key: B,
    pub start_at_key: bool,
    pub tscan_mode: bool,
    pub eufind_mode: bool,
    pub strict_params: bool,
    pub infernal_fp: bool,
    pub cm_mode: B,
    pub hmm_filter: bool,
    pub second_pass_label: B,
    pub search_mode: B,
    pub no_isotype: bool,
    pub mito_model: B,
    pub alt_gcode: bool,
    pub gc_file: B,
    pub save_stats: bool,
    pub stats_file: B,
    pub detail: bool,
    pub save_odd_struct: bool,
    pub odd_struct_file: B,
    pub save_all_struct: bool,
    pub bed_file: B,
    pub gff_file: B,
    pub output_fasta_file: B,
    pub all_struct_file: B,
    pub isotype_specific_file: B,
    pub split_fragment_file: B,
    pub save_verbose: bool,
    pub verb_file: B,
    pub save_firstpass_res: bool,
    pub firstpass_result_file: B,
    pub firstpass_flanking_file: B,
    pub secondpass_int_result_file: B,
    pub isotype_int_result_file: B,
    pub truncated_int_result_file: B,
    pub use_prev_ts_run: bool,
    pub padding: i64,
    pub save_falsepos: bool,
    pub falsepos_file: B,
    pub save_missed: bool,
    pub missed_seq_file: B,
    pub save_source: bool,
    pub output_codon: bool,
    pub max_int_len: i64,
    pub prompt_for_overwrite: bool,
    /// a mode this port does not run (-L, -C, -t, -e), set once tRNAscan-SE's own checks pass
    pub legacy: Option<&'static str>,
}

impl Default for Opts {
    fn default() -> Self {
        let s = |x: &str| x.as_bytes().to_vec();
        Opts {
            fafile: B::new(),
            fasta_file: B::new(),
            argv: Vec::new(),
            inputs: Vec::new(),
            multiple_files: false,
            out_file: s("-"),
            results_to_stdout: true,
            ace_output: false,
            brief_output: false,
            quiet_mode: false,
            display_progress: false,
            save_progress: false,
            log_file: B::new(),
            seq_key: B::new(),
            raw_seq_key: B::new(),
            start_at_key: false,
            tscan_mode: true,
            eufind_mode: true,
            strict_params: true,
            infernal_fp: false,
            cm_mode: s("cove"),
            hmm_filter: false,
            second_pass_label: s("Cove"),
            search_mode: B::new(),
            no_isotype: false,
            mito_model: B::new(),
            alt_gcode: false,
            gc_file: B::new(),
            save_stats: false,
            stats_file: B::new(),
            detail: false,
            save_odd_struct: false,
            odd_struct_file: B::new(),
            save_all_struct: false,
            bed_file: B::new(),
            gff_file: B::new(),
            output_fasta_file: B::new(),
            all_struct_file: B::new(),
            isotype_specific_file: B::new(),
            split_fragment_file: B::new(),
            save_verbose: false,
            verb_file: B::new(),
            save_firstpass_res: false,
            firstpass_result_file: B::new(),
            firstpass_flanking_file: B::new(),
            secondpass_int_result_file: B::new(),
            isotype_int_result_file: B::new(),
            truncated_int_result_file: B::new(),
            use_prev_ts_run: false,
            padding: 10,
            save_falsepos: false,
            falsepos_file: B::new(),
            save_missed: false,
            missed_seq_file: B::new(),
            save_source: false,
            output_codon: false,
            max_int_len: 200,
            prompt_for_overwrite: true,
            legacy: None,
        }
    }
}

impl Opts {
    pub fn euk_mode(&self) -> bool {
        self.search_mode == b"euk"
    }
    pub fn bact_mode(&self) -> bool {
        self.search_mode == b"bacteria"
    }
    pub fn arch_mode(&self) -> bool {
        self.search_mode == b"archaea"
    }
    pub fn mito_mode(&self) -> bool {
        self.search_mode == b"mito"
    }
    pub fn mito_mammal_mode(&self) -> bool {
        self.mito_mode() && self.mito_model == b"mammal"
    }
    pub fn mito_vert_mode(&self) -> bool {
        self.mito_mode() && self.mito_model == b"vert"
    }
    pub fn alternate_mode(&self) -> bool {
        self.search_mode == b"alt"
    }
    pub fn organelle_mode(&self) -> bool {
        self.search_mode == b"organelle"
    }
    pub fn general_mode(&self) -> bool {
        self.search_mode == b"general"
    }
    pub fn cove_mode(&self) -> bool {
        self.cm_mode == b"cove"
    }
    pub fn infernal_mode(&self) -> bool {
        self.cm_mode == b"infernal"
    }
}

const SPECS: &[Spec] = &[
    Spec {
        names: &["conf", "c"],
        kind: Kind::Str,
    },
    Spec {
        names: &["log", "l"],
        kind: Kind::Str,
    },
    Spec {
        names: &["help", "h"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["quiet", "q"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["hitsrc", "y"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["breakdown", "H"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["Y"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["progress", "d"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["nopseudo", "D"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["codons"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["forceow", "Q"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["nomerge"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["euk", "E"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["bact", "B"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["arch", "A"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["organ", "O"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["general", "G"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["mito", "M"],
        kind: Kind::Str,
    },
    Spec {
        names: &["legacy", "L"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["inf", "I"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["isocm", "S"],
        kind: Kind::Str,
    },
    Spec {
        names: &["alt", "U"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["mt"],
        kind: Kind::Str,
    },
    Spec {
        names: &["eufind", "e"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["tscan", "t"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["cove", "C"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["mid"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["max"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["gencode", "g"],
        kind: Kind::Str,
    },
    Spec {
        names: &["output", "o"],
        kind: Kind::Str,
    },
    Spec {
        names: &["stats", "m"],
        kind: Kind::Str,
    },
    Spec {
        names: &["struct", "f"],
        kind: Kind::Str,
    },
    Spec {
        names: &["bed", "b"],
        kind: Kind::Str,
    },
    Spec {
        names: &["gff", "j"],
        kind: Kind::Str,
    },
    Spec {
        names: &["fasta", "a"],
        kind: Kind::Str,
    },
    Spec {
        names: &["isospecific", "s"],
        kind: Kind::Str,
    },
    Spec {
        names: &["acedb"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["brief"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["fsres", "r"],
        kind: Kind::Str,
    },
    Spec {
        names: &["verbose", "v"],
        kind: Kind::Str,
    },
    Spec {
        names: &["w"],
        kind: Kind::Str,
    },
    Spec {
        names: &["falsepos", "F"],
        kind: Kind::Str,
    },
    Spec {
        names: &["missed"],
        kind: Kind::Str,
    },
    Spec {
        names: &["detail"],
        kind: Kind::Flag,
    },
    Spec {
        names: &["prefix", "p"],
        kind: Kind::Str,
    },
    Spec {
        names: &["match"],
        kind: Kind::Str,
    },
    Spec {
        names: &["search"],
        kind: Kind::Str,
    },
    Spec {
        names: &["emode"],
        kind: Kind::Str,
    },
    Spec {
        names: &["tmode"],
        kind: Kind::Str,
    },
    Spec {
        names: &["score", "X"],
        kind: Kind::Float,
    },
    Spec {
        names: &["iscore"],
        kind: Kind::Float,
    },
    Spec {
        names: &["pad", "z"],
        kind: Kind::Int,
    },
    Spec {
        names: &["len"],
        kind: Kind::Int,
    },
    Spec {
        names: &["thread"],
        kind: Kind::Int,
    },
];

/// The option variables of set_options (`$opt_*`), as Perl holds them.
struct OptVars {
    p: getopt::Parsed,
}

impl OptVars {
    fn text(&self, name: &str) -> B {
        match self.p.get(name) {
            Some(Val::Text(t)) => t.clone(),
            Some(Val::Int(i)) => i.to_string().into_bytes(),
            Some(Val::Flag) => b"1".to_vec(),
            None => B::new(),
        }
    }
    /// A flag or number option's value (0 if not given).
    fn flag(&self, name: &str) -> bool {
        self.p.get(name).is_some()
    }
    fn int(&self, name: &str, default: i64) -> i64 {
        match self.p.get(name) {
            Some(Val::Int(i)) => *i,
            Some(Val::Text(t)) => num(t) as i64,
            Some(Val::Flag) => 1,
            None => default,
        }
    }
    /// A float option: its text and numeric value, or the default.
    fn float(&self, name: &str, default: f64) -> (B, f64) {
        match self.p.get(name) {
            Some(Val::Text(t)) => (t.clone(), num(t)),
            Some(Val::Int(i)) => (i.to_string().into_bytes(), *i as f64),
            Some(Val::Flag) => (b"1".to_vec(), 1.0),
            None => (crate::perl::fmt_nv(default).into_bytes(), default),
        }
    }
}

fn die(msg: &str) -> Die {
    Die::new(msg.as_bytes().to_vec(), ENOTTY)
}

fn conflict(what: &str) -> Die {
    die(&format!(
        "FATAL: Conflicting search options have been selected. {what}\n"
    ))
}

fn cat(a: &[u8], b: &str) -> B {
    let mut v = a.to_vec();
    v.extend_from_slice(b.as_bytes());
    v
}

fn perl_true(s: &[u8]) -> bool {
    !s.is_empty() && s != b"0"
}

impl Run {
    /// `check_output_file`: ask before overwriting a file (unless -Q), then create it.
    pub fn check_output_file(&mut self, fname: &[u8]) -> Result<(), Die> {
        if let Some(d) = self.deferred_outputs.as_mut() {
            d.push(fname.to_vec());
            return Ok(());
        }
        self.refuse_input_as_output(fname)?;
        let exists = crate::io::path(fname).exists();
        if exists && self.opts.prompt_for_overwrite {
            let mut m = b"\nWARNING: ".to_vec();
            m.extend_from_slice(fname);
            m.extend_from_slice(
                b" exists already.\n\n (O)verwrite file, (A)ppend to file, or (Q)uit program? ",
            );
            self.io.flush_stdout();
            self.io.err(&m);
            let mut ans = read_answer();
            while !matches!(ans, Some(b'A' | b'O' | b'Q' | b'a' | b'o' | b'q')) {
                self.io
                    .err(b"\nReply (O)verwrite (A)ppend, or (Q)uit [O/A/Q]: ");
                if ans.is_none() {
                    // tRNAscan-SE asks for ever once standard input has ended; stop instead
                    return Err(Die::new(b"\ntRNAscan-SE aborted.\n\n".to_vec(), ENOTTY));
                }
                ans = read_answer();
            }
            let a = ans.unwrap().to_ascii_uppercase();
            if a == b'Q' {
                return Err(Die::new(b"\ntRNAscan-SE aborted.\n\n".to_vec(), ENOTTY));
            } else if a == b'A' {
                let mut m = b"\n Appending to ".to_vec();
                m.extend_from_slice(fname);
                m.extend_from_slice(b"...\n");
                self.io.err(&m);
                if let Err(e) = std::fs::OpenOptions::new()
                    .append(true)
                    .create(true)
                    .open(crate::io::path(fname))
                {
                    let mut m = b"Unable to open ".to_vec();
                    m.extend_from_slice(fname);
                    m.extend_from_slice(b" for appending. Aborting program.\n");
                    return Err(Die::new(m, e.raw_os_error().unwrap_or(2)));
                }
                return Ok(());
            } else {
                let mut m = b"\n Overwriting ".to_vec();
                m.extend_from_slice(fname);
                m.extend_from_slice(b"...\n");
                self.io.err(&m);
            }
        }
        if fname == b"-" {
            return Ok(());
        }
        match std::fs::File::create(crate::io::path(fname)) {
            Ok(_) => Ok(()),
            Err(e) => Err(Die::new(
                crate::io::unable_write(fname),
                e.raw_os_error().unwrap_or(2),
            )),
        }
    }

    /// A temporary file tRNAscan-SE creates with `check_output_file`: this port keeps it in
    /// memory, but makes sure it could have been written, as Perl would die otherwise.
    pub fn check_temp_file(&mut self, fname: &[u8]) -> Result<(), Die> {
        let p = crate::io::path(fname);
        if p.exists() {
            return Ok(());
        }
        match std::fs::File::create(p) {
            Ok(_) => {
                let _ = std::fs::remove_file(p);
                Ok(())
            }
            Err(e) => Err(Die::new(
                crate::io::unable_write(fname),
                e.raw_os_error().unwrap_or(2),
            )),
        }
    }

    fn tempname(&self, exten: &str) -> B {
        let mut v = self.conf.gets("temp_dir");
        v.extend_from_slice(format!("/tscan{}{}", self.pid, exten).as_bytes());
        v
    }

    /// An output file that is one of the run's inputs is refused before it is prompted for or
    /// opened. tRNAscan-SE has no such check: a default name ("#") can be the input itself
    /// (`-a #` on X.fa names X.fa), and it then asks for ever whether to overwrite it once
    /// standard input has ended, or with -Q truncates the input to 0 bytes.
    pub fn refuse_input_as_output(&self, fname: &[u8]) -> Result<(), Die> {
        if fname == b"-" {
            return Ok(());
        }
        let Some(input) = self.opts.inputs.iter().find(|i| same_file(i, fname)) else {
            return Ok(());
        };
        let mut m = b"\nFATAL: output file ".to_vec();
        m.extend_from_slice(fname);
        if input.as_slice() == fname {
            m.extend_from_slice(b" is also an input file");
        } else {
            m.extend_from_slice(b" is the input file ");
            m.extend_from_slice(input);
        }
        m.extend_from_slice(b"; writing it would destroy the input. Name another output file.\n\n");
        Err(Die::new(m, 3))
    }

    /// `set_options`. Ok(None) to go on; Ok(Some(code)) to stop with that exit status.
    ///
    /// tRNAscan-SE creates the output files as it reads the options. When the options ask for
    /// a legacy search, the files wait until the options are read: a run the port refuses
    /// creates none, and any other outcome (an error included) creates them in the same order.
    pub fn set_options(&mut self, args: Vec<B>) -> Result<Option<i32>, Die> {
        let r = self.set_options_inner(args);
        let Some(pending) = self.deferred_outputs.take() else {
            return r;
        };
        if matches!(r, Ok(None)) && self.opts.legacy.is_some() {
            return r;
        }
        for f in pending {
            self.check_output_file(&f)?;
        }
        r
    }

    fn set_options_inner(&mut self, args: Vec<B>) -> Result<Option<i32>, Die> {
        let mut warns: Vec<B> = Vec::new();
        let p = getopt::parse(SPECS, args, &mut |w| warns.push(w));
        for w in &warns {
            self.io.err(w);
        }
        let argv = p.args.clone();
        let o = OptVars { p };

        if o.flag("help") {
            self.io
                .err(format!("\ntRNAscan-SE {VERSION} ({RELEASE_DATE})\n").as_bytes());
            self.io.err(CREDITS.as_bytes());
            self.io.out(ALL_OPTIONS.as_bytes());
            return Ok(Some(0));
        }
        if argv.is_empty() {
            self.io
                .err(format!("\ntRNAscan-SE {VERSION} ({RELEASE_DATE})\n").as_bytes());
            self.io.err(b"\nFATAL: No sequence file(s) specified.\n");
            self.io.err(USAGE.as_bytes());
            return Ok(Some(1));
        }
        self.opts.argv = argv.clone();

        {
            use std::os::unix::ffi::OsStrExt;
            if let Some(t) = std::env::var_os("TMPDIR")
                && perl_true(t.as_bytes())
            {
                self.conf.set_temp_dir(t.as_bytes());
            }
        }
        let conf_path = {
            let c = o.text("conf");
            if !c.is_empty() {
                c
            } else {
                DEFAULT_CONF.as_bytes().to_vec()
            }
        };
        self.conf.path = conf_path.clone();
        self.opts.inputs = argv.clone();
        self.opts.inputs.push(conf_path.clone());
        if !o.text("gencode").is_empty() {
            self.opts.inputs.push(o.text("gencode"));
        }
        match std::fs::read(crate::io::path(&conf_path)) {
            Ok(text) => self.conf.read(&text, self.pid),
            Err(e) => {
                let mut m = b"Fail to open configuration file ".to_vec();
                m.extend_from_slice(&conf_path);
                m.extend_from_slice(b". Please use -c to specify a local configuration file.\n");
                return Err(Die::new(m, e.raw_os_error().unwrap_or(2)));
            }
        }
        self.cm.set_defaults(&self.conf);

        let mut opt_euk = true;
        let opt_bact = o.flag("bact");
        let opt_arch = o.flag("arch");
        let opt_organ = o.flag("organ");
        let opt_general = o.flag("general");
        let opt_mito = o.text("mito");
        let mut opt_legacy = o.flag("legacy");
        let mut opt_inf = o.flag("inf");
        let opt_isocm = o.text("isocm");
        let opt_alt = o.flag("alt");
        let opt_mt = o.text("mt");
        let mut opt_eufind = o.flag("eufind");
        let mut opt_tscan = o.flag("tscan");
        let opt_cove = o.flag("cove");
        let mut opt_mid = o.flag("mid");
        let opt_max = o.flag("max");
        if opt_legacy || opt_cove || opt_tscan || opt_eufind {
            self.deferred_outputs = Some(Vec::new());
        }

        // fafile: the first input name without its first ".fa" or a final ".seq"
        let mut fafile = argv[0].clone();
        {
            let r = crate::perl::re(r"\.fa|\.seq\z");
            if let Some(m) = r.find(&fafile) {
                let (s, e) = (m.start(), m.end());
                fafile.drain(s..e);
            }
        }
        let prefix = o.text("prefix");
        if !prefix.is_empty() {
            fafile = prefix;
        }
        self.opts.fafile = fafile.clone();
        self.opts.secondpass_int_result_file = self.tempname("_sp.out");
        self.opts.isotype_int_result_file = self.tempname("_iso.out");
        self.opts.truncated_int_result_file = self.tempname("_sp_trunc.out");

        if o.flag("detail") {
            self.opts.detail = true;
        }
        if o.flag("forceow") {
            self.opts.prompt_for_overwrite = false;
        }
        let out = o.text("output");
        if !out.is_empty() {
            self.opts.results_to_stdout = false;
            self.opts.out_file = if out == b"#" {
                cat(&fafile, ".out")
            } else {
                out
            };
            let f = self.opts.out_file.clone();
            self.check_output_file(&f)?;
        }
        if o.flag("acedb") {
            self.opts.ace_output = true;
        }
        if o.flag("brief") {
            self.opts.brief_output = true;
        }
        if o.flag("quiet") {
            self.opts.quiet_mode = true;
            self.log.quiet = true;
        }
        if o.flag("hitsrc") {
            if !opt_mito.is_empty() {
                return Err(conflict("-y cannot be combined with -M."));
            }
            self.opts.save_source = true;
        }
        if o.flag("nopseudo") {
            self.cm.skip_pseudo_filter = true;
        }
        if o.flag("codons") {
            self.opts.output_codon = true;
        }
        let opt_match = o.text("match");
        let opt_search = o.text("search");
        if !opt_match.is_empty() {
            self.opts.raw_seq_key = opt_match.clone();
            self.opts.seq_key = crate::seq::key_regex_source(&opt_match);
        } else if !opt_search.is_empty() {
            self.opts.start_at_key = true;
            self.opts.raw_seq_key = opt_search.clone();
            self.opts.seq_key = crate::seq::key_regex_source(&opt_search);
        } else {
            self.opts.seq_key = b"\\S*".to_vec();
        }
        if !opt_isocm.is_empty() && opt_isocm != b"on" && opt_isocm != b"off" {
            return Err(die(
                "FATAL: Invalid value for --isocm. Please use on or off or leave out the option for default setting\n",
            ));
        }
        if opt_alt {
            if opt_bact || opt_arch || opt_general || !opt_mito.is_empty() {
                return Err(conflict(
                    "-U cannot be combined with other sequence type search option.",
                ));
            }
            if opt_isocm == b"on" {
                return Err(conflict("-U cannot be combined with --isocm."));
            }
            if self.conf.table(b"alt_cm").is_none_or(|t| t.is_empty()) {
                return Err(die(
                    "FATAL: Alternate covariance models are not defined in the configuration file when using -U.\n",
                ));
            }
            opt_inf = true;
            opt_eufind = false;
            opt_tscan = false;
            self.opts.search_mode = b"alt".to_vec();
            opt_euk = false;
            opt_mid = true;
            self.cm.skip_pseudo_filter = true;
            self.opts.no_isotype = true;
            self.opts.cm_mode = b"infernal".to_vec();
        }
        if opt_bact {
            if opt_arch || opt_general || !opt_mito.is_empty() {
                return Err(conflict(
                    "-B cannot be combined with other sequence type search option.",
                ));
            }
            self.opts.search_mode = b"bacteria".to_vec();
            opt_euk = false;
            self.opts.cm_mode = b"infernal".to_vec();
            opt_inf = true;
            self.opts.no_isotype = opt_isocm == b"off";
            if !opt_mt.is_empty() {
                return Err(conflict("-B and --mt cannot be used simultaneously."));
            }
        }
        if opt_arch {
            if opt_bact || opt_general || !opt_mito.is_empty() {
                return Err(conflict(
                    "-A cannot be combined with other sequence type search option.",
                ));
            }
            self.opts.search_mode = b"archaea".to_vec();
            opt_euk = false;
            self.opts.cm_mode = b"infernal".to_vec();
            opt_inf = true;
            self.cm.check_for_introns = true;
            self.opts.no_isotype = opt_isocm == b"off";
            if !opt_mt.is_empty() {
                return Err(conflict("-A and --mt cannot be used simultaneously."));
            }
        }
        if opt_general {
            if opt_bact || opt_arch || !opt_mito.is_empty() {
                return Err(conflict(
                    "-G cannot be combined with other sequence type search option.",
                ));
            }
            if opt_isocm == b"on" {
                return Err(conflict("-G cannot be combined with --isocm."));
            }
            self.opts.search_mode = b"general".to_vec();
            opt_euk = false;
            opt_mid = true;
            self.opts.cm_mode = b"infernal".to_vec();
            opt_inf = true;
            self.opts.no_isotype = true;
        }
        if opt_organ {
            opt_eufind = false;
            opt_tscan = false;
            self.opts.search_mode = b"organelle".to_vec();
            opt_euk = false;
            self.opts.no_isotype = true;
            opt_inf = !opt_cove;
            self.cm.cm_cutoff = self.conf.gets("organelle_cm_cutoff");
            self.cm.skip_pseudo_filter = true;
            if opt_isocm == b"on" {
                return Err(conflict("-O cannot be combined with --isocm."));
            }
        }
        if !opt_mito.is_empty() {
            if opt_bact || opt_arch || opt_general {
                return Err(conflict(
                    "-M cannot be combined with other sequence type search option.",
                ));
            }
            if opt_isocm == b"on" {
                return Err(conflict("-M cannot be combined with --isocm."));
            }
            let mut key = b"mito_cm_".to_vec();
            key.extend_from_slice(&lc(&opt_mito));
            if self.conf.table(&key).is_none_or(|t| t.is_empty()) {
                let mut m = b"FATAL: Mt-tRNA covariance models ".to_vec();
                m.extend_from_slice(&opt_mito);
                m.extend_from_slice(b" are not defined in the configuration file when using -M.\n");
                return Err(Die::new(m, ENOTTY));
            }
            self.opts.search_mode = b"mito".to_vec();
            self.opts.mito_model = lc(&opt_mito);
            opt_euk = false;
            opt_mid = true;
            opt_inf = true;
            self.opts.no_isotype = true;
            if opt_eufind || opt_tscan || opt_cove {
                return Err(conflict("-M is only supported by using Infernal search."));
            }
            self.opts.cm_mode = b"infernal".to_vec();
            self.cm.cm_cutoff = self.conf.gets("organelle_cm_cutoff");
            if self.opts.mito_model == b"mammal" || self.opts.mito_model == b"vert" {
                self.opts.gc_file = self.conf.gets("gc_vert_mito");
                self.opts.alt_gcode = true;
            } else {
                return Err(die(
                    "FATAL: Invalid mitochondrial tRNA option. Only mammal or vert can be used.\n",
                ));
            }
        }
        if opt_euk {
            self.opts.search_mode = b"euk".to_vec();
            self.opts.no_isotype = false;
            if opt_isocm == b"off" {
                self.opts.no_isotype = true;
                if !opt_mt.is_empty() {
                    return Err(conflict("-S and --mt cannot be used simultaneously."));
                }
            } else if !opt_mt.is_empty() {
                let mut k = b"mito_cm_".to_vec();
                k.extend_from_slice(&lc(&opt_mt));
                if self.conf.table(&k).is_none_or(|t| t.is_empty()) {
                    let mut m = b"FATAL: Mt-tRNA covariance models ".to_vec();
                    m.extend_from_slice(&opt_mt);
                    m.extend_from_slice(
                        b" are not defined in the configuration file when using --mt.\n",
                    );
                    return Err(Die::new(m, ENOTTY));
                }
                self.opts.mito_model = opt_mt.clone();
            }
            opt_inf = true;
            self.opts.cm_mode = b"infernal".to_vec();
        }
        if opt_legacy {
            if opt_max || opt_mid {
                return Err(conflict(
                    "-L, --fast, and --max cannot be used simultaneously.",
                ));
            }
            if !opt_mito.is_empty() {
                return Err(conflict("-L cannot be combined with -M."));
            }
            if opt_isocm == b"on" {
                return Err(conflict("-L cannot be combined with --isocm."));
            }
            opt_inf = false;
            self.opts.no_isotype = true;
            self.opts.infernal_fp = false;
            self.opts.cm_mode = b"cove".to_vec();
            if opt_arch {
                self.cm.check_for_introns = false;
            }
        }
        if opt_cove {
            if opt_eufind || opt_tscan || opt_max || opt_mid {
                return Err(conflict(
                    "-t, -e, --fast, --max, and -C cannot be used simultaneously.",
                ));
            }
            if !opt_mito.is_empty() {
                return Err(conflict("-C cannot be combined with -M."));
            }
            if opt_isocm == b"on" {
                return Err(conflict("-C cannot be combined with --isocm."));
            }
            opt_inf = false;
            self.opts.no_isotype = true;
            self.opts.cm_mode = b"cove".to_vec();
            if opt_euk {
                self.opts.infernal_fp = false;
            }
            if opt_arch {
                self.cm.check_for_introns = false;
            }
            self.opts.tscan_mode = false;
            self.opts.eufind_mode = false;
        }
        if opt_tscan {
            self.opts.tscan_mode = true;
            self.opts.strict_params = true;
            opt_inf = false;
            self.opts.no_isotype = true;
            if !opt_cove || !opt_max {
                self.opts.cm_mode = B::new();
            }
            if !opt_eufind {
                self.opts.eufind_mode = false;
            }
            self.opts.secondpass_int_result_file.clear();
            self.opts.isotype_int_result_file.clear();
            self.opts.truncated_int_result_file.clear();
        }
        let opt_tmode = o.text("tmode");
        if !opt_tmode.is_empty() {
            if !opt_tscan && !opt_legacy {
                return Err(conflict("--tmode can only be used with -t or -L."));
            }
            let t = crate::perl::uc(&opt_tmode);
            if t == b"R" || t == b"A" {
                self.opts.strict_params = false;
            } else if t == b"S" {
                self.opts.strict_params = true;
            } else {
                self.io.err(
                    b"\nWARNING: tRNAscan parameter specified with -t option not recognized.\n         Defaulting to strict tRNAscan params\n\n",
                );
                self.opts.strict_params = true;
            }
        }
        if o.flag("nomerge") {
            self.keep_tscan_repeats = true;
        }
        if opt_eufind {
            self.opts.eufind_mode = true;
            if !opt_cove || !opt_max {
                self.opts.cm_mode = B::new();
            }
            opt_inf = false;
            self.opts.no_isotype = true;
            if !opt_tscan {
                self.opts.tscan_mode = false;
            }
            self.opts.secondpass_int_result_file.clear();
            self.opts.isotype_int_result_file.clear();
            self.opts.truncated_int_result_file.clear();
        }
        let opt_emode = o.text("emode");
        if !opt_emode.is_empty() {
            if !opt_eufind && !opt_legacy {
                return Err(conflict("--emode can only be used with -e or -L."));
            }
            let e = crate::perl::uc(&opt_emode);
            if e != b"R" && e != b"N" && e != b"S" {
                self.io.err(
                    b"\nWARNING: EufindtRNA parameter specified with -e option not recognized.\n         Defaulting to relaxed EufindtRNA params\n\n",
                );
            }
        }
        if opt_inf {
            if opt_legacy {
                return Err(conflict("-L and -I cannot be used simultaneously."));
            }
            if opt_eufind || opt_tscan || opt_cove {
                return Err(conflict(
                    "-I, -t, -e, and -C cannot be used simultaneously.",
                ));
            }
            self.opts.tscan_mode = false;
            self.opts.eufind_mode = false;
            if opt_euk || opt_bact || opt_arch {
                self.opts.infernal_fp = true;
            }
            self.opts.cm_mode = b"infernal".to_vec();
            opt_legacy = false;
        }
        if opt_max {
            if opt_eufind
                || opt_tscan
                || opt_cove
                || opt_legacy
                || (opt_mid && num(&opt_mito) != 0.0)
            {
                return Err(conflict(
                    "--max, -t, -e, -C, and -L cannot be used simultaneously.",
                ));
            }
            self.opts.tscan_mode = false;
            self.opts.eufind_mode = false;
            if opt_euk || opt_bact || opt_arch {
                self.opts.infernal_fp = false;
            } else if perl_true(&opt_mito) {
                opt_mid = false;
            }
        }
        if opt_mid {
            if opt_eufind || opt_tscan || opt_cove || opt_legacy || opt_max {
                return Err(conflict(
                    "--fast, -t, -e, -C, and -L cannot be used simultaneously.",
                ));
            }
            if opt_euk || opt_bact || opt_arch {
                self.opts.infernal_fp = false;
            }
            self.opts.hmm_filter = true;
        }
        let opt_iso = o.text("isospecific");
        if !opt_iso.is_empty() {
            if self.opts.no_isotype {
                return Err(conflict(
                    "-s cannot be used when isotype model scan is disabled.",
                ));
            }
            if !opt_mito.is_empty() {
                return Err(conflict("-s cannot be combined with -M."));
            }
            self.opts.isotype_specific_file = self.stdout_or_file(&opt_iso, &fafile, ".iso");
            let f = self.opts.isotype_specific_file.clone();
            self.check_output_file(&f)?;
        }
        if self.opts.no_isotype {
            self.opts.isotype_specific_file.clear();
        }
        let opt_bed = o.text("bed");
        if !opt_bed.is_empty() {
            self.opts.bed_file = self.stdout_or_file(&opt_bed, &fafile, ".bed");
            let f = self.opts.bed_file.clone();
            self.check_output_file(&f)?;
        }
        let opt_gff = o.text("gff");
        if !opt_gff.is_empty() {
            self.opts.gff_file = self.stdout_or_file(&opt_gff, &fafile, ".gff");
            let f = self.opts.gff_file.clone();
            self.check_output_file(&f)?;
        }
        let opt_fasta = o.text("fasta");
        if !opt_fasta.is_empty() {
            self.opts.output_fasta_file = self.stdout_or_file(&opt_fasta, &fafile, ".fa");
            let f = self.opts.output_fasta_file.clone();
            self.check_output_file(&f)?;
        }
        let (_, iscore) = o.float("iscore", 1000.0);
        if iscore != 1000.0 && !opt_eufind && !opt_legacy {
            return Err(conflict("--iscore can only be used with -e or -L."));
        }
        let pad = o.int("pad", 1000);
        if pad != 1000 {
            self.opts.padding = pad;
        }
        let gencode = o.text("gencode");
        if !gencode.is_empty() {
            self.opts.gc_file = gencode;
            self.opts.alt_gcode = true;
        }
        if o.flag("breakdown") {
            if !opt_mito.is_empty() {
                return Err(conflict("-H cannot be combined with -M."));
            }
            self.cm.get_hmm_score = true;
        }
        let opt_stats = o.text("stats");
        if !opt_stats.is_empty() {
            self.opts.save_stats = true;
            self.opts.stats_file = if opt_stats == b"#" {
                cat(&fafile, ".stats")
            } else {
                opt_stats
            };
            let f = self.opts.stats_file.clone();
            self.check_output_file(&f)?;
        }
        let opt_w = o.text("w");
        if !opt_w.is_empty() {
            self.opts.save_odd_struct = true;
            self.opts.odd_struct_file = if opt_w == b"#" {
                cat(&fafile, ".oddstruct")
            } else {
                opt_w
            };
            let f = self.opts.odd_struct_file.clone();
            self.check_output_file(&f)?;
        }
        let opt_struct = o.text("struct");
        if !opt_struct.is_empty() {
            self.opts.save_all_struct = true;
            self.opts.all_struct_file = self.stdout_or_file(&opt_struct, &fafile, ".ss");
            let f = self.opts.all_struct_file.clone();
            self.check_output_file(&f)?;
        }
        let opt_missed = o.text("missed");
        if !opt_missed.is_empty() {
            self.opts.save_missed = true;
            self.opts.missed_seq_file = if opt_missed == b"#" {
                cat(&fafile, ".missed")
            } else {
                opt_missed
            };
            let f = self.opts.missed_seq_file.clone();
            self.check_output_file(&f)?;
        }
        if o.flag("Y") {
            let f = cat(&fafile, ".pid");
            self.check_output_file(&f)?;
            let mut h = self.io.open_write(&f)?;
            self.io
                .write(&mut h, format!("PID={}\n", self.pid).as_bytes());
            self.io.close(h);
            self.wrote_pid_file = true;
        }
        let opt_verbose = o.text("verbose");
        if !opt_verbose.is_empty() {
            self.opts.save_verbose = true;
            let t = self.tempname(".vb");
            self.check_temp_file(&t)?;
            self.opts.verb_file = if opt_verbose == b"#" {
                cat(&fafile, ".verb")
            } else {
                opt_verbose
            };
            let f = self.opts.verb_file.clone();
            self.check_output_file(&f)?;
        }
        let opt_fsres = o.text("fsres");
        if !opt_fsres.is_empty() {
            self.opts.save_firstpass_res = true;
            self.opts.firstpass_result_file = if opt_fsres == b"#" {
                cat(&fafile, ".fpass.out")
            } else {
                opt_fsres
            };
            let f = self.opts.firstpass_result_file.clone();
            self.check_output_file(&f)?;
            self.fp_result.init(&mut self.io, &f, true)?;
        } else {
            let f = self.tempname(".fpass");
            self.opts.firstpass_result_file = f.clone();
            self.check_temp_file(&f)?;
            self.fp_result.init(&mut self.io, &f, false)?;
        }
        self.opts.firstpass_flanking_file = self.tempname("_fp_flanking.out");
        self.fp_result.flanking_file = self.opts.firstpass_flanking_file.clone();
        let opt_fpos = o.text("falsepos");
        if !opt_fpos.is_empty() {
            if !opt_mito.is_empty() {
                return Err(conflict("-F cannot be combined with -M."));
            }
            self.opts.save_falsepos = true;
            if !self.opts.infernal_mode() {
                self.opts.save_source = true;
            }
            self.opts.falsepos_file = if opt_fpos == b"#" {
                cat(&fafile, ".fpos")
            } else {
                opt_fpos
            };
            let f = self.opts.falsepos_file.clone();
            self.check_output_file(&f)?;
        }
        let opt_len = o.int("len", -1);
        if opt_len > 0 {
            self.opts.max_int_len = opt_len;
            if !(self.opts.use_prev_ts_run || self.opts.eufind_mode) {
                self.cm.max_cove_trna_length =
                    (opt_len as f64 + num(&self.cm.min_trna_no_intron)) as i64;
            }
        }
        let opt_log = o.text("log");
        if o.flag("progress") {
            if !self.log.open_file(&mut self.io, b"-")? {
                return Err(die(
                    "FATAL: Unable to open standard out to display program progress\n\n",
                ));
            }
            self.opts.display_progress = true;
        } else if !opt_log.is_empty() {
            self.opts.log_file = if opt_log == b"#" {
                cat(&fafile, ".log")
            } else {
                opt_log
            };
            let f = self.opts.log_file.clone();
            self.check_output_file(&f)?;
            self.log.file_name = f;
            self.log.initialize_log(&mut self.io)?;
            self.opts.save_progress = true;
        } else if !self.log.open_file(&mut self.io, b"/dev/null")? {
            return Err(die(
                "FATAL: Unable to open /dev/null to record program progress\n\n",
            ));
        }
        let (score_text, score) = o.float("score", 1000.0);
        if score != 1000.0 {
            self.cm.cm_cutoff = score_text.clone();
            if score < num(&self.cm.infernal_fp_cutoff) {
                self.cm.infernal_fp_cutoff = score_text;
            }
        }
        let thread = o.int("thread", 999);
        if thread != 999 {
            if thread < 0 {
                return Err(die(
                    "FATAL: Number of threads for running Infernal must be at least 0.\n",
                ));
            }
            if opt_eufind || opt_tscan || opt_cove || opt_legacy {
                return Err(conflict(
                    "--thread, -t, -e, -C, and -L cannot be used simultaneously.",
                ));
            }
            self.cm.infernal_thread = thread;
        }
        if argv.len() == 1 {
            self.opts.multiple_files = false;
            self.opts.fasta_file = argv[0].clone();
        } else {
            self.opts.multiple_files = true;
            let t = self.tempname(".mseq");
            self.check_temp_file(&t)?;
            // `system("cat $filename >> $tmp")` for each: the files are read one after another
            for f in &argv {
                match std::fs::File::open(crate::io::path(f)).and_then(|h| h.metadata()) {
                    Ok(m) if m.is_dir() => self.io.err(&cat(
                        &cat(b"cat: ", &String::from_utf8_lossy(f)),
                        ": Is a directory\n",
                    )),
                    Ok(_) => self.inputs.push(f.clone()),
                    Err(e) => {
                        let why = match e.kind() {
                            std::io::ErrorKind::PermissionDenied => ": Permission denied\n",
                            _ => ": No such file or directory\n",
                        };
                        self.io
                            .err(&cat(&cat(b"cat: ", &String::from_utf8_lossy(f)), why));
                    }
                }
            }
            self.opts.fasta_file = t;
        }
        if self.opts.cove_mode() {
            self.opts.second_pass_label = b"Cove".to_vec();
        }
        if self.opts.infernal_mode() {
            self.opts.second_pass_label = b"Infernal".to_vec();
        }
        // what tRNAscan-SE would now run without Infernal: refused by this port
        if self.opts.tscan_mode || self.opts.eufind_mode {
            self.opts.legacy = Some(if opt_tscan {
                "-t"
            } else if opt_eufind {
                "-e"
            } else {
                "-L"
            });
        } else if !self.opts.infernal_mode() {
            self.opts.legacy = Some(if opt_cove { "-C" } else { "-L" });
        }
        self.cm.mode = self.opts.cm_mode.clone();
        Ok(None)
    }

    /// `#` names the file after the input, `$` and `-` send it to standard output in place of
    /// the tabular results (unless those already go elsewhere).
    fn stdout_or_file(&mut self, val: &[u8], fafile: &[u8], ext: &str) -> B {
        if val == b"#" {
            cat(fafile, ext)
        } else if val == b"$" || val == b"-" {
            if self.opts.results_to_stdout {
                self.opts.results_to_stdout = false;
                self.opts.out_file = b"/dev/null".to_vec();
            }
            b"-".to_vec()
        } else {
            val.to_vec()
        }
    }

    /// `display_run_options`
    pub fn display_run_options(&self) -> B {
        let o = &self.opts;
        let cm = &self.cm;
        let mut s = B::new();
        let mut p = |x: &[u8]| s.extend_from_slice(x);
        p(&[b'-'; 60]);
        p(b"\nSequence file(s) to search:        ");
        p(&o.argv.join(&b", "[..]));
        p(b"\n");
        if o.seq_key != b"\\S*" {
            if o.start_at_key {
                p(b"Starting at sequence name:         ");
            } else {
                p(b"Search only names matching:        ");
            }
            p(&o.raw_seq_key);
            p(b"\n");
        }
        p(b"Search Mode:                       ");
        p(if o.euk_mode() {
            b"Eukaryotic"
        } else if o.bact_mode() {
            b"Bacterial"
        } else if o.arch_mode() {
            b"Archaeal"
        } else if o.mito_mammal_mode() {
            b"Mitochondrial in mammals"
        } else if o.mito_vert_mode() {
            b"Mitochondrial in vertebrates"
        } else if o.organelle_mode() {
            b"Organellar"
        } else if o.general_mode() {
            b"General"
        } else {
            b"Eukaryotic"
        });
        p(b"\nResults written to:                ");
        p(&print_filename(&o.out_file));
        p(b"\nOutput format:                     ");
        p(if o.ace_output {
            b"ACeDB\n"
        } else {
            b"Tabular\n"
        });
        p(b"Searching with:                    ");
        let second = |_: &str| -> bool {
            let m = &o.cm_mode;
            crate::perl::index(m, b"infernal", 0) >= 0 || crate::perl::index(m, b"cove", 0) >= 0
        };
        if o.eufind_mode {
            if o.tscan_mode {
                if second("") {
                    p(b"tRNAscan + EufindtRNA -> ");
                    p(&o.second_pass_label);
                    p(b"\n");
                } else {
                    p(b"tRNAscan + EufindtRNA\n");
                }
            } else if second("") {
                p(b"EufindtRNA->");
                p(&o.second_pass_label);
                p(b"\n");
            } else {
                p(b"EufindtRNA only\n");
            }
        } else if o.tscan_mode {
            if second("") {
                p(b"tRNAscan->");
                p(&o.second_pass_label);
                p(b"\n");
            } else {
                p(b"tRNAscan only\n");
            }
        } else if o.infernal_fp {
            if second("") {
                p(b"Infernal First Pass->");
                p(&o.second_pass_label);
                p(b"\n");
            } else {
                p(b"Infernal First Pass only\n");
            }
        } else {
            p(&o.second_pass_label);
            p(b" single-pass scan\n");
        }
        if o.cm_mode == b"infernal" && !o.infernal_fp {
            if o.hmm_filter {
                p(b"                                   Fast mode\n");
            } else {
                p(b"                                   Maximum sensitivity mode\n");
            }
        }
        let eba = o.euk_mode() || o.bact_mode() || o.arch_mode();
        if !o.no_isotype && eba {
            p(b"Isotype-specific model scan:       Yes\n");
        } else if o.no_isotype && eba {
            p(b"Isotype-specific model scan:       No\n");
        }
        if o.euk_mode() && !o.mito_model.is_empty() {
            p(b"Mito isotype model scan:           ");
            p(&o.mito_model);
            p(b"\n");
        }
        if cm.check_for_introns {
            p(b"Scan for noncanonical introns\n");
        }
        if cm.check_for_split_halves {
            p(b"Scan for fragments of split tRNAs\n");
        }
        for (i, path) in cm.main_cm_file_path.values().enumerate() {
            if i == 0 {
                p(b"Covariance model:                  ");
            } else {
                p(b"                                   ");
            }
            p(path);
            p(b"\n");
        }
        let cut = num(&cm.cm_cutoff);
        let org = o.mito_mode() || o.organelle_mode();
        if (!org && cut != num(&self.conf.gets("cm_cutoff")))
            || (org && cut != num(&self.conf.gets("organelle_cm_cutoff")))
        {
            p(b"tRNA covariance model search       \n    cutoff score:                  ");
            p(&cm.cm_cutoff);
            p(b"\n");
        }
        if o.tscan_mode {
            p(b"tRNAscan parameters:               ");
            p(if o.strict_params {
                b"Strict\n"
            } else {
                b"Relaxed\n"
            });
        }
        if o.infernal_fp {
            p(b"Infernal first pass cutoff score:  ");
            p(&cm.infernal_fp_cutoff);
            p(b"\n");
        }
        if o.padding != 10 {
            p(format!("First-pass tRNA hit padding:       {} bp\n", o.padding).as_bytes());
        }
        if o.alt_gcode {
            p(b"Alternate transl code used:        from file ");
            p(&o.gc_file);
            p(b"\n");
        }
        p(b"\nTemporary directory:               ");
        p(&self.conf.gets("temp_dir"));
        p(b"\n");
        let shown = |f: &[u8]| -> B {
            if f == b"-" {
                b"Standard output".to_vec()
            } else {
                f.to_vec()
            }
        };
        if o.save_all_struct {
            p(b"tRNA secondary structure\n    predictions saved to:          ");
            p(&shown(&o.all_struct_file));
            p(b"\n");
        }
        if !o.bed_file.is_empty() {
            p(b"tRNA predictions saved to:         ");
            p(&shown(&o.bed_file));
            p(b"\n");
        }
        if !o.gff_file.is_empty() {
            p(b"tRNA predictions saved to:         ");
            p(&shown(&o.gff_file));
            p(b"\n");
        }
        if !o.output_fasta_file.is_empty() {
            p(b"Predicted tRNA sequences\n    saved to:                      ");
            p(&shown(&o.output_fasta_file));
            p(b"\n");
        }
        if !o.isotype_specific_file.is_empty() {
            p(b"Isotype specific\n    predictions saved to:          ");
            p(&shown(&o.isotype_specific_file));
            p(b"\n");
        }
        if !o.split_fragment_file.is_empty() {
            p(b"Split tRNA fragment\n    predictions saved to:          ");
            p(&shown(&o.split_fragment_file));
            p(b"\n");
        }
        if o.save_odd_struct {
            p(b"Sec structures for tRNAs\n with no anticodon predictn: ");
            p(&o.odd_struct_file);
            p(b"\n");
        }
        if o.save_firstpass_res {
            p(b"First-pass results saved in:      ");
            p(&o.firstpass_result_file);
            p(b"\n");
        }
        if !o.log_file.is_empty() {
            p(b"Search log saved in:               ");
            p(&o.log_file);
            p(b"\n");
        }
        if o.save_stats {
            p(b"Search statistics saved in:        ");
            p(&o.stats_file);
            p(b"\n");
        }
        if o.save_falsepos {
            p(b"False positives saved in:          ");
            p(&o.falsepos_file);
            p(b"\n");
        }
        if o.save_missed {
            p(b"Seqs with 0 hits saved in:         ");
            p(&o.missed_seq_file);
            p(b"\n");
        }
        if cm.skip_pseudo_filter || cm.get_hmm_score || self.keep_tscan_repeats {
            p(b"\n");
        }
        if o.max_int_len != 200 {
            p(format!("Max intron + var. length:          {}\n", o.max_int_len).as_bytes());
        }
        if cm.skip_pseudo_filter {
            p(b"Pseudogene checking disabled\n");
        }
        if cm.get_hmm_score {
            p(b"Reporting HMM/2' structure score breakdown\n");
        }
        if self.keep_tscan_repeats {
            p(b"Redundant tRNAscan hits not merged\n");
        }
        p(&[b'-'; 60]);
        p(b"\n\n");
        s
    }
}

fn read_answer() -> Option<u8> {
    use std::io::BufRead;
    let mut line = Vec::new();
    match std::io::stdin().lock().read_until(b'\n', &mut line) {
        Ok(0) | Err(_) => None,
        Ok(_) => Some(line[0]),
    }
}
