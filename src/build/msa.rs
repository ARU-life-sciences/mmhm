//! Multiple sequence alignments as hmmbuild reads them (Easel's `esl_msafile`): Stockholm (and
//! Pfam, its one-block form) and aligned FASTA, in digital mode, with Easel's format and alphabet
//! guessing, its line rules (`\n` or `\r\n` ends a line) and its error messages.
//!
//! Other formats Easel reads (A2M, Clustal, PHYLIP, SELEX, PSI-BLAST) are refused with a message.
//!
//! [`MsaFile`] opens a file ([`MsaFile::open`]) or bytes in memory ([`MsaFile::from_bytes`]);
//! [`MsaFile::read`] returns its alignments one by one as [`Msa`]s, which
//! [`Builder::build`](super::Builder::build) turns into models.
//!
//! # Examples
//!
//! ```
//! use mmhm::Alphabet;
//! use mmhm::build::msa::{Format, MsaFile};
//!
//! let afa = b">seq1 first\nAC-GT\n>seq2\nACGGT\n".to_vec();
//! let mut afp = MsaFile::from_bytes(afa, None, None, Some(Alphabet::Dna)).unwrap();
//! assert_eq!(afp.format, Format::Afa);
//! let msa = afp.read().unwrap().expect("one alignment");
//! assert_eq!((msa.nseq(), msa.alen), (2, 5));
//! assert_eq!(msa.sqname, ["seq1", "seq2"]);
//! assert!(afp.read().unwrap().is_none());
//! ```

use std::collections::HashMap;
use std::io::Read;

use crate::alphabet::{Alphabet, IGNORED, ILLEGAL, SENTINEL};

/// Alignment file formats (`eslMSAFILE_*`). Only [`Format::Stockholm`], [`Format::Pfam`] and
/// [`Format::Afa`] are read; the others are named so that the messages can name them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    /// Stockholm 1.0 (Pfam and Rfam alignments), read.
    Stockholm,
    /// Pfam: Stockholm with each sequence on one line, read as Stockholm.
    Pfam,
    /// Aligned FASTA, read.
    Afa,
    /// UCSC A2M, not read.
    A2m,
    /// Clustal, not read.
    Clustal,
    /// Clustal-like (a `multiple sequence alignment` header line), not read.
    ClustalLike,
    /// Interleaved PHYLIP, not read.
    Phylip,
    /// Sequential PHYLIP, not read.
    Phylips,
    /// SELEX, not read.
    Selex,
    /// PSI-BLAST, not read.
    Psiblast,
}

impl Format {
    /// `esl_msafile_EncodeFormat` (case-insensitive).
    pub fn encode(s: &str) -> Option<Format> {
        let s = s.to_ascii_lowercase();
        Some(match s.as_str() {
            "stockholm" => Format::Stockholm,
            "pfam" => Format::Pfam,
            "a2m" => Format::A2m,
            "psiblast" => Format::Psiblast,
            "selex" => Format::Selex,
            "afa" => Format::Afa,
            "clustal" => Format::Clustal,
            "clustallike" => Format::ClustalLike,
            "phylip" => Format::Phylip,
            "phylips" => Format::Phylips,
            _ => return None,
        })
    }

    /// `esl_msafile_DecodeFormat`.
    pub fn name(self) -> &'static str {
        match self {
            Format::Stockholm => "Stockholm",
            Format::Pfam => "Pfam",
            Format::A2m => "UCSC A2M",
            Format::Psiblast => "PSI-BLAST",
            Format::Selex => "SELEX",
            Format::Afa => "aligned FASTA",
            Format::Clustal => "Clustal",
            Format::ClustalLike => "Clustal-like",
            Format::Phylip => "PHYLIP (interleaved)",
            Format::Phylips => "PHYLIP (sequential)",
        }
    }

    fn supported(self) -> bool {
        matches!(self, Format::Stockholm | Format::Pfam | Format::Afa)
    }
}

/// Indices of [`Msa::cutoff`] (`eslMSA_GA1` ..): the Pfam cutoffs, in bits.
pub mod cut {
    /// `#=GF GA`'s first value: the gathering threshold for sequence scores.
    pub const GA1: usize = 0;
    /// `#=GF GA`'s second value: the gathering threshold for domain scores.
    pub const GA2: usize = 1;
    /// `#=GF TC`'s first value: the trusted cutoff for sequence scores.
    pub const TC1: usize = 2;
    /// `#=GF TC`'s second value: the trusted cutoff for domain scores.
    pub const TC2: usize = 3;
    /// `#=GF NC`'s first value: the noise cutoff for sequence scores.
    pub const NC1: usize = 4;
    /// `#=GF NC`'s second value: the noise cutoff for domain scores.
    pub const NC2: usize = 5;
}

/// A digital alignment (`ESL_MSA` in digital mode, with what hmmbuild uses of it).
///
/// [`MsaFile::read`] makes one; the fields are public so that callers can inspect or adjust it
/// before [`Builder::build`](super::Builder::build). They must stay consistent: `sqname`, `ax`
/// and `wgt` have one entry per sequence, every `ax` row is `alen + 2` codes long, and the
/// annotation lines are `alen` bytes long. The functions that take an `Msa` index these fields
/// and panic where they are not.
#[derive(Clone, Debug)]
pub struct Msa {
    /// The alphabet of the digital codes in `ax`.
    pub abc: Alphabet,
    /// The alignment's name (`#=GF ID`); `None` if the file gives none, as aligned FASTA never
    /// does.
    pub name: Option<String>,
    /// The alignment's description (`#=GF DE`).
    pub desc: Option<String>,
    /// The alignment's accession (`#=GF AC`).
    pub acc: Option<String>,
    /// The sequence names, in file order.
    pub sqname: Vec<String>,
    /// Aligned digital sequences, each `alen + 2` codes with a sentinel at both ends, so that
    /// columns are 1-based as in Easel.
    pub ax: Vec<Vec<u8>>,
    /// Relative sequence weights, one per sequence. [`MsaFile::read`] sets them to 1.0 unless
    /// the file gives `#=GS WT` weights ([`Msa::has_wgts`]); a Stockholm file that weights some
    /// sequences must weight all. [`Builder::build`](super::Builder::build) replaces them as
    /// [`BuildOpts::wgt`](super::BuildOpts::wgt) says.
    pub wgt: Vec<f64>,
    /// The number of columns.
    pub alen: usize,
    /// `#=GC RF`, the reference annotation (0-based text, `alen` long).
    pub rf: Option<Vec<u8>>,
    /// `#=GC MM`, the model mask (0-based text, `alen` long). hmmbuild refuses alignments with
    /// one.
    pub mm: Option<Vec<u8>>,
    /// `#=GC SS_cons`, the consensus secondary structure (0-based text, `alen` long); it becomes
    /// the model's CS line.
    pub ss_cons: Option<Vec<u8>>,
    /// `#=GC SA_cons`, the consensus surface accessibility (0-based text, `alen` long).
    pub sa_cons: Option<Vec<u8>>,
    /// Pfam cutoffs from `#=GF GA/TC/NC` (index [`cut`]).
    pub cutoff: [Option<f32>; 6],
    /// The file gave `#=GS WT` weights.
    pub has_wgts: bool,
}

impl Msa {
    fn new(abc: Alphabet) -> Msa {
        Msa {
            abc,
            name: None,
            desc: None,
            acc: None,
            sqname: Vec::new(),
            ax: Vec::new(),
            wgt: Vec::new(),
            alen: 0,
            rf: None,
            mm: None,
            ss_cons: None,
            sa_cons: None,
            cutoff: [None; 6],
            has_wgts: false,
        }
    }

    /// The number of sequences.
    pub fn nseq(&self) -> usize {
        self.sqname.len()
    }

    /// `esl_msa_SetDefaultWeights`.
    pub fn set_default_weights(&mut self) {
        self.wgt.iter_mut().for_each(|w| *w = 1.0);
        self.has_wgts = false;
    }

    /// `esl_msa_Checksum`: Jenkins' one-at-a-time hash over every aligned digital code.
    pub fn checksum(&self) -> u32 {
        let mut val: u32 = 0;
        for s in &self.ax {
            for &x in &s[1..=self.alen] {
                val = val.wrapping_add(x as u32);
                val = val.wrapping_add(val << 10);
                val ^= val >> 6;
            }
        }
        val = val.wrapping_add(val << 3);
        val ^= val >> 11;
        val = val.wrapping_add(val << 15);
        val
    }

    /// `esl_abc_dsqrlen` of sequence `i`: its residues, canonical or degenerate.
    ///
    /// # Panics
    ///
    /// If `i` is not below [`Msa::nseq`].
    pub fn rlen(&self, i: usize) -> usize {
        self.ax[i][1..=self.alen]
            .iter()
            .filter(|&&x| self.abc.is_residue(x))
            .count()
    }

    /// `esl_msa_MarkFragments_old`: sequences with at most `fragthresh * alen` residues have
    /// their leading and trailing gaps turned into missing data (`~`).
    pub fn mark_fragments_old(&mut self, fragthresh: f64) {
        let alen = self.alen;
        let missing = self.abc.missing();
        for i in 0..self.nseq() {
            if self.rlen(i) as f64 <= fragthresh * alen as f64 {
                let abc = self.abc;
                let s = &mut self.ax[i];
                // leading and trailing gaps become missing data
                for c in s[1..=alen].iter_mut() {
                    if abc.is_residue(*c) {
                        break;
                    }
                    *c = missing;
                }
                for c in s[1..=alen].iter_mut().rev() {
                    if abc.is_residue(*c) {
                        break;
                    }
                    *c = missing;
                }
            }
        }
    }
}

/// An alignment file open for reading, held in memory.
///
/// [`MsaFile::read`] returns its alignments one by one, so a Stockholm file can hold several.
pub struct MsaFile {
    /// The file's format, given to [`MsaFile::open`] or guessed. It is always one that is read
    /// (Stockholm, Pfam or aligned FASTA).
    pub format: Format,
    /// The alphabet the sequences are read in, given to [`MsaFile::open`] or guessed.
    pub abc: Alphabet,
    /// The file name as given (`None` for stdin), for model names and messages.
    pub filename: Option<String>,
    data: Vec<u8>,
    pos: usize,
    /// Lines read so far (Easel's `afp->linenumber`).
    pub linenumber: u64,
    inmap: [u8; 128],
}

/// Why opening or reading an alignment failed, worded as Easel's
/// `esl_msafile_OpenFailure` / `esl_msafile_ReadFailure` print it.
#[derive(Debug)]
pub struct MsaError {
    /// The message, several lines: what failed, the reason, and for parse errors the file and
    /// line, as in `Alignment input parse error:\n   missing // terminator after MSA\n ...`.
    pub msg: String,
}

impl std::fmt::Display for MsaError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.msg)
    }
}

impl std::error::Error for MsaError {}

/// Iterates over the lines of `data` from `pos` as Easel's buffer does: a line ends at `\n`,
/// a `\r` just before it is dropped; the last line need not end with a newline.
fn next_line(data: &[u8], pos: &mut usize) -> Option<(usize, usize)> {
    if *pos >= data.len() {
        return None;
    }
    let start = *pos;
    match memchr::memchr(b'\n', &data[start..]) {
        Some(off) => {
            let mut end = start + off;
            *pos = end + 1;
            if end > start && data[end - 1] == b'\r' {
                end -= 1;
            }
            Some((start, end))
        }
        None => {
            *pos = data.len();
            Some((start, data.len()))
        }
    }
}

fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r')
}

/// `esl_memtok` with delimiters space and tab: the next token, and the rest after the
/// delimiters that follow it.
fn memtok(p: &[u8]) -> Option<(&[u8], &[u8])> {
    let d = |c: u8| c == b' ' || c == b'\t';
    let so = p.iter().position(|&c| !d(c))?;
    let xo = p[so..]
        .iter()
        .position(|&c| d(c))
        .map_or(p.len(), |x| so + x);
    let eo = p[xo..]
        .iter()
        .position(|&c| !d(c))
        .map_or(p.len(), |x| xo + x);
    Some((&p[so..xo], &p[eo..]))
}

/// `esl_memspn(p, n, " \t") == n`.
fn blank(p: &[u8]) -> bool {
    p.iter().all(|&c| c == b' ' || c == b'\t')
}

fn lossy(p: &[u8]) -> String {
    String::from_utf8_lossy(p).into_owned()
}

/// `esl_mem_IsReal`.
fn mem_is_real(p: &[u8]) -> bool {
    let mut i = 0;
    let n = p.len();
    if n == 0 {
        return false;
    }
    while i < n && is_space(p[i]) {
        i += 1;
    }
    if i < n && (p[i] == b'-' || p[i] == b'+') {
        i += 1;
    }
    let (mut gotdecimal, mut gotexp, mut gotreal) = (false, false, false);
    while i < n {
        let c = p[i];
        if c.is_ascii_digit() {
            gotreal = true;
        } else if c == b'.' {
            if gotdecimal || gotexp {
                return false;
            }
            gotdecimal = true;
        } else if c == b'e' || c == b'E' {
            if gotexp {
                return false;
            }
            gotexp = true;
        } else if is_space(c) {
            break;
        }
        i += 1;
    }
    while i < n && is_space(p[i]) {
        i += 1;
    }
    i == n && gotreal
}

/// C's `strtod` on a token: the longest prefix that parses as a decimal number (0 if none).
// public by accident: only this module's Stockholm parser uses it; not API
#[doc(hidden)]
pub fn strtod(p: &[u8]) -> f64 {
    let s = p
        .iter()
        .position(|&c| !is_space(c))
        .map_or(&p[..0], |i| &p[i..]);
    let mut end;
    let n = s.len();
    let mut i = 0;
    if i < n && (s[i] == b'+' || s[i] == b'-') {
        i += 1;
    }
    let digits_start = i;
    while i < n && s[i].is_ascii_digit() {
        i += 1;
    }
    let mut nd = i - digits_start;
    if i < n && s[i] == b'.' {
        i += 1;
        let f0 = i;
        while i < n && s[i].is_ascii_digit() {
            i += 1;
        }
        nd += i - f0;
    }
    if nd > 0 {
        end = i;
        if i < n && (s[i] == b'e' || s[i] == b'E') {
            let mut j = i + 1;
            if j < n && (s[j] == b'+' || s[j] == b'-') {
                j += 1;
            }
            let e0 = j;
            while j < n && s[j].is_ascii_digit() {
                j += 1;
            }
            if j > e0 {
                end = j;
            }
        }
    } else {
        // inf / nan, as glibc reads them
        let rest = String::from_utf8_lossy(&s[digits_start..]).to_ascii_lowercase();
        let neg = s.first() == Some(&b'-');
        let v = if rest.starts_with("inf") {
            f64::INFINITY
        } else if rest.starts_with("nan") {
            f64::NAN
        } else {
            return 0.0;
        };
        return if neg { -v } else { v };
    }
    std::str::from_utf8(&s[..end])
        .ok()
        .and_then(|t| t.parse::<f64>().ok())
        .unwrap_or(0.0)
}

/// `esl_abc_GuessAlphabet` on counts of the letters A..Z.
fn guess_alphabet_from_counts(ct: &[i64; 26]) -> Option<Alphabet> {
    let idx = |c: u8| (c - b'A') as usize;
    let n: i64 = ct.iter().sum();
    let (mut n1, mut n2, mut n3) = (0i64, 0i64, 0i64);
    let (mut x1, mut x2, mut x3) = (0, 0, 0);
    for &c in b"EFIJLOPQZ" {
        let x = ct[idx(c)];
        if x > 0 {
            n1 += x;
            x1 += 1;
        }
    }
    for &c in b"ACG" {
        let x = ct[idx(c)];
        if x > 0 {
            n2 += x;
            x2 += 1;
        }
    }
    for &c in b"DHKMRSVWY" {
        let x = ct[idx(c)];
        if x > 0 {
            n3 += x;
            x3 += 1;
        }
    }
    let nt = ct[idx(b'T')];
    let xt = i32::from(nt != 0);
    let nu = ct[idx(b'U')];
    let xu = i32::from(nu != 0);
    let nx = ct[idx(b'X')];
    let nn = ct[idx(b'N')];
    let xn = i32::from(nn != 0);
    let nf = n as f64;
    if n <= 10 {
        None
    } else if n > 2000 && nn == n {
        Some(Alphabet::Dna)
    } else if n1 > 0 {
        Some(Alphabet::Amino)
    } else if ((n - (n2 + nt + nn)) as f64) <= 0.02 * nf && x2 + xt == 4 {
        Some(Alphabet::Dna)
    } else if ((n - (n2 + nu + nn)) as f64) <= 0.02 * nf && x2 + xu == 4 {
        Some(Alphabet::Rna)
    } else if ((n - (n1 + n2 + n3 + nn + nt + nx)) as f64) <= 0.02 * nf
        && n3 > n2
        && x1 + x2 + x3 + xn + xt >= 15
    {
        Some(Alphabet::Amino)
    } else {
        None
    }
}

impl MsaFile {
    /// Opens the alignment file `path` (`esl_msafile_Open`): `-` reads stdin, and gzip, BGZF
    /// or zstd input is decompressed. The whole file is read into memory.
    ///
    /// The format is guessed unless `format` is given: Stockholm from a `# STOCKHOLM` first
    /// line (Pfam if the file name ends in `.pfam`), aligned FASTA from a `>` (A2M, which is
    /// refused, if the name ends in `.a2m`). The alphabet is guessed from the residues unless
    /// `abc` is given; guessing needs more than 10 residues.
    ///
    /// # Errors
    ///
    /// An [`MsaError`] with Easel's message when the file is missing or unreadable, its format
    /// can't be guessed or is one mmhm does not read (A2M, Clustal, PHYLIP, SELEX,
    /// PSI-BLAST), or its alphabet can't be guessed.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::Alphabet;
    /// use mmhm::build::msa::{Format, MsaFile};
    ///
    /// # let path = "tests/data/build/globins4.sto";
    /// let mut afp = MsaFile::open(path, None, None).unwrap();
    /// assert_eq!((afp.format, afp.abc), (Format::Stockholm, Alphabet::Amino));
    /// let msa = afp.read().unwrap().unwrap();
    /// assert_eq!(msa.nseq(), 4);
    /// assert_eq!(msa.name, None); // no #=GF ID line: hmmbuild names it after the file
    ///
    /// let err = MsaFile::open("no/such/file.sto", None, None).err().unwrap();
    /// assert!(err.msg.starts_with("Alignment input open failed."));
    /// ```
    pub fn open(
        path: &str,
        format: Option<Format>,
        abc: Option<Alphabet>,
    ) -> Result<MsaFile, MsaError> {
        let mut data = Vec::new();
        let read = if path != "-" && std::fs::metadata(path).is_err() {
            return Err(MsaError {
                msg: format!(
                    "Alignment input open failed.\n   Alignment file {path} not found or not readable"
                ),
            });
        } else {
            crate::seqfile::open_input(path, 1)
                .map_err(|e| e.to_string())
                .and_then(|mut r| r.read_to_end(&mut data).map_err(|e| e.to_string()))
        };
        if let Err(e) = read {
            return Err(MsaError {
                msg: format!("Alignment input open failed.\n   {e}"),
            });
        }
        let filename = (path != "-").then(|| path.to_string());
        Self::from_bytes(data, filename, format, abc)
    }

    /// [`open`](Self::open) on bytes already in memory. `filename`, if any, is used for format
    /// guessing (its suffix) and in messages; `None` words them as for stdin.
    ///
    /// # Errors
    ///
    /// As [`open`](Self::open), except for the file errors.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::Alphabet;
    /// use mmhm::build::msa::MsaFile;
    ///
    /// let sto = b"# STOCKHOLM 1.0\n#=GF ID x\n#=GF GA 25.0 20.0\na AC-GT\nb ACGGT\n//\n".to_vec();
    /// let mut afp = MsaFile::from_bytes(sto, None, None, Some(Alphabet::Dna)).unwrap();
    /// let msa = afp.read().unwrap().unwrap();
    /// assert_eq!(msa.name.as_deref(), Some("x"));
    /// assert_eq!(msa.cutoff[mmhm::build::msa::cut::GA1], Some(25.0));
    ///
    /// // too few residues to guess the alphabet
    /// assert!(MsaFile::from_bytes(b">a\nACGT\n".to_vec(), None, None, None).is_err());
    /// ```
    pub fn from_bytes(
        data: Vec<u8>,
        filename: Option<String>,
        format: Option<Format>,
        abc: Option<Alphabet>,
    ) -> Result<MsaFile, MsaError> {
        let source = match &filename {
            Some(f) => format!("   while reading file {f}"),
            None => "   while reading from an input stream (not a file)".to_string(),
        };
        let format = match format {
            Some(f) => f,
            None => guess_format(&data, filename.as_deref()).map_err(|m| MsaError {
                msg: format!("Alignment input open failed.\n   {m}\n{source}"),
            })?,
        };
        if !format.supported() {
            return Err(MsaError {
                msg: format!(
                    "Alignment input open failed.\n   {} format is not supported by mmhm (Stockholm, Pfam and aligned FASTA are)\n{source}",
                    format.name()
                ),
            });
        }
        let abc = match abc {
            Some(a) => a,
            None => guess_alphabet(&data, format).ok_or_else(|| MsaError {
                msg: format!(
                    "Alignment input open failed.\n   couldn't guess alphabet (maybe try --dna/--rna/--amino if available)\n{source}\n   while parsing for {} format",
                    format.name()
                ),
            })?,
        };
        // esl_msafile_{stockholm,afa}_SetInmap: the alphabet's map, inmap[0] = unknown; AFA
        // also ignores spaces
        let mut inmap = [ILLEGAL; 128];
        inmap.copy_from_slice(&abc.inmap()[..128]);
        inmap[0] = abc.any();
        if format == Format::Afa {
            inmap[b' ' as usize] = IGNORED;
        }
        Ok(MsaFile {
            format,
            abc,
            filename,
            data,
            pos: 0,
            linenumber: 0,
            inmap,
        })
    }

    fn getline(&mut self) -> Option<(usize, usize)> {
        let r = next_line(&self.data, &mut self.pos)?;
        self.linenumber += 1;
        Some(r)
    }

    /// `esl_msafile_ReadFailure`'s message for a parse error `msg`.
    fn fail(&self, msg: String) -> MsaError {
        let src = match &self.filename {
            Some(f) => format!("   while reading {} file {f}", self.format.name()),
            None => format!(
                "   while reading {} from an input stream (not a file)",
                self.format.name()
            ),
        };
        let at = if self.linenumber > 0 {
            format!("   at or near line {}", self.linenumber)
        } else {
            format!("   at or near byte {}", self.pos)
        };
        MsaError {
            msg: format!("Alignment input parse error:\n   {msg}\n{src}\n{at}"),
        }
    }

    /// `esl_msafile_Read`: the next alignment, or `None` at the end of the file.
    ///
    /// Weights are 1.0 unless the file gives `#=GS WT` lines ([`Msa::wgt`]). An aligned FASTA
    /// file holds one alignment; a Stockholm file holds any number, each ending with `//`.
    ///
    /// # Errors
    ///
    /// An [`MsaError`] with Easel's parse error message and the line number, for example a
    /// missing Stockholm header or `//`, blocks with different sequences or lengths, sequences
    /// of different lengths in aligned FASTA, or a character that is not in the alphabet.
    ///
    /// # Panics
    ///
    /// If [`MsaFile::format`] was changed after opening to a format that is not read.
    pub fn read(&mut self) -> Result<Option<Msa>, MsaError> {
        match self.format {
            Format::Stockholm | Format::Pfam => self.read_stockholm(),
            Format::Afa => self.read_afa(),
            _ => unreachable!("unsupported formats are refused at open"),
        }
    }

    /// `esl_abc_dsqcat_noalloc`: appends the codes of `p` to `dsq`; false if any character was
    /// illegal (replaced by the unknown code, as Easel does).
    fn dsqcat(inmap: &[u8; 128], dsq: &mut Vec<u8>, p: &[u8]) -> bool {
        let mut ok = true;
        for &c in p {
            if c >= 128 {
                dsq.push(inmap[0]);
                ok = false;
                continue;
            }
            let x = inmap[c as usize];
            if x <= 127 {
                dsq.push(x);
            } else if x == ILLEGAL {
                dsq.push(inmap[0]);
                ok = false;
            } else if x == IGNORED {
            } else {
                unreachable!("inmap codes are residues, ILLEGAL or IGNORED");
            }
        }
        ok
    }

    /// `esl_msafile_afa_Read`.
    fn read_afa(&mut self) -> Result<Option<Msa>, MsaError> {
        let mut msa = Msa::new(self.abc);
        // skip leading blank lines
        let (mut s, mut e) = loop {
            match self.getline() {
                None => return Ok(None),
                Some((s, e)) if blank(&self.data[s..e]) => continue,
                Some(l) => break l,
            }
        };
        while s < e && is_space(self.data[s]) {
            s += 1;
        }
        if self.data[s] != b'>' {
            return Err(self.fail("expected aligned FASTA name/desc line starting with >".into()));
        }
        let mut alen = 0usize;
        loop {
            if e - s <= 1 || self.data[s] != b'>' {
                return Err(
                    self.fail("expected aligned FASTA name/desc line starting with >".into())
                );
            }
            let Some((tok, _rest)) = memtok(&self.data[s + 1..e]) else {
                return Err(self.fail("no name found for aligned FASTA record".into()));
            };
            msa.sqname.push(lossy(tok));
            let mut dsq = vec![SENTINEL];
            let mut at_eof = true;
            while let Some((ls, le)) = self.getline() {
                let mut ls = ls;
                while ls < le && is_space(self.data[ls]) {
                    ls += 1;
                }
                if ls == le {
                    continue;
                }
                if self.data[ls] == b'>' {
                    s = ls;
                    e = le;
                    at_eof = false;
                    break;
                }
                if !Self::dsqcat(&self.inmap, &mut dsq, &self.data[ls..le]) {
                    return Err(self.fail("one or more invalid sequence characters".into()));
                }
            }
            let this_alen = dsq.len() - 1;
            let name = msa.sqname.last().unwrap();
            if this_alen == 0 {
                return Err(self.fail(format!("sequence {name} has alen {this_alen}")));
            }
            if alen != 0 && alen != this_alen {
                return Err(self.fail(format!(
                    "sequence {name} has alen {this_alen}; expected {alen}"
                )));
            }
            alen = this_alen;
            dsq.push(SENTINEL);
            msa.ax.push(dsq);
            if at_eof {
                break;
            }
        }
        msa.alen = alen;
        msa.wgt = vec![1.0; msa.nseq()];
        Ok(Some(msa))
    }

    /// `esl_msafile_stockholm_Read`.
    fn read_stockholm(&mut self) -> Result<Option<Msa>, MsaError> {
        let mut msa = Msa::new(self.abc);
        // skip blank lines and comments before the header; EOF here is the normal end
        let (s, e) = loop {
            match self.getline() {
                None => return Ok(None),
                Some((s, e)) => {
                    let l = &self.data[s..e];
                    if blank(l) || (l.starts_with(b"#") && !l.starts_with(b"# STOCKHOLM")) {
                        continue;
                    }
                    break (s, e);
                }
            }
        };
        if !self.data[s..e].starts_with(b"# STOCKHOLM 1.") {
            return Err(self.fail("missing Stockholm header".into()));
        }
        let mut pd = Parse::default();
        loop {
            let Some((mut s, e)) = self.getline() else {
                return Err(self.fail("missing // terminator after MSA".into()));
            };
            while s < e && (self.data[s] == b' ' || self.data[s] == b'\t') {
                s += 1;
            }
            let line = &self.data[s..e];
            if line.is_empty() || line.starts_with(b"//") {
                if pd.in_block {
                    if pd.nblock > 0 {
                        if pd.nseq_b != pd.nseq {
                            return Err(self.fail(
                                "number of seqs in block did not match number in earlier block(s)"
                                    .into(),
                            ));
                        }
                    } else if pd.nseq_b < pd.nseq {
                        return Err(self.fail(
                            "number of seqs in block did not match number annotated by #=GS lines"
                                .into(),
                        ));
                    }
                    if pd.nblock > 0 && pd.bi != pd.npb {
                        return Err(
                            self.fail("unexpected number of lines in alignment block".into())
                        );
                    }
                    pd.nseq = pd.nseq_b;
                    // (msa->nseq = nseq_b: sequences named only by #=GS lines are dropped)
                    pd.alen += pd.alen_b;
                    pd.in_block = false;
                    pd.npb = pd.bi;
                    pd.bi = 0;
                    pd.si = 0;
                    pd.nblock += 1;
                    pd.nseq_b = 0;
                    pd.alen_b = 0;
                }
                if line.starts_with(b"//") {
                    break;
                }
                continue;
            }
            let line = line.to_vec();
            let r = if line[0] == b'#' {
                if line.starts_with(b"#=GF") {
                    self.parse_gf(&mut msa, &line)
                } else if line.starts_with(b"#=GS") {
                    self.parse_gs(&mut pd, &mut msa, &line)
                } else if line.starts_with(b"#=GC") {
                    self.parse_gc(&mut pd, &mut msa, &line)
                } else if line.starts_with(b"#=GR") {
                    self.parse_gr(&mut pd, &mut msa, &line)
                } else if line == b"# STOCKHOLM 1.0" {
                    Err("two # STOCKHOLM 1.0 headers in a row?".to_string())
                } else {
                    Ok(()) // a comment
                }
            } else {
                self.parse_sq(&mut pd, &mut msa, &line)
            };
            if let Err(m) = r {
                return Err(self.fail(m));
            }
        }
        if pd.nblock == 0 {
            return Err(self.fail("no alignment data followed Stockholm header".into()));
        }
        // msa->nseq = pd->nseq: names seen only on #=GS lines past the last block's count
        // are not sequences
        msa.sqname.truncate(pd.nseq);
        msa.ax.truncate(pd.nseq);
        msa.wgt.truncate(pd.nseq);
        msa.alen = pd.alen;
        for s in &mut msa.ax {
            s.push(SENTINEL);
        }
        if msa.has_wgts {
            for i in 0..msa.nseq() {
                if msa.wgt[i] == -1.0 {
                    let n = msa.sqname[i].clone();
                    return Err(
                        self.fail(format!("stockholm record ended without a weight for {n}"))
                    );
                }
            }
        } else {
            msa.set_default_weights();
        }
        Ok(Some(msa))
    }

    fn parse_gf(&self, msa: &mut Msa, line: &[u8]) -> Result<(), String> {
        let (gf, p) = memtok(line).unwrap();
        let Some((tag, p)) = memtok(p) else {
            return Err("#=GF line is missing <tag>, annotation".into());
        };
        if gf != b"#=GF" {
            return Err("faux #=GF line?".into());
        }
        let cutoff_pair = |msa: &mut Msa,
                           p: &[u8],
                           i1: usize,
                           i2: usize,
                           what: &str,
                           undef_ok: bool|
         -> Result<(), String> {
            let Some((tok, p)) = memtok(p) else {
                return Err(format!(
                    "No {what} threshold value found on #=GF {what} line"
                ));
            };
            if !(undef_ok && tok == b"undefined") {
                if !mem_is_real(tok) {
                    return Err(format!(
                        "Expected a real number for {what}1 value on #=GF {what} line"
                    ));
                }
                msa.cutoff[i1] = Some(strtod(tok) as f32);
            }
            if let Some((tok, _)) = memtok(p) {
                if !mem_is_real(tok) {
                    return Err(format!(
                        "Expected a real number for {what}2 value on #=GF {what} line"
                    ));
                }
                msa.cutoff[i2] = Some(strtod(tok) as f32);
            }
            Ok(())
        };
        match tag {
            b"ID" => {
                let Some((tok, rest)) = memtok(p) else {
                    return Err("No name found on #=GF ID line".into());
                };
                if !rest.is_empty() {
                    return Err(
                        "#=GF ID line should have only one name (no whitespace allowed)".into(),
                    );
                }
                msa.name = Some(lossy(tok));
            }
            b"AC" => {
                let Some((tok, rest)) = memtok(p) else {
                    return Err("No accession found on #=GF AC line".into());
                };
                if !rest.is_empty() {
                    return Err(
                        "#=GF AC line should have only one accession (no whitespace allowed)"
                            .into(),
                    );
                }
                msa.acc = Some(lossy(tok));
            }
            b"DE" => msa.desc = Some(lossy(p)),
            b"GA" => cutoff_pair(msa, p, cut::GA1, cut::GA2, "GA", false)?,
            b"NC" => cutoff_pair(msa, p, cut::NC1, cut::NC2, "NC", true)?,
            b"TC" => cutoff_pair(msa, p, cut::TC1, cut::TC2, "TC", false)?,
            _ => {}
        }
        Ok(())
    }

    /// `stockholm_get_seqidx`: the index of sequence `name`, adding it if new.
    fn seqidx(pd: &mut Parse, msa: &mut Msa, name: &[u8]) -> usize {
        if let Some(&i) = pd.index.get(name) {
            return i;
        }
        let i = msa.sqname.len();
        pd.index.insert(name.to_vec(), i);
        msa.sqname.push(lossy(name));
        msa.ax.push(vec![SENTINEL]);
        msa.wgt.push(-1.0);
        pd.sqlen.push(0);
        pd.has_acc.push(false);
        pd.has_desc.push(false);
        pd.nseq += 1;
        i
    }

    fn parse_gs(&self, pd: &mut Parse, msa: &mut Msa, line: &[u8]) -> Result<(), String> {
        let (gs, p) = memtok(line).unwrap();
        let Some((seqname, p)) = memtok(p) else {
            return Err("#=GS line missing <seqname>, <tag>, annotation".into());
        };
        let Some((tag, p)) = memtok(p) else {
            return Err("#=GS line missing <tag>, annotation".into());
        };
        if gs != b"#=GS" {
            return Err("faux #=GS line?".into());
        }
        let mut seqidx = pd.si;
        if seqidx == pd.nseq || msa.sqname[seqidx].as_bytes() != seqname {
            seqidx = Self::seqidx(pd, msa, seqname);
        }
        match tag {
            b"WT" => {
                let Some((tok, rest)) = memtok(p) else {
                    return Err("no weight value found on #=GS <seqname> WT line".into());
                };
                if msa.wgt[seqidx] != -1.0 {
                    return Err("sequence has more than one #=GS <seqname> WT line".into());
                }
                if !rest.is_empty() {
                    return Err(
                        "#=GS <seqname> WT line should have only one field, the weight".into(),
                    );
                }
                if !mem_is_real(tok) {
                    return Err("value on #=GS <seqname> WT line isn't a real number".into());
                }
                msa.wgt[seqidx] = strtod(tok);
                msa.has_wgts = true;
            }
            b"AC" => {
                let Some((_tok, rest)) = memtok(p) else {
                    return Err("no accession found on #=GS <seqname> AC line".into());
                };
                if pd.has_acc[seqidx] {
                    return Err(
                        "sequence has more than one #=GS <seqname> AC accession line".into(),
                    );
                }
                if !rest.is_empty() {
                    return Err(
                        "#=GS <seqname> AC line should have only one field, the accession".into(),
                    );
                }
                pd.has_acc[seqidx] = true;
            }
            b"DE" => {
                if pd.has_desc[seqidx] {
                    return Err(
                        "sequence has more than one #=GS <seqname> DE accession line".into(),
                    );
                }
                pd.has_desc[seqidx] = true;
            }
            _ => {}
        }
        pd.si = seqidx + 1;
        Ok(())
    }

    /// The aligned text of a `#=GC`/`#=GR` line: trailing spaces and tabs dropped.
    fn trim_end(p: &[u8]) -> &[u8] {
        let mut n = p.len();
        while n > 0 && (p[n - 1] == b' ' || p[n - 1] == b'\t') {
            n -= 1;
        }
        &p[..n]
    }

    fn parse_gc(&self, pd: &mut Parse, msa: &mut Msa, line: &[u8]) -> Result<(), String> {
        let (gc, p) = memtok(line).unwrap();
        let Some((tag, p)) = memtok(p) else {
            return Err("#=GC line missing <tag>, annotation".into());
        };
        let p = Self::trim_end(p);
        if gc != b"#=GC" {
            return Err("faux #=GC line?".into());
        }
        if p.is_empty() {
            return Err("#=GC line missing annotation?".into());
        }
        let kind = match tag {
            b"SS_cons" => Line::SsCons,
            b"SA_cons" => Line::SaCons,
            b"PP_cons" => Line::PpCons,
            b"RF" => Line::Rf,
            b"MM" => Line::Mm,
            _ => Line::GcOther(tag.to_vec()),
        };
        if pd.nblock > 0 {
            let expect = pd.blinetype.get(pd.bi);
            let ok = match (&kind, expect) {
                (Line::GcOther(_), Some(Line::GcOther(_))) => true,
                (k, Some(e)) => k == e,
                (_, None) => false,
            };
            if !ok {
                let what = match &kind {
                    Line::SsCons => "unexpected #=GC SS_cons; earlier block(s) in different order?",
                    Line::SaCons => "unexpected #=GC SA_cons; earlier block(s) in different order?",
                    Line::PpCons => "unexpected #=GC PP_cons; earlier block(s) in different order?",
                    Line::Rf => "unexpected #=GC RF; earlier block(s) in different order?",
                    Line::Mm => "unexpected #=GC MM; earlier block(s) in different order?",
                    _ => "unexpected #=GC line; earlier block(s) in different order?",
                };
                return Err(what.into());
            }
        } else {
            pd.blinetype.push(kind.clone());
            pd.bidx.push(usize::MAX);
        }
        let alen = pd.alen;
        let target: (&mut Option<Vec<u8>>, &str) = match &kind {
            Line::SsCons => (&mut msa.ss_cons, "more than one #=GC SS_cons line in block"),
            Line::SaCons => (&mut msa.sa_cons, "more than one #=GC SA_cons line in block"),
            Line::PpCons => (&mut pd.pp_cons, "more than one #=GC PP_cons line in block"),
            Line::Rf => (&mut msa.rf, "more than one #=GC RF line in block"),
            Line::Mm => (&mut msa.mm, "more than one #=GC MM line in block"),
            Line::GcOther(t) => {
                let v = pd.gc_other.entry(t.clone()).or_default();
                if v.len() != alen {
                    return Err(format!("more than one #=GC {} line in block", lossy(t)));
                }
                v.extend_from_slice(p);
                return self.gc_gr_tail(pd, p.len(), || {
                    format!(
                        "unexpected # of aligned annotation in #=GC {} line",
                        lossy(tag)
                    )
                });
            }
            _ => unreachable!(),
        };
        let v = target.0.get_or_insert_with(Vec::new);
        if v.len() != alen {
            return Err(target.1.into());
        }
        v.extend_from_slice(p);
        self.gc_gr_tail(pd, p.len(), || {
            format!(
                "unexpected # of aligned annotation in #=GC {} line",
                lossy(tag)
            )
        })
    }

    fn gc_gr_tail(&self, pd: &mut Parse, n: usize, msg: impl Fn() -> String) -> Result<(), String> {
        if pd.bi > 0 && n != pd.alen_b {
            return Err(msg());
        }
        pd.alen_b = n;
        pd.in_block = true;
        pd.bi += 1;
        Ok(())
    }

    fn parse_gr(&self, pd: &mut Parse, msa: &mut Msa, line: &[u8]) -> Result<(), String> {
        let (gr, p) = memtok(line).unwrap();
        let Some((name, p)) = memtok(p) else {
            return Err("#=GR line missing <seqname>, <tag>, annotation".into());
        };
        let Some((tag, p)) = memtok(p) else {
            return Err("#=GR line missing <tag>, annotation".into());
        };
        let p = Self::trim_end(p);
        if gr != b"#=GR" {
            return Err("faux #=GR line?".into());
        }
        if p.is_empty() {
            return Err("#=GR line missing annotation?".into());
        }
        let kind = match tag {
            b"SS" => Line::GrSs,
            b"SA" => Line::GrSa,
            b"PP" => Line::GrPp,
            _ => Line::GrOther(tag.to_vec()),
        };
        let seqidx;
        if pd.nblock == 0 {
            seqidx = if pd.si >= 1 && msa.sqname[pd.si - 1].as_bytes() == name {
                pd.si - 1
            } else if pd.si < pd.nseq && msa.sqname[pd.si].as_bytes() == name {
                pd.si
            } else {
                Self::seqidx(pd, msa, name)
            };
            pd.blinetype.push(kind.clone());
            pd.bidx.push(seqidx);
        } else {
            if pd.bi >= pd.npb {
                return Err(
                    "more lines than expected in this alignment block; earlier blocks had fewer"
                        .into(),
                );
            }
            let e = &pd.blinetype[pd.bi];
            let ok = match (&kind, e) {
                (Line::GrOther(_), Line::GrOther(_)) => true,
                (k, e) => k == e,
            };
            if !ok {
                return Err(match kind {
                    Line::GrSs => {
                        "unexpected #=GR <seqname> SS; earlier block(s) in different order?"
                    }
                    Line::GrSa => {
                        "unexpected #=GR <seqname> SA; earlier block(s) in different order?"
                    }
                    Line::GrPp => {
                        "unexpected #=GR <seqname> PP; earlier block(s) in different order?"
                    }
                    _ => "unexpected #=GR line; earlier block(s) in different order?",
                }
                .into());
            }
            seqidx = pd.bidx[pd.bi];
            if msa.sqname[seqidx].as_bytes() != name {
                return Err(format!(
                    "unexpected seqname {}; expected {} from prev blocks",
                    lossy(name),
                    msa.sqname[seqidx]
                ));
            }
        }
        let key = match &kind {
            Line::GrOther(t) => t.clone(),
            Line::GrSs => b"SS".to_vec(),
            Line::GrSa => b"SA".to_vec(),
            Line::GrPp => b"PP".to_vec(),
            _ => unreachable!(),
        };
        let lens = pd.gr_len.entry(key).or_default();
        if lens.len() <= seqidx {
            lens.resize(seqidx + 1, 0);
        }
        if lens[seqidx] != pd.alen {
            return Err(match kind {
                Line::GrOther(_) => format!(
                    "more than one #=GR {} {} line in block",
                    lossy(name),
                    lossy(tag)
                ),
                _ => format!(
                    "more than one #=GR {} {} line in block",
                    lossy(name),
                    lossy(tag)
                ),
            });
        }
        lens[seqidx] += p.len();
        self.gc_gr_tail(pd, p.len(), || {
            format!(
                "unexpected # of aligned annotation in #=GR {} {} line",
                lossy(name),
                lossy(tag)
            )
        })
    }

    fn parse_sq(&self, pd: &mut Parse, msa: &mut Msa, line: &[u8]) -> Result<(), String> {
        let (seqname, p) = memtok(line).unwrap();
        let p = Self::trim_end(p);
        if p.is_empty() {
            return Err("sequence line with no sequence?".into());
        }
        let mut seqidx = pd.si;
        if pd.nblock == 0 {
            if !(pd.si < pd.nseq && msa.sqname[seqidx].as_bytes() == seqname) {
                seqidx = Self::seqidx(pd, msa, seqname);
            }
            pd.blinetype.push(Line::Sq);
            pd.bidx.push(seqidx);
        } else {
            if pd.bi >= pd.npb {
                return Err("more lines than expected; earlier blocks had fewer".into());
            }
            if pd.blinetype[pd.bi] != Line::Sq {
                return Err("unexpected seq line; earlier block(s) in different order?".into());
            }
            seqidx = pd.bidx[pd.bi];
            if msa.sqname[seqidx].as_bytes() != seqname {
                return Err(format!(
                    "unexpected seq name {}; expected {} from prev block order",
                    lossy(seqname),
                    msa.sqname[seqidx]
                ));
            }
        }
        if pd.bi > 0 && pd.sqlen[seqidx] == pd.alen + pd.alen_b {
            return Err(format!("duplicate seq name {}", lossy(seqname)));
        }
        if !Self::dsqcat(&self.inmap, &mut msa.ax[seqidx], p) {
            return Err("invalid sequence character(s) on line".into());
        }
        pd.sqlen[seqidx] += p.len();
        if pd.bi > 0 && p.len() != pd.alen_b {
            return Err("unexpected number of aligned residues parsed on line".into());
        }
        pd.alen_b = p.len();
        pd.in_block = true;
        pd.nseq_b += 1;
        pd.bi += 1;
        pd.si = seqidx + 1;
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq)]
enum Line {
    Sq,
    SsCons,
    SaCons,
    PpCons,
    Rf,
    Mm,
    GcOther(Vec<u8>),
    GrSs,
    GrSa,
    GrPp,
    GrOther(Vec<u8>),
}

/// `ESL_STOCKHOLM_PARSEDATA`: what the parser checks each line against.
#[derive(Default)]
struct Parse {
    nseq: usize,
    alen: usize,
    in_block: bool,
    blinetype: Vec<Line>,
    bidx: Vec<usize>,
    npb: usize,
    bi: usize,
    si: usize,
    nblock: usize,
    nseq_b: usize,
    alen_b: usize,
    sqlen: Vec<usize>,
    has_acc: Vec<bool>,
    has_desc: Vec<bool>,
    index: HashMap<Vec<u8>, usize>,
    pp_cons: Option<Vec<u8>>,
    gc_other: HashMap<Vec<u8>, Vec<u8>>,
    gr_len: HashMap<Vec<u8>, Vec<usize>>,
}

/// `esl_msafile_GuessFileFormat`, as far as telling the formats apart.
fn guess_format(data: &[u8], filename: Option<&str>) -> Result<Format, String> {
    let mut bysuffix = None;
    if let Some(f) = filename {
        // esl_file_Extension: the suffix of the last path component; ".gz" looks one further
        let base = f.rsplit('/').next().unwrap_or(f);
        let ext = |s: &str| s.rfind('.').map(|i| s[i..].to_string());
        let mut e = ext(base);
        if e.as_deref() == Some(".gz") {
            e = ext(&base[..base.len() - 3]);
        }
        bysuffix = match e.as_deref() {
            Some(".sto" | ".sth" | ".stk") => Some(Format::Stockholm),
            Some(".afa" | ".afasta") => Some(Format::Afa),
            Some(".pfam") => Some(Format::Pfam),
            Some(".a2m") => Some(Format::A2m),
            Some(".slx" | ".selex") => Some(Format::Selex),
            Some(".pb") => Some(Format::Psiblast),
            Some(".ph" | ".phy" | ".phyi") => Some(Format::Phylip),
            Some(".phys") => Some(Format::Phylips),
            _ => None,
        };
    }
    let mut pos = 0;
    let first = loop {
        match next_line(data, &mut pos) {
            None => return Err("can't guess alignment input format: empty file/no data".into()),
            Some((s, e)) if blank(&data[s..e]) => continue,
            Some((s, e)) => break &data[s..e],
        }
    };
    if first.starts_with(b"# STOCKHOLM") {
        Ok(if bysuffix == Some(Format::Pfam) {
            Format::Pfam
        } else {
            Format::Stockholm
        })
    } else if first.starts_with(b">") {
        Ok(if bysuffix == Some(Format::A2m) {
            Format::A2m
        } else {
            Format::Afa
        })
    } else if first.starts_with(b"CLUSTAL") {
        Ok(Format::Clustal)
    } else if memchr::memmem::find(first, b"multiple sequence alignment").is_some() {
        Ok(Format::ClustalLike)
    } else {
        let digits = |t: &[u8]| t.iter().all(|c| c.is_ascii_digit());
        let phylip = memtok(first)
            .is_some_and(|(t1, rest)| digits(t1) && memtok(rest).is_some_and(|(t2, _)| digits(t2)));
        if phylip {
            Ok(bysuffix
                .filter(|f| *f == Format::Phylips)
                .unwrap_or(Format::Phylip))
        } else if bysuffix == Some(Format::Selex) {
            Ok(Format::Selex)
        } else if check_selex(data) {
            // neither is read by mmhm; the caller refuses them
            Ok(if bysuffix == Some(Format::Psiblast) {
                Format::Psiblast
            } else {
                Format::Selex
            })
        } else {
            Err("couldn't guess alignment input format - doesn't even look like selex".into())
        }
    }
}

/// `msafile_check_selex`: whether the text looks like SELEX (blocks of `name residues` lines,
/// the same number of sequences and the same first name in each, one width per block).
fn check_selex(data: &[u8]) -> bool {
    let mut pos = 0;
    let (mut block_nseq, mut nseq, mut block_nres) = (0usize, 0usize, 0usize);
    let mut firstname: &[u8] = &[];
    let (mut blockidx, mut in_block) = (0usize, false);
    while let Some((s, e)) = next_line(data, &mut pos) {
        let p = &data[s..e];
        if [&b"#=RF"[..], b"#=CS", b"#=SS", b"#=SA"]
            .iter()
            .any(|t| p.starts_with(t))
        {
            return true;
        }
        if p.starts_with(b"#") {
            continue;
        }
        if p.iter().all(|&c| c == b' ' || c == b'\t') {
            if block_nseq != 0 && block_nseq != nseq {
                return false;
            }
            if in_block {
                blockidx += 1;
            }
            if blockidx >= 3 {
                return true;
            }
            in_block = false;
            block_nres = 0;
            block_nseq = nseq;
            nseq = 0;
            continue;
        }
        in_block = true;
        let tok = |q: &'_ [u8]| -> Option<(usize, usize)> {
            let a = q.iter().position(|&c| c != b' ' && c != b'\t')?;
            let b = q[a..]
                .iter()
                .position(|&c| c == b' ' || c == b'\t')
                .map_or(q.len(), |x| a + x);
            Some((a, b))
        };
        let Some((a, b)) = tok(p) else { return false };
        if nseq == 0 {
            if blockidx == 0 {
                firstname = &p[a..b];
            } else if &p[a..b] != firstname {
                return false;
            }
        }
        let rest = &p[b..];
        let Some((a2, b2)) = tok(rest) else {
            return false;
        };
        if block_nres != 0 && b2 - a2 != block_nres {
            return false;
        }
        block_nres = b2 - a2;
        if tok(&rest[b2..]).is_some() {
            return false;
        }
        nseq += 1;
    }
    if in_block {
        blockidx += 1;
    }
    blockidx > 0
}

/// `esl_msafile_{stockholm,afa}_GuessAlphabet`: counts letters on sequence lines, guessing
/// after 500, 5,000 and 50,000 residues, else at the end of the file.
fn guess_alphabet(data: &[u8], format: Format) -> Option<Alphabet> {
    let mut ct = [0i64; 26];
    let thresholds = [500usize, 5000, 50000];
    let mut step = 0;
    let mut nres = 0usize;
    let mut pos = 0;
    while let Some((s, e)) = next_line(data, &mut pos) {
        let line = &data[s..e];
        let seq = match format {
            Format::Afa => {
                let t = line
                    .iter()
                    .position(|&c| !is_space(c))
                    .map_or(&line[..0], |i| &line[i..]);
                if t.is_empty() || t[0] == b'>' {
                    continue;
                }
                t
            }
            _ => match memtok(line) {
                Some((tok, rest)) if tok[0] != b'#' => rest,
                _ => continue,
            },
        };
        for &c in seq {
            if c.is_ascii_alphabetic() {
                ct[(c.to_ascii_uppercase() - b'A') as usize] += 1;
                nres += 1;
            }
        }
        if step < thresholds.len() && nres > thresholds[step] {
            if let Some(a) = guess_alphabet_from_counts(&ct) {
                return Some(a);
            }
            step += 1;
        }
    }
    guess_alphabet_from_counts(&ct)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strtod_prefixes() {
        assert_eq!(strtod(b"21.1;"), 21.1);
        assert_eq!(strtod(b"-3e2x"), -300.0);
        assert_eq!(strtod(b"1e"), 1.0);
        assert_eq!(strtod(b"x"), 0.0);
        assert_eq!(strtod(b".5"), 0.5);
    }

    #[test]
    fn reads_afa_and_stockholm() {
        let afa = b">a desc\nAC-GT\n>b\nACGGT\n".to_vec();
        let mut f = MsaFile::from_bytes(afa, None, None, Some(Alphabet::Dna)).unwrap();
        assert_eq!(f.format, Format::Afa);
        let m = f.read().unwrap().unwrap();
        assert_eq!((m.nseq(), m.alen), (2, 5));
        assert_eq!(m.ax[0], [SENTINEL, 0, 1, 4, 2, 3, SENTINEL]);
        assert!(f.read().unwrap().is_none());

        let sto = b"# STOCKHOLM 1.0\n#=GF ID x\na AC-GT\nb ACGGT\n#=GC RF xx.xx\n\na AA\nb CC\n#=GC RF xx\n//\n".to_vec();
        let mut f = MsaFile::from_bytes(sto, None, None, Some(Alphabet::Dna)).unwrap();
        let m = f.read().unwrap().unwrap();
        assert_eq!(m.name.as_deref(), Some("x"));
        assert_eq!((m.nseq(), m.alen), (2, 7));
        assert_eq!(m.rf.as_deref(), Some(&b"xx.xxxx"[..]));
        assert!(f.read().unwrap().is_none());
    }
}
