//! Reading Infernal 1.1 `.cm` files (`INFERNAL1/a`), as `read_asc_1p1_cm()` in `cm_file.c`.
//!
//! [`read_cms`] reads every model of a file; [`CmReader`] reads them one at a time, from a file
//! or any [`BufRead`]. Each model is a [`Cm`], with its filter HMM kept as text
//! ([`Cm::fp7_text`]). Files must be plain text: `cmpress`'s binary files and compressed files
//! are not read.
//!
//! The file stores scores in bits, rounded to three decimals; Infernal turns them back into
//! probabilities (`ascii2prob`) and renormalises them (`CMRenormalize`). Both steps are copied
//! here with Infernal's float and double arithmetic.

#![allow(clippy::approx_constant, clippy::needless_range_loop)]

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use super::{Cm, ExpInfo, MAXCONNECT, exp_mode, nd, sid, st};
use crate::error::{Error, Result};
use crate::hmmfile::{atoi, real};

/// `atof`: the numeric prefix of a token, or 0.
fn atof(tok: &str) -> f64 {
    real(tok.as_bytes()).unwrap_or(0.0)
}

/// `ascii2prob`: a bit score to a probability, given the null probability; `*` is 0.
fn ascii2prob(tok: &str, null: f32) -> f32 {
    if tok.starts_with('*') {
        0.0
    } else {
        ((atof(tok) / 1.44269504).exp() * null as f64) as f32
    }
}

/// `esl_vec_FSum`: Kahan-compensated float sum.
pub(crate) fn fsum(v: &[f32]) -> f32 {
    let mut sum = 0.0f32;
    let mut c = 0.0f32;
    for &x in v {
        let y = x - c;
        let t = sum + y;
        c = (t - sum) - y;
        sum = t;
    }
    sum
}

/// `esl_vec_FNorm`.
pub(crate) fn fnorm(v: &mut [f32]) {
    let sum = fsum(v);
    if sum != 0.0 {
        v.iter_mut().for_each(|x| *x /= sum);
    } else {
        let u = (1.0 / v.len() as f64) as f32;
        v.iter_mut().for_each(|x| *x = u);
    }
}

fn state_code(s: &str) -> Option<u8> {
    Some(match s {
        "D" => st::D,
        "MP" => st::MP,
        "ML" => st::ML,
        "MR" => st::MR,
        "IL" => st::IL,
        "IR" => st::IR,
        "S" => st::S,
        "E" => st::E,
        "B" => st::B,
        "EL" => st::EL,
        _ => return None,
    })
}

fn node_code(s: &str) -> Option<u8> {
    Some(match s {
        "BIF" => nd::BIF,
        "MATP" => nd::MATP,
        "MATL" => nd::MATL,
        "MATR" => nd::MATR,
        "BEGL" => nd::BEGL,
        "BEGR" => nd::BEGR,
        "ROOT" => nd::ROOT,
        "END" => nd::END,
        _ => return None,
    })
}

/// `DeriveUniqueStateCode`.
fn unique_state(ndtype: u8, sttype: u8) -> Option<u8> {
    Some(match (ndtype, sttype) {
        (nd::BIF, st::B) => sid::BIF_B,
        (nd::MATP, st::D) => sid::MATP_D,
        (nd::MATP, st::MP) => sid::MATP_MP,
        (nd::MATP, st::ML) => sid::MATP_ML,
        (nd::MATP, st::MR) => sid::MATP_MR,
        (nd::MATP, st::IL) => sid::MATP_IL,
        (nd::MATP, st::IR) => sid::MATP_IR,
        (nd::MATL, st::D) => sid::MATL_D,
        (nd::MATL, st::ML) => sid::MATL_ML,
        (nd::MATL, st::IL) => sid::MATL_IL,
        (nd::MATR, st::D) => sid::MATR_D,
        (nd::MATR, st::MR) => sid::MATR_MR,
        (nd::MATR, st::IR) => sid::MATR_IR,
        (nd::BEGL, st::S) => sid::BEGL_S,
        (nd::BEGR, st::S) => sid::BEGR_S,
        (nd::BEGR, st::IL) => sid::BEGR_IL,
        (nd::ROOT, st::S) => sid::ROOT_S,
        (nd::ROOT, st::IL) => sid::ROOT_IL,
        (nd::ROOT, st::IR) => sid::ROOT_IR,
        (nd::END, st::E) => sid::END_E,
        (_, st::EL) => sid::END_EL,
        _ => return None,
    })
}

/// Reads models one at a time from an Infernal 1.1 `.cm` file (`INFERNAL1/a`), from any
/// [`BufRead`].
///
/// [`CmReader::open`] opens a file; [`CmReader::new`] wraps a reader. [`CmReader::read`] gives
/// the next model, or `None` after the last.
///
/// # Examples
///
/// ```
/// use mmhm::cm::CmReader;
///
/// # fn main() -> mmhm::Result<()> {
/// # let path = "tests/data/cm/tRNA.c.cm";
/// let mut reader = CmReader::open(path)?;
/// let mut names = Vec::new();
/// while let Some(cm) = reader.read()? {
///     names.push(cm.name);
/// }
/// assert_eq!(names, ["tRNA"]);
/// # Ok(())
/// # }
/// ```
pub struct CmReader<R> {
    r: R,
    line: String,
    lineno: usize,
    /// A line read ahead but not yet used.
    pending: bool,
}

impl CmReader<BufReader<File>> {
    /// Opens an Infernal 1.1 `.cm` file for reading, with a 1 MiB buffer.
    ///
    /// # Errors
    ///
    /// [`Error::Input`] if the file cannot be opened; the message names the path.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::cm::CmReader;
    ///
    /// # fn main() -> mmhm::Result<()> {
    /// # let path = "tests/data/cm/tRNA.c.cm";
    /// let cm = CmReader::open(path)?.read()?.expect("one model");
    /// assert_eq!((cm.name.as_str(), cm.acc.as_deref()), ("tRNA", Some("RF00005")));
    /// assert!(CmReader::open("no/such/file.cm").is_err());
    /// # Ok(())
    /// # }
    /// ```
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let p = path.as_ref();
        let f = File::open(p).map_err(|e| Error::Input(format!("{}: {e}", p.display())))?;
        Ok(CmReader::new(BufReader::with_capacity(1 << 20, f)))
    }
}

/// Reads every model in an Infernal 1.1 `.cm` file, in file order.
///
/// The whole file is read before the first model is returned; [`CmReader`] reads one model
/// at a time.
///
/// # Errors
///
/// [`Error::Input`] if the file cannot be opened, [`Error::Io`] if reading fails (including
/// text that is not UTF-8), and [`Error::Format`] with the line number if the file is not an
/// Infernal 1.1 CM file or a model in it is malformed. An empty file gives no models and no
/// error.
///
/// # Examples
///
/// ```
/// use mmhm::cm::read_cms;
///
/// # fn main() -> mmhm::Result<()> {
/// # let path = "tests/data/cm/tRNA.c.cm";
/// let cms = read_cms(path)?;
/// assert_eq!(cms.len(), 1);
/// let cm = &cms[0];
/// assert_eq!((cm.clen, cm.m, cm.nodes, cm.w), (71, 227, 60, 218));
/// assert!(cm.exp.is_some()); // calibrated: E-values can be computed
/// # Ok(())
/// # }
/// ```
pub fn read_cms<P: AsRef<Path>>(path: P) -> Result<Vec<Cm>> {
    let mut r = CmReader::open(path)?;
    let mut v = Vec::new();
    while let Some(cm) = r.read()? {
        v.push(cm);
    }
    Ok(v)
}

impl<R: BufRead> CmReader<R> {
    /// Wraps a reader of the text of an Infernal 1.1 `.cm` file.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::Error;
    /// use mmhm::cm::CmReader;
    ///
    /// # fn main() -> mmhm::Result<()> {
    /// # let path = "tests/data/cm/tRNA.c.cm";
    /// let text = std::fs::read(path)?;
    /// let cm = CmReader::new(&text[..]).read()?.expect("one model");
    /// assert_eq!(cm.name, "tRNA");
    ///
    /// // an HMMER file is not a CM file: the error gives the line
    /// let err = CmReader::new(&b"HMMER3/f [3.4 | Aug 2023]\n"[..]).read().unwrap_err();
    /// assert!(matches!(err, Error::Format { line: 1, .. }));
    /// # Ok(())
    /// # }
    /// ```
    pub fn new(r: R) -> Self {
        CmReader {
            r,
            line: String::new(),
            lineno: 0,
            pending: false,
        }
    }

    fn err<T>(&self, msg: impl Into<String>) -> Result<T> {
        Err(Error::Format {
            line: self.lineno,
            msg: msg.into(),
        })
    }

    /// The next line with a token on it (`esl_fileparser_NextLine`), or None at EOF.
    fn next_line(&mut self) -> Result<Option<()>> {
        if self.pending {
            self.pending = false;
            return Ok(Some(()));
        }
        loop {
            self.line.clear();
            if self.r.read_line(&mut self.line)? == 0 {
                return Ok(None);
            }
            self.lineno += 1;
            if self.line.split_ascii_whitespace().next().is_some() {
                return Ok(Some(()));
            }
        }
    }

    fn need_line(&mut self, what: &str) -> Result<()> {
        match self.next_line()? {
            Some(()) => Ok(()),
            None => self.err(format!("premature end of file: expected {what}")),
        }
    }

    /// Reads the next model, or `None` at the end of the input.
    ///
    /// Blank lines between models are skipped. Each model must be followed by its filter HMM
    /// (`HMMER3/f` ... `//`), as Infernal writes it.
    ///
    /// # Errors
    ///
    /// [`Error::Io`] if reading fails (including text that is not UTF-8), and
    /// [`Error::Format`] with the 1-based line number if the next model is malformed: not an
    /// `INFERNAL1/a` model (older Infernal formats are refused), an alphabet other than RNA
    /// or DNA, a missing header line (`NAME`, `ALPH`, `NULL`, `ELSELF`, `EFP7GF`, `STATES`,
    /// `NODES`, `CLEN`, `W`), some but not all four `ECM..` lines, a bad node or state line,
    /// or a missing filter HMM.
    pub fn read(&mut self) -> Result<Option<Cm>> {
        if self.next_line()?.is_none() {
            return Ok(None);
        }
        let first = self.line.split_ascii_whitespace().next().unwrap_or("");
        if first != "INFERNAL1/a" {
            if first.starts_with("INFERNAL") {
                return self.err(format!("unsupported CM file format {first}: only Infernal 1.1 (INFERNAL1/a) files are read"));
            }
            return self.err("not an Infernal 1.1 CM file (no INFERNAL1/a line)");
        }

        let mut cm = Cm {
            name: String::new(),
            acc: None,
            desc: None,
            m: 0,
            nodes: 0,
            clen: 0,
            w: 0,
            sttype: Vec::new(),
            stid: Vec::new(),
            ndidx: Vec::new(),
            cfirst: Vec::new(),
            cnum: Vec::new(),
            plast: Vec::new(),
            pnum: Vec::new(),
            ndtype: Vec::new(),
            nodemap: Vec::new(),
            node_cons: Vec::new(),
            node_rf: Vec::new(),
            has_cons: false,
            has_rf: false,
            t: Vec::new(),
            e: Vec::new(),
            null: [0.25; 4],
            pbegin: 0.05,
            pend: 0.05,
            beta_w: 1e-7,
            null2_omega: (1.0f64 / 65536.0) as f32,
            null3_omega: 0.03125,
            el_selfsc: 0.0,
            ga: None,
            tc: None,
            nc: None,
            beta1: 0.0,
            beta2: 0.0,
            dmin1: Vec::new(),
            dmax1: Vec::new(),
            dmin2: Vec::new(),
            dmax2: Vec::new(),
            exp: None,
            fp7_gfmu: 0.0,
            fp7_gflambda: 0.0,
            fp7_text: String::new(),
        };
        let mut have_alph = false;
        let mut have_null = false;
        let mut have_elself = false;
        let mut have_fp7 = false;
        let mut exp = [ExpInfo::default(); 4];
        let mut nexp = 0u32;

        // header
        loop {
            self.need_line("the CM line")?;
            let toks: Vec<&str> = self.line.split_ascii_whitespace().collect();
            let tag = toks[0];
            let tok = |i: usize| toks.get(i).copied();
            let rest = || {
                let s = self.line.trim_start();
                s[tag.len()..].trim().to_string()
            };
            match tag {
                "NAME" => cm.name = tok(1).unwrap_or("").to_string(),
                "ACC" => cm.acc = tok(1).map(str::to_string),
                "DESC" => cm.desc = Some(rest()),
                "STATES" => cm.m = atoi(tok(1).unwrap_or("").as_bytes()).max(0) as usize,
                "NODES" => cm.nodes = atoi(tok(1).unwrap_or("").as_bytes()).max(0) as usize,
                "CLEN" => cm.clen = atoi(tok(1).unwrap_or("").as_bytes()).max(0) as usize,
                "W" => cm.w = atoi(tok(1).unwrap_or("").as_bytes()).max(0) as usize,
                "ALPH" => {
                    let a = tok(1).unwrap_or("");
                    if !a.eq_ignore_ascii_case("rna") && !a.eq_ignore_ascii_case("dna") {
                        return self.err(format!("unsupported alphabet {a}: CMs are RNA or DNA"));
                    }
                    have_alph = true;
                }
                "PBEGIN" => cm.pbegin = atof(tok(1).unwrap_or("")) as f32,
                "PEND" => cm.pend = atof(tok(1).unwrap_or("")) as f32,
                "WBETA" => cm.beta_w = atof(tok(1).unwrap_or("")),
                "QDBBETA1" => cm.beta1 = atof(tok(1).unwrap_or("")),
                "QDBBETA2" => cm.beta2 = atof(tok(1).unwrap_or("")),
                "N2OMEGA" => cm.null2_omega = atof(tok(1).unwrap_or("")) as f32,
                "N3OMEGA" => cm.null3_omega = atof(tok(1).unwrap_or("")) as f32,
                "ELSELF" => {
                    cm.el_selfsc = atof(tok(1).unwrap_or("")) as f32;
                    have_elself = true;
                }
                "NULL" => {
                    if !have_alph {
                        return self.err("NULL line before the ALPH line");
                    }
                    if toks.len() < 5 {
                        return self.err("too few values on the NULL line");
                    }
                    let u = (1.0f64 / 4.0f32 as f64) as f32;
                    for x in 0..4 {
                        cm.null[x] = ascii2prob(toks[1 + x], u);
                    }
                    have_null = true;
                }
                "RF" => cm.has_rf = tok(1).is_some_and(|t| t.eq_ignore_ascii_case("yes")),
                "CONS" => cm.has_cons = tok(1).is_some_and(|t| t.eq_ignore_ascii_case("yes")),
                "GA" => cm.ga = Some(atof(tok(1).unwrap_or("")) as f32),
                "TC" => cm.tc = Some(atof(tok(1).unwrap_or("")) as f32),
                "NC" => cm.nc = Some(atof(tok(1).unwrap_or("")) as f32),
                "EFP7GF" => {
                    if toks.len() < 3 {
                        return self.err("too few values on the EFP7GF line");
                    }
                    cm.fp7_gfmu = atof(toks[1]) as f32;
                    cm.fp7_gflambda = atof(toks[2]) as f32;
                    have_fp7 = true;
                }
                t if t.starts_with("ECM") => {
                    let (mode, bit) = match &t[3..] {
                        "LC" => (exp_mode::LC, 1),
                        "GC" => (exp_mode::GC, 2),
                        "LI" => (exp_mode::LI, 4),
                        "GI" => (exp_mode::GI, 8),
                        _ => return self.err(format!("invalid tag {t}")),
                    };
                    if toks.len() < 7 {
                        return self.err(format!("too few values on the {t} line"));
                    }
                    exp[mode] = ExpInfo {
                        lambda: atof(toks[1]),
                        mu_extrap: atof(toks[2]),
                        mu_orig: atof(toks[3]),
                        dbsize: atof(toks[4]),
                        nrandhits: atoi(toks[5].as_bytes()) as i32,
                        tailp: atof(toks[6]),
                    };
                    nexp |= bit;
                }
                "CM" => break,
                _ => {}
            }
        }
        if cm.m == 0 || cm.nodes == 0 || cm.clen == 0 || cm.w == 0 {
            return self.err("missing or invalid STATES, NODES, CLEN or W line in the header");
        }
        if !have_elself || !have_fp7 || !have_alph || !have_null || cm.name.is_empty() {
            return self.err("missing NAME, ALPH, NULL, ELSELF or EFP7GF line in the header");
        }
        match nexp {
            15 => cm.exp = Some(exp),
            0 => {}
            _ => return self.err("missing one or more ECM.. parameter lines"),
        }

        let m = cm.m;
        cm.sttype = vec![0; m];
        cm.stid = vec![0; m];
        cm.ndidx = vec![0; m];
        cm.cfirst = vec![0; m];
        cm.cnum = vec![0; m];
        cm.plast = vec![0; m];
        cm.pnum = vec![0; m];
        cm.t = vec![[0.0; MAXCONNECT]; m];
        cm.e = vec![[0.0; 16]; m];
        cm.dmin1 = vec![0; m];
        cm.dmax1 = vec![0; m];
        cm.dmin2 = vec![0; m];
        cm.dmax2 = vec![0; m];
        cm.ndtype = vec![0; cm.nodes];
        cm.node_cons = vec![(b'-', b'-'); cm.nodes];
        cm.node_rf = vec![(b'-', b'-'); cm.nodes];
        cm.nodemap = vec![0; cm.nodes];

        let mut ndx: Option<usize> = None;
        let mut clen = 0usize;
        for v in 0..m {
            self.need_line("a state line")?;
            if self
                .line
                .split_ascii_whitespace()
                .next()
                .is_some_and(|t| t.starts_with('['))
            {
                let toks: Vec<&str> = self.line.split_ascii_whitespace().collect();
                if toks.len() < 4 {
                    return self.err("too few fields on a node line");
                }
                let Some(t) = node_code(toks[1]) else {
                    return self.err(format!("invalid node type {}", toks[1]));
                };
                let n = atoi(toks[2].as_bytes());
                if n < 0 || n as usize >= cm.nodes {
                    return self.err(format!("invalid node index {}", toks[2]));
                }
                let n = n as usize;
                cm.ndtype[n] = t;
                let ch = |i: usize| toks.get(i).map_or(b'-', |t| t.as_bytes()[0]);
                cm.node_cons[n] = (ch(6), ch(7));
                cm.node_rf[n] = (ch(8), ch(9));
                clen += match t {
                    nd::MATP => 2,
                    nd::MATL | nd::MATR => 1,
                    _ => 0,
                };
                cm.nodemap[n] = v;
                ndx = Some(n);
                self.need_line("a state line")?;
            }
            let Some(n) = ndx else {
                return self.err("a state line before the first node line");
            };
            let toks: Vec<&str> = self.line.split_ascii_whitespace().collect();
            if toks.len() < 10 {
                return self.err("too few fields on a state line");
            }
            let Some(t) = state_code(toks[0]) else {
                return self.err(format!("invalid state type {}", toks[0]));
            };
            if atoi(toks[1].as_bytes()) != v as i64 {
                return self.err(format!("state index {} should be {v}", toks[1]));
            }
            cm.sttype[v] = t;
            let int = |i: usize| atoi(toks[i].as_bytes()) as i32;
            cm.plast[v] = int(2);
            cm.pnum[v] = int(3);
            cm.cfirst[v] = int(4);
            cm.cnum[v] = int(5);
            cm.dmin2[v] = int(6);
            cm.dmin1[v] = int(7);
            cm.dmax1[v] = int(8);
            cm.dmax2[v] = int(9);
            let mut k = 10;
            if t != st::B {
                let nt = cm.cnum[v];
                if nt < 0 || nt as usize > MAXCONNECT {
                    return self.err(format!("invalid number of children {nt}"));
                }
                if toks.len() < k + nt as usize {
                    return self.err("too few transition scores on a state line");
                }
                for x in 0..nt as usize {
                    cm.t[v][x] = ascii2prob(toks[k], 1.0);
                    k += 1;
                }
            }
            match t {
                st::ML | st::MR | st::IL | st::IR => {
                    if toks.len() < k + 4 {
                        return self.err("too few emission scores on a state line");
                    }
                    for x in 0..4 {
                        cm.e[v][x] = ascii2prob(toks[k], cm.null[x]);
                        k += 1;
                    }
                }
                st::MP => {
                    if toks.len() < k + 16 {
                        return self.err("too few emission scores on a state line");
                    }
                    for x in 0..4 {
                        for y in 0..4 {
                            cm.e[v][x * 4 + y] = ascii2prob(toks[k], cm.null[x] * cm.null[y]);
                            k += 1;
                        }
                    }
                }
                _ => {}
            }
            cm.ndidx[v] = n;
            let Some(id) = unique_state(cm.ndtype[n], t) else {
                return self.err(format!(
                    "state type {} cannot be in node type {}",
                    toks[0], cm.ndtype[n]
                ));
            };
            cm.stid[v] = id;
        }
        cm.clen = clen;
        self.need_line("the closing //")?;
        if self.line.split_ascii_whitespace().next() != Some("//") {
            return self.err("expected the closing // after the last state");
        }

        // the filter HMM, kept as text
        self.need_line("the filter HMM")?;
        if !self.line.trim_start().starts_with("HMMER3/") {
            return self.err("expected the filter HMM (HMMER3/f) after the CM");
        }
        loop {
            cm.fp7_text.push_str(&self.line);
            if self.line.split_ascii_whitespace().next() == Some("//") {
                break;
            }
            self.need_line("the filter HMM's closing //")?;
        }

        renormalize(&mut cm);
        Ok(Some(cm))
    }
}

/// `CMRenormalize` on a model as read (no local begins or ends yet).
fn renormalize(cm: &mut Cm) {
    fnorm(&mut cm.null);
    for v in 0..cm.m {
        let t = cm.sttype[v];
        if cm.cnum[v] > 0 && t != st::B {
            let n = cm.cnum[v] as usize;
            fnorm(&mut cm.t[v][..n]);
        }
        match t {
            st::ML | st::MR | st::IL | st::IR => fnorm(&mut cm.e[v][..4]),
            st::MP => fnorm(&mut cm.e[v][..16]),
            _ => {}
        }
    }
}
