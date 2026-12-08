//! Reading HMMER3 text model files (`p7_hmmfile.c`, `read_asc30hmm`).
//!
//! Formats HMMER3/a to HMMER3/f are read as HMMER 3.4 reads them, value for value. Unlike HMMER,
//! each model's own format tag is honoured, so a file mixing 3/e and 3/f models is read rather
//! than rejected, and a field with no number at all is an error rather than `atof`'s silent 0
//! (a number followed by junk, such as Pfam's `GA 21.1 21.1;`, is read as `atof` reads it). Unknown
//! header tags (Pfam's `BM` and `SM`, for instance) are skipped, as HMMER skips them.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use crate::alphabet::Alphabet;
use crate::error::{Error, Result};
use crate::float::{ftz, prob_from_neglog};
use crate::hmm::{Cutoffs, EvParams, Format, Hmm};

/// Reads models one at a time from a HMMER3 text file.
pub struct HmmReader<R> {
    r: R,
    line: Vec<u8>,
    line_no: usize,
    alphabet: Option<Alphabet>,
}

impl HmmReader<BufReader<Box<dyn Read + Send>>> {
    /// Open a model file; `-` reads standard input.
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let path = path.as_ref();
        let inner: Box<dyn Read + Send> = if path.as_os_str() == "-" {
            Box::new(io::stdin())
        } else {
            Box::new(File::open(path).map_err(|e| {
                Error::Input(format!("failed to open model file {}: {e}", path.display()))
            })?)
        };
        Ok(HmmReader::new(BufReader::with_capacity(1 << 16, inner)))
    }
}

impl<R: BufRead> HmmReader<R> {
    pub fn new(r: R) -> Self {
        HmmReader {
            r,
            line: Vec::new(),
            line_no: 0,
            alphabet: None,
        }
    }

    /// The alphabet of the models read so far; every model in a file must share it.
    pub fn alphabet(&self) -> Option<Alphabet> {
        self.alphabet
    }

    /// Read every remaining model.
    pub fn read_all(&mut self) -> Result<Vec<Hmm>> {
        let mut v = Vec::new();
        while let Some(h) = self.read()? {
            v.push(h);
        }
        Ok(v)
    }

    fn err<T>(&self, msg: impl Into<String>) -> Result<T> {
        Err(Error::Format {
            line: self.line_no,
            msg: msg.into(),
        })
    }

    /// Advance to the next line that has a token (`esl_fileparser_NextLine`); false at EOF.
    fn next_line(&mut self) -> Result<bool> {
        loop {
            self.line.clear();
            if self.r.read_until(b'\n', &mut self.line)? == 0 {
                return Ok(false);
            }
            self.line_no += 1;
            if self.line.iter().any(|c| !c.is_ascii_whitespace()) {
                return Ok(true);
            }
        }
    }

    fn need_line(&mut self, what: &str) -> Result<()> {
        if self.next_line()? {
            Ok(())
        } else {
            self.err(format!("premature end of file: {what}"))
        }
    }

    /// Read the next model, or `None` at the end of the file.
    pub fn read(&mut self) -> Result<Option<Hmm>> {
        if !self.next_line()? {
            return Ok(None);
        }
        let tag = first_token(&self.line);
        let format = match Format::from_tag(tag) {
            Some(f) => f,
            None if tag.starts_with("HMMER2") => {
                return self.err("HMMER2 model files are not supported; convert with `hmmconvert`");
            }
            None => return self.err(format!("expected a HMMER3/a-f tag, found {tag:?}")),
        };

        let mut name = None;
        let mut acc = None;
        let mut desc = None;
        let mut m = 0usize;
        let mut max_length = None;
        let mut alphabet: Option<Alphabet> = None;
        let (mut has_rf, mut has_mm, mut has_cons, mut has_cs, mut has_map) =
            (false, false, false, false, false);
        let mut ctime = None;
        let mut comlog: Option<String> = None;
        let mut nseq = None;
        let mut eff_nseq = None;
        let mut checksum = None;
        let mut ev = [0f32; 6];
        let mut stats = 0u32;
        let mut cutoffs = Cutoffs::default();

        // Header section, up to the "HMM" line.
        loop {
            self.need_line("no HMM line after the header")?;
            let line = std::mem::take(&mut self.line);
            let toks: Vec<&str> = tokens(&line).collect();
            let tag = toks[0];
            let arg = |i: usize, what: &str| -> Result<&str> {
                toks.get(i).copied().ok_or_else(|| Error::Format {
                    line: self.line_no,
                    msg: format!("no {what} on {tag} line"),
                })
            };
            match tag {
                "NAME" => name = Some(arg(1, "name")?.to_string()),
                "ACC" => acc = Some(arg(1, "accession")?.to_string()),
                // p7_hmm_SetDescription() chops trailing whitespace; DATE and COM keep it
                "DESC" => desc = Some(self.rest(&line, 1, "description")?.trim_end().to_string()),
                "LENG" => {
                    m = parse_count(arg(1, "model length")?).ok_or_else(|| {
                        self.fmt_err(format!("invalid model length {:?}", toks[1]))
                    })?;
                }
                "MAXL" if format >= Format::V3c => {
                    max_length = Some(parse_count(arg(1, "max length")?).ok_or_else(|| {
                        self.fmt_err(format!("invalid max length {:?}", toks[1]))
                    })?);
                }
                "ALPH" => {
                    let a = arg(1, "alphabet type")?;
                    let abc = Alphabet::from_name(a)
                        .ok_or_else(|| self.fmt_err(format!("unrecognised alphabet type {a}")))?;
                    if let Some(prev) = self.alphabet
                        && prev != abc
                    {
                        return Err(Error::Input(format!(
                            "alphabet type mismatch: was {}, but model at line {} says {}",
                            prev.name(),
                            self.line_no,
                            abc.name()
                        )));
                    }
                    alphabet = Some(abc);
                }
                "RF" => has_rf = self.yes_no(arg(1, "yes/no")?, tag)?,
                "MM" => has_mm = self.yes_no(arg(1, "yes/no")?, tag)?,
                "CONS" => has_cons = self.yes_no(arg(1, "yes/no")?, tag)?,
                "CS" => has_cs = self.yes_no(arg(1, "yes/no")?, tag)?,
                "MAP" => has_map = self.yes_no(arg(1, "yes/no")?, tag)?,
                "DATE" => ctime = Some(self.rest(&line, 1, "date")?),
                "COM" => {
                    arg(1, "command number")?;
                    let c = self.rest(&line, 2, "command")?;
                    match &mut comlog {
                        None => comlog = Some(c),
                        Some(s) => {
                            s.push('\n');
                            s.push_str(&c);
                        }
                    }
                }
                "NSEQ" => {
                    let n = parse_count(arg(1, "nseq")?)
                        .ok_or_else(|| self.fmt_err(format!("invalid nseq {:?}", toks[1])))?;
                    nseq = Some(n as u32);
                }
                "EFFN" => {
                    let v = self.real(arg(1, "eff_nseq")?)? as f32;
                    if v.is_nan() || v <= 0.0 {
                        return self.err(format!("invalid eff_nseq {:?}", toks[1]));
                    }
                    eff_nseq = Some(v);
                }
                "CKSUM" => {
                    let v: i64 = arg(1, "checksum")?
                        .parse()
                        .map_err(|_| self.fmt_err(format!("invalid checksum {:?}", toks[1])))?;
                    checksum = Some(v as u32); // atoll() into a uint32_t, as HMMER
                }
                "STATS" if format >= Format::V3b => {
                    if toks.len() < 5 {
                        return self.err("too few fields on STATS line");
                    }
                    if !toks[1].eq_ignore_ascii_case("LOCAL") {
                        return self
                            .err(format!("failed to parse STATS: {} unrecognised", toks[1]));
                    }
                    let (a, b) = (self.real(toks[3])? as f32, self.real(toks[4])? as f32);
                    let (i, bit) = match toks[2].to_ascii_uppercase().as_str() {
                        "MSV" => (0, 1),
                        "VITERBI" => (2, 2),
                        "FORWARD" => (4, 4),
                        _ => {
                            return self
                                .err(format!("failed to parse STATS: {} unrecognised", toks[2]));
                        }
                    };
                    ev[i] = ftz(a);
                    ev[i + 1] = ftz(b);
                    stats |= bit;
                }
                "STATS" => {
                    // 3/a: STATS LOCAL VLAMBDA|VMU|FTAU value
                    if toks.len() < 4 {
                        return self.err("too few fields on STATS line");
                    }
                    if !toks[1].eq_ignore_ascii_case("LOCAL") {
                        return self
                            .err(format!("failed to parse STATS: {} unrecognised", toks[1]));
                    }
                    let v = ftz(self.real(toks[3])? as f32);
                    match toks[2].to_ascii_uppercase().as_str() {
                        "VLAMBDA" => {
                            (ev[1], ev[3], ev[5]) = (v, v, v);
                            stats |= 1;
                        }
                        "VMU" => {
                            (ev[0], ev[2]) = (v, v);
                            stats |= 2;
                        }
                        "FTAU" => {
                            ev[4] = v;
                            stats |= 4;
                        }
                        _ => {
                            return self
                                .err(format!("failed to parse STATS: {} unrecognised", toks[2]));
                        }
                    }
                }
                "GA" | "TC" | "NC" => {
                    let Some(abc) = alphabet else {
                        return self.err(format!("{tag} line before the ALPH line"));
                    };
                    let a = ftz(self.real(arg(1, "cutoff")?)? as f32);
                    let b = if abc.is_nucleic() {
                        a
                    } else {
                        ftz(self.real(arg(2, "second cutoff")?)? as f32)
                    };
                    match tag {
                        "GA" => cutoffs.ga = Some((a, b)),
                        "TC" => cutoffs.tc = Some((a, b)),
                        _ => cutoffs.nc = Some((a, b)),
                    }
                }
                "HMM" => break,
                _ => {} // unknown tags are skipped, as in HMMER
            }
        }

        let evparams = match stats {
            7 => Some(EvParams {
                msv_mu: ev[0],
                msv_lambda: ev[1],
                vit_mu: ev[2],
                vit_lambda: ev[3],
                fwd_tau: ev[4],
                fwd_lambda: ev[5],
            }),
            0 => None,
            _ => return self.err("missing one or more STATS parameter lines"),
        };
        let Some(name) = name else {
            return self.err("no NAME found for HMM");
        };
        if m == 0 {
            return self.err("no LENG found for HMM (or LENG <= 0)");
        }
        let Some(abc) = alphabet else {
            return self.err("no ALPH found for HMM");
        };
        self.alphabet = Some(abc);
        let k = abc.k();

        // The transition header line, then COMPO or node 0's insert emissions.
        self.need_line("no main model section")?;
        self.need_line("no main model section")?;
        let mut compo = None;
        if first_token(&self.line) == "COMPO" {
            let line = std::mem::take(&mut self.line);
            compo = Some(self.probs(&line, 1, k, "COMPO line")?);
            self.need_line("nothing after the COMPO line")?;
        }
        let mut mat = vec![0f32; (m + 1) * k];
        let mut ins = vec![0f32; (m + 1) * k];
        let mut t = vec![[0f32; 7]; m + 1];
        mat[0] = 1.0;
        let line = std::mem::take(&mut self.line);
        ins[..k].copy_from_slice(&self.probs(&line, 0, k, "insert line, node 0")?);
        self.need_line("no node 0 transition line")?;
        let line = std::mem::take(&mut self.line);
        t[0].copy_from_slice(&self.probs(&line, 0, 7, "begin (0) transition line")?);

        let mut rf = has_rf.then(|| vec![b' '; m + 1]);
        let mut mm = has_mm.then(|| vec![b' '; m + 1]);
        let mut cons = has_cons.then(|| vec![b' '; m + 1]);
        let mut cs = has_cs.then(|| vec![b' '; m + 1]);
        let mut map = has_map.then(|| vec![0u32; m + 1]);

        for node in 1..=m {
            self.need_line(&format!("at node {node} of {m}"))?;
            let line = std::mem::take(&mut self.line);
            let toks: Vec<&str> = tokens(&line).collect();
            if toks[0].parse::<usize>().ok() != Some(node) {
                return self.err(format!(
                    "expected match line to start with {node} (of {m}); saw {}",
                    toks[0]
                ));
            }
            mat[node * k..(node + 1) * k].copy_from_slice(&self.probs(
                &line,
                1,
                k,
                "match line",
            )?);
            // MAP, then CONS (3/e+), RF, MM (3/f), CS
            let ann = &toks[(1 + k).min(toks.len())..];
            let nann = 3 + usize::from(format >= Format::V3e) + usize::from(format >= Format::V3f);
            if ann.len() < nann {
                return self.err(format!(
                    "missing annotation fields on match line for node {node}"
                ));
            }
            if let Some(map) = &mut map {
                map[node] = ann[0]
                    .parse()
                    .map_err(|_| self.fmt_err(format!("invalid MAP field at node {node}")))?;
            }
            let mut ann = ann[1..].iter().map(|t| t.as_bytes()[0]);
            if format >= Format::V3e {
                let c = ann.next().unwrap();
                if let Some(v) = &mut cons {
                    v[node] = c;
                }
            }
            let c = ann.next().unwrap();
            if let Some(v) = &mut rf {
                v[node] = c;
            }
            if format >= Format::V3f {
                let c = ann.next().unwrap();
                if let Some(v) = &mut mm {
                    v[node] = c;
                }
            }
            let c = ann.next().unwrap();
            if let Some(v) = &mut cs {
                v[node] = c;
            }

            self.need_line(&format!("no insert emission line, node {node}"))?;
            let line = std::mem::take(&mut self.line);
            ins[node * k..(node + 1) * k].copy_from_slice(&self.probs(
                &line,
                0,
                k,
                "insert line",
            )?);
            self.need_line(&format!("no transition line, node {node}"))?;
            let line = std::mem::take(&mut self.line);
            t[node].copy_from_slice(&self.probs(&line, 0, 7, "transition line")?);
        }
        self.need_line("missing //")?;
        if first_token(&self.line) != "//" {
            return self.err(format!(
                "expected closing //; found {}",
                first_token(&self.line)
            ));
        }
        // Formats before 3/e have no CONS column; HMMER computes one, which only matters for
        // alignment display, so it is left out here.
        if format < Format::V3e {
            cons = None;
        }

        Ok(Some(Hmm {
            format,
            name,
            acc,
            desc,
            alphabet: abc,
            m,
            mat,
            ins,
            t,
            compo,
            evparams,
            cutoffs,
            max_length,
            nseq,
            eff_nseq,
            checksum,
            ctime,
            comlog,
            rf,
            mm,
            consensus: cons,
            cs,
            map,
        }))
    }

    fn fmt_err(&self, msg: String) -> Error {
        Error::Format {
            line: self.line_no,
            msg,
        }
    }

    fn yes_no(&self, s: &str, tag: &str) -> Result<bool> {
        if s.eq_ignore_ascii_case("yes") {
            Ok(true)
        } else if s.eq_ignore_ascii_case("no") {
            Ok(false)
        } else {
            self.err(format!("{tag} header line must say yes/no, not {s}"))
        }
    }

    /// A real number as C's `atof` reads it: the longest numeric prefix, so Pfam's
    /// `GA    21.1 21.1;` gives 21.1. A field with no number at all is an error, where `atof`
    /// would silently give 0.
    fn real(&self, s: &str) -> Result<f64> {
        atof(s).ok_or_else(|| self.fmt_err(format!("invalid number {s:?}")))
    }

    /// `n` probabilities from tokens `skip..` of a line: `*` is 0, otherwise `expf(-x)`.
    fn probs(&self, line: &[u8], skip: usize, n: usize, what: &str) -> Result<Vec<f32>> {
        let mut v = Vec::with_capacity(n);
        for tok in tokens(line).skip(skip).take(n) {
            v.push(if tok.starts_with('*') {
                0.0
            } else {
                prob_from_neglog(self.real(tok)?)
            });
        }
        if v.len() < n {
            return self.err(format!(
                "too few fields on {what}: expected {n}, got {}",
                v.len()
            ));
        }
        Ok(v)
    }

    /// The rest of the line after `ntok` tokens, without leading whitespace or the line end
    /// (`esl_fileparser_GetRemainingLine`); trailing spaces are kept, as in HMMER.
    fn rest(&self, line: &[u8], ntok: usize, what: &str) -> Result<String> {
        let mut s = line;
        for _ in 0..ntok {
            let start = s
                .iter()
                .position(|c| !c.is_ascii_whitespace())
                .unwrap_or(s.len());
            s = &s[start..];
            let end = s
                .iter()
                .position(|c| c.is_ascii_whitespace())
                .unwrap_or(s.len());
            s = &s[end..];
        }
        let start = s
            .iter()
            .position(|c| !c.is_ascii_whitespace())
            .unwrap_or(s.len());
        let s = &s[start..];
        let end = s
            .iter()
            .position(|&c| c == b'\r' || c == b'\n')
            .unwrap_or(s.len());
        if end == 0 {
            return self.err(format!("no {what} found"));
        }
        Ok(String::from_utf8_lossy(&s[..end]).into_owned())
    }
}

impl<R: BufRead> Iterator for HmmReader<R> {
    type Item = Result<Hmm>;
    fn next(&mut self) -> Option<Self::Item> {
        self.read().transpose()
    }
}

/// Whitespace-separated tokens of a line. Model files are ASCII; any other bytes in a token are
/// replaced, which only matters for names and descriptions.
fn tokens(line: &[u8]) -> impl Iterator<Item = &str> {
    line.split(|c| c.is_ascii_whitespace())
        .filter(|t| !t.is_empty())
        .map(|t| std::str::from_utf8(t).unwrap_or("\u{FFFD}"))
}

fn first_token(line: &[u8]) -> &str {
    tokens(line).next().unwrap_or("")
}

/// The numeric prefix of a token, as `strtod`/`atof` read it: `[+-]digits[.digits][e[+-]digits]`,
/// or `inf`/`nan`. `None` if there is no number at the start.
fn atof(s: &str) -> Option<f64> {
    let b = s.as_bytes();
    let mut i = usize::from(matches!(b.first(), Some(b'+' | b'-')));
    let int_start = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let mut ndig = i - int_start;
    if i < b.len() && b[i] == b'.' {
        let f = i + 1;
        let mut j = f;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        ndig += j - f;
        i = j;
    }
    if ndig == 0 {
        // no digits: only inf/infinity/nan, which Rust parses as strtod does
        return s.parse::<f64>().ok();
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        let mut j = i + 1;
        if j < b.len() && (b[j] == b'+' || b[j] == b'-') {
            j += 1;
        }
        let d = j;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        if j > d {
            i = j;
        }
    }
    s[..i].parse::<f64>().ok()
}

/// `atoi()` for a count that must be positive: the leading digits of the token.
fn parse_count(s: &str) -> Option<usize> {
    let end = s
        .bytes()
        .position(|c| !c.is_ascii_digit())
        .unwrap_or(s.len());
    s[..end].parse::<usize>().ok().filter(|&n| n > 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn atof_prefixes() {
        assert_eq!(atof("21.1;"), Some(21.1));
        assert_eq!(atof("-4.1637"), Some(-4.1637));
        assert_eq!(atof("1e-3x"), Some(1e-3));
        assert_eq!(atof("1e"), Some(1.0));
        assert_eq!(atof(".5"), Some(0.5));
        assert_eq!(atof("5."), Some(5.0));
        assert_eq!(atof("inf"), Some(f64::INFINITY));
        assert_eq!(atof(";"), None);
        assert_eq!(atof("-"), None);
        assert_eq!(parse_count("149;"), Some(149));
        assert_eq!(parse_count("0"), None);
    }

    fn read_str(s: &str) -> Result<Vec<Hmm>> {
        HmmReader::new(s.as_bytes()).read_all()
    }

    const TINY: &str = "HMMER3/f [3.4 | Aug 2023]
NAME  tiny
ACC   PF99999.1
DESC  a two-node test model\x20\x20
LENG  2
MAXL  12
ALPH  DNA
RF    no
MM    no
CONS  yes
CS    no
MAP   yes
DATE  Tue Dec  8 2026
COM   [1] hmmbuild tiny.hmm tiny.sto
NSEQ  3
EFFN  1.500000
CKSUM 4294967295
GA    20.00
STATS LOCAL MSV      -5.0000  0.70000
STATS LOCAL VITERBI  -6.0000  0.70000
STATS LOCAL FORWARD  -3.0000  0.70000
BM    hmmbuild tiny.hmm tiny.sto
HMM          A        C        G        T
            m->m     m->i     m->d     i->m     i->i     d->m     d->d
  COMPO   1.38629  1.38629  1.38629  1.38629
          1.38629  1.38629  1.38629  1.38629
          0.10000  2.50000  3.00000  0.60000  0.80000  0.00000        *
      1   0.10000  3.00000  3.00000  3.00000      1 a - - -
          1.38629  1.38629  1.38629  1.38629
          0.10000  2.50000  3.00000  0.60000  0.80000  0.40000  1.10000
      2   3.00000  3.00000  3.00000  0.10000      2 t - - -
          1.38629  1.38629  1.38629  1.38629
          0.00000        *        *  0.60000  0.80000  0.00000        *
//
";

    #[test]
    fn reads_every_field() {
        let v = read_str(TINY).unwrap();
        assert_eq!(v.len(), 1);
        let h = &v[0];
        assert_eq!(h.format, Format::V3f);
        assert_eq!(h.name, "tiny");
        assert_eq!(h.acc.as_deref(), Some("PF99999.1"));
        assert_eq!(h.desc.as_deref(), Some("a two-node test model")); // trailing spaces chopped
        assert_eq!(
            (h.m, h.max_length, h.alphabet),
            (2, Some(12), Alphabet::Dna)
        );
        assert_eq!(h.nseq, Some(3));
        assert_eq!(h.eff_nseq, Some(1.5));
        assert_eq!(h.checksum, Some(u32::MAX));
        assert_eq!(h.ctime.as_deref(), Some("Tue Dec  8 2026"));
        assert_eq!(h.comlog.as_deref(), Some("hmmbuild tiny.hmm tiny.sto"));
        // DNA models give one cutoff, used for both
        assert_eq!(h.cutoffs.ga, Some((20.0, 20.0)));
        let e = h.evparams.unwrap();
        assert_eq!(
            (e.msv_mu, e.vit_mu, e.fwd_tau, e.fwd_lambda),
            (-5.0, -6.0, -3.0, 0.7)
        );
        assert_eq!(h.consensus.as_deref(), Some(&b" at"[..]));
        assert_eq!(h.map.as_deref(), Some(&[0, 1, 2][..]));
        assert!(h.rf.is_none() && h.mm.is_none() && h.cs.is_none());
        assert_eq!(h.mat(0), &[1.0, 0.0, 0.0, 0.0]);
        assert_eq!(h.mat(1)[0], (-0.1f32).exp());
        assert_eq!(h.t[0][6], 0.0); // '*'
        assert_eq!(h.t[0][5], 1.0);
        assert_eq!(h.t[2][1], 0.0);
        assert_eq!(h.compo.as_ref().unwrap()[3], (-1.38629f32).exp());
    }

    #[test]
    fn rejects_bad_numbers() {
        // Pfam writes "GA    21.1 21.1;": atof reads the numeric prefix, and so does mmhm
        let h = &read_str(&TINY.replace("GA    20.00", "GA    20.00;")).unwrap()[0];
        assert_eq!(h.cutoffs.ga, Some((20.0, 20.0)));
        // but a field with no number at all is an error, where atof would give 0
        let e = read_str(&TINY.replace("GA    20.00", "GA    ;")).unwrap_err();
        assert!(matches!(e, Error::Format { line: 18, .. }), "{e}");
        let e = read_str(&TINY.replace(
            "0.10000  3.00000  3.00000  3.00000",
            "0.10000  3.00000  x  3.00000",
        ))
        .unwrap_err();
        assert!(matches!(e, Error::Format { line: 28, .. }), "{e}");
    }

    #[test]
    fn errors_name_the_line() {
        let e = read_str(&TINY.replace("      2   3.00000", "      3   3.00000")).unwrap_err();
        assert!(
            e.to_string()
                .starts_with("line 31: expected match line to start with 2"),
            "{e}"
        );
        let e = read_str(&TINY.replace("//\n", "")).unwrap_err();
        assert!(e.to_string().contains("missing //"), "{e}");
        let e = read_str(&TINY.replace("STATS LOCAL MSV      -5.0000  0.70000\n", "")).unwrap_err();
        assert!(e.to_string().contains("STATS"), "{e}");
        let e = read_str("HMMER2.0  [2.3.2]\nNAME x\n").unwrap_err();
        assert!(e.to_string().contains("HMMER2"), "{e}");
        assert!(read_str("").unwrap().is_empty());
    }

    #[test]
    fn several_models_and_alphabet_mismatch() {
        let two = format!("{}\n{}", TINY, TINY.replace("NAME  tiny", "NAME  tiny2"));
        let v = read_str(&two).unwrap();
        assert_eq!(
            v.iter().map(|h| h.name.as_str()).collect::<Vec<_>>(),
            ["tiny", "tiny2"]
        );
        let mixed = format!("{}{}", TINY, TINY.replace("ALPH  DNA", "ALPH  amino"));
        assert!(matches!(read_str(&mixed), Err(Error::Input(_))));
    }
}
