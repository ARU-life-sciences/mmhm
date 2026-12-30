//! Reading HMMER3 text model files (`p7_hmmfile.c`, `read_asc30hmm`).
//!
//! Formats HMMER3/a to HMMER3/f are read as HMMER 3.4 reads them, value for value. Unlike HMMER,
//! each model's own format tag is honoured, so a file mixing 3/e and 3/f models is read rather
//! than rejected, and a field with no number at all is an error rather than `atof`'s silent 0
//! (a number followed by junk, such as Pfam's `GA 21.1 21.1;`, is read as `atof` reads it).
//! Unknown header tags (Pfam's `BM` and `SM`, for instance) are skipped, as HMMER skips them.
//!
//! Speed: the file is read in large blocks and cut into models at their `//` lines; each model
//! is parsed from bytes with no per-line allocation. The body's numbers are almost all written
//! `%.5f`, so a token like `2.36553` is read as the integer 236553, and its probability
//! (`expf` of the negated value) is kept in a table shared by all readers: each distinct value
//! goes through `expf` once. [`HmmReader::read_all`] parses batches of models in parallel.

use std::fs::File;
use std::io::{self, Read};
use std::path::Path;
use std::sync::OnceLock;
use std::sync::atomic::{AtomicU32, Ordering};

use memchr::{memchr, memmem, memrchr};
use rayon::prelude::*;

use crate::alphabet::Alphabet;
use crate::error::{Error, Result};
use crate::float::{ftz, prob_from_neglog};
use crate::hmm::{Cutoffs, EvParams, Format, Hmm};

/// Smallest read from the underlying reader.
const BLOCK: usize = 1 << 22;
/// Bytes of models that `read_all` gathers before parsing them in parallel.
const BATCH: usize = 1 << 25;

/// Reads models from a HMMER3 text file, one at a time ([`read`](Self::read), or as an
/// iterator) or all at once in parallel ([`read_all`](Self::read_all)).
///
/// Every model in a file must have the same alphabet. Pressed binary databases (`.h3m`) and
/// HMMER2 files are not read; mmhm's own cache is read by [`crate::press`].
///
/// # Examples
///
/// ```
/// use mmhm::{Alphabet, HmmReader};
///
/// # let path = "tests/data/models/mixed_protein.hmm";
/// let mut names = Vec::new();
/// for hmm in HmmReader::open(path)? {
///     let hmm = hmm?;
///     assert_eq!(hmm.alphabet, Alphabet::Amino);
///     names.push((hmm.name, hmm.m));
/// }
/// assert_eq!(names.len(), 8);
/// assert_eq!(names[0], ("globins4".to_string(), 149));
/// assert_eq!(names[6], ("M1".to_string(), 1));
/// # Ok::<(), mmhm::Error>(())
/// ```
pub struct HmmReader<R> {
    r: R,
    buf: Vec<u8>,
    /// `buf[pos..end]` is read but not yet parsed.
    pos: usize,
    end: usize,
    eof: bool,
    /// Lines before `buf[pos]`.
    line_no: usize,
    alphabet: Option<Alphabet>,
}

impl HmmReader<Box<dyn Read + Send>> {
    /// Open a model file; `-` reads standard input. The file is plain text (no compression).
    ///
    /// # Errors
    ///
    /// [`Error::Input`] if the file can't be opened, with its path in the message. Nothing
    /// is read until the first [`read`](Self::read).
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::{Alphabet, HmmReader};
    ///
    /// # let path = "tests/data/models/MADE1.hmm";
    /// let mut r = HmmReader::open(path)?;
    /// let hmm = r.read()?.expect("a model");
    /// assert_eq!((hmm.name.as_str(), hmm.m, hmm.max_length), ("MADE1", 80, Some(426)));
    /// assert_eq!(r.alphabet(), Some(Alphabet::Dna));
    /// assert!(r.read()?.is_none());
    /// assert!(HmmReader::open("no/such/file.hmm").is_err());
    /// # Ok::<(), mmhm::Error>(())
    /// ```
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let path = path.as_ref();
        let inner: Box<dyn Read + Send> = if path.as_os_str() == "-" {
            Box::new(io::stdin())
        } else {
            Box::new(File::open(path).map_err(|e| {
                Error::Input(format!("failed to open model file {}: {e}", path.display()))
            })?)
        };
        Ok(HmmReader::new(inner))
    }
}

impl<R: Read> HmmReader<R> {
    /// A reader over the text of a model file from any [`Read`], such as a file opened
    /// elsewhere or bytes in memory.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::HmmReader;
    ///
    /// # let path = "tests/data/models/globins4.hmm";
    /// let text = std::fs::read(path)?;
    /// let models = HmmReader::new(&text[..]).read_all()?;
    /// assert_eq!(models.len(), 1);
    /// assert_eq!(models[0].name, "globins4");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn new(r: R) -> Self {
        HmmReader {
            r,
            buf: Vec::new(),
            pos: 0,
            end: 0,
            eof: false,
            line_no: 0,
            alphabet: None,
        }
    }

    /// The alphabet of the models read so far; every model in a file must share it.
    pub fn alphabet(&self) -> Option<Alphabet> {
        self.alphabet
    }

    /// Read more input into `buf[end..]`, compacting or growing the buffer when it is full.
    fn fill(&mut self) -> Result<()> {
        if self.end == self.buf.len() {
            if self.pos > 0 {
                self.buf.copy_within(self.pos..self.end, 0);
                self.end -= self.pos;
                self.pos = 0;
            }
            if self.end == self.buf.len() {
                let n = (self.buf.len() * 2).max(BLOCK);
                self.buf.resize(n, 0);
            }
        }
        loop {
            match self.r.read(&mut self.buf[self.end..]) {
                Ok(n) => {
                    self.end += n;
                    self.eof = n == 0;
                    return Ok(());
                }
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e.into()),
            }
        }
    }

    /// Read the next model, or `None` at the end of the file.
    ///
    /// # Errors
    ///
    /// - [`Error::Io`] if reading fails.
    /// - [`Error::Format`] if the model is malformed (no `HMMER3/a`-`f` tag, a HMMER2 model, a
    ///   missing `NAME`, `LENG` or `ALPH` line, a field that is not a number, too few fields,
    ///   no closing `//` ...), with the file's line number.
    /// - [`Error::Input`] if its alphabet differs from the earlier models'.
    pub fn read(&mut self) -> Result<Option<Hmm>> {
        loop {
            if let Some(end) = model_end(&self.buf[..self.end], self.pos, self.eof) {
                return self.take(end).map(Some);
            }
            if self.eof {
                if self.buf[self.pos..self.end].iter().all(|&c| is_ws(c)) {
                    self.pos = self.end;
                    return Ok(None);
                }
                // a model without its closing //: parse it for the error
                return self.take(self.end).map(Some);
            }
            self.fill()?;
        }
    }

    fn take(&mut self, end: usize) -> Result<Hmm> {
        let r = parse_model(&self.buf[self.pos..end], exp_cache());
        self.pos = end;
        self.accept(r)
    }

    /// Turn a parse result into a model or an error with the file's line number.
    fn accept(&mut self, r: ParseResult) -> Result<Hmm> {
        let base = self.line_no;
        let (abc, name) = match &r {
            Ok((h, _)) => (Some(h.alphabet), h.name.as_str()),
            Err(e) => (e.alphabet, "?"),
        };
        if let (Some(a), Some(prev)) = (abc, self.alphabet)
            && a != prev
        {
            return Err(Error::Input(format!(
                "alphabet type mismatch: model {name} (from line {}) is {}, but earlier models are {}",
                base + 1,
                a.name(),
                prev.name()
            )));
        }
        match r {
            Ok((h, nlines)) => {
                self.line_no += nlines;
                self.alphabet = Some(h.alphabet);
                Ok(h)
            }
            Err(e) => Err(Error::Format {
                line: base + e.line,
                msg: e.msg,
            }),
        }
    }
}

impl<R: Read> HmmReader<R> {
    /// Read up to `n` more models into `out` (fewer only at the end of the file), parsing them
    /// in parallel on rayon's thread pool. They come in file order; on an error, `out` holds
    /// the models before it, as [`read`](Self::read) one at a time would have given them.
    /// A short batch leaves what follows its last model (trailing text, or a model cut off)
    /// for the next call, so the file is done only when a call adds no model.
    ///
    /// # Errors
    ///
    /// As [`read`](Self::read): the first error in file order.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::HmmReader;
    ///
    /// # let path = "tests/data/models/mixed_dna.hmm";
    /// let mut r = HmmReader::open(path)?;
    /// let mut sizes = Vec::new();
    /// loop {
    ///     let mut batch = Vec::new();
    ///     r.read_batch(2, &mut batch)?;
    ///     if batch.is_empty() {
    ///         break;
    ///     }
    ///     sizes.push(batch.len());
    /// }
    /// assert_eq!(sizes, [2, 2, 1]);
    /// # Ok::<(), mmhm::Error>(())
    /// ```
    pub fn read_batch(&mut self, n: usize, out: &mut Vec<Hmm>) -> Result<()> {
        let cache = exp_cache();
        // complete models, as offsets from `pos` (which `fill` may move)
        let mut rel: Vec<(usize, usize)> = Vec::new();
        let mut p = self.pos;
        loop {
            while rel.len() < n {
                match model_end(&self.buf[..self.end], p, self.eof) {
                    Some(e) => {
                        rel.push((p - self.pos, e - self.pos));
                        p = e;
                    }
                    None => break,
                }
            }
            if rel.len() >= n || self.eof {
                break;
            }
            let off = p - self.pos;
            self.fill()?;
            p = self.pos + off;
        }
        if rel.is_empty() {
            // the end: whitespace, or a model without its closing //
            if n > 0
                && let Some(h) = self.read()?
            {
                out.push(h);
            }
            return Ok(());
        }
        let base = self.pos;
        let data = &self.buf;
        let parsed: Vec<ParseResult> = if rel.len() == 1 {
            vec![parse_model(&data[base + rel[0].0..base + rel[0].1], cache)]
        } else {
            rel.par_iter()
                .map(|&(s, e)| parse_model(&data[base + s..base + e], cache))
                .collect()
        };
        self.pos = base + rel[rel.len() - 1].1;
        out.reserve(parsed.len());
        for r in parsed {
            out.push(self.accept(r)?);
        }
        Ok(())
    }
}

impl<R: Read + Send> HmmReader<R> {
    /// Read every remaining model. Batches of models are parsed in parallel on rayon's thread
    /// pool while the next batch is read. The models come back in file order, and the first
    /// error in file order is the one reported.
    ///
    /// # Errors
    ///
    /// As [`read`](Self::read); the models before the error are dropped.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::{Alphabet, HmmReader};
    ///
    /// # let path = "tests/data/models/mixed_dna.hmm";
    /// let models = HmmReader::open(path)?.read_all()?;
    /// let names: Vec<&str> = models.iter().map(|h| h.name.as_str()).collect();
    /// assert_eq!(names, ["MADE1", "3box", "PSE", "ecori", "2OG-FeII_Oxy_3"]);
    /// assert!(models.iter().all(|h| h.alphabet == Alphabet::Dna));
    /// # Ok::<(), mmhm::Error>(())
    /// ```
    pub fn read_all(&mut self) -> Result<Vec<Hmm>> {
        let cache = exp_cache();
        let mut out = Vec::new();
        let mut cur: Vec<u8> = self.buf[self.pos..self.end].to_vec();
        self.buf = Vec::new();
        (self.pos, self.end) = (0, 0);
        if !self.eof {
            self.eof = read_more(&mut self.r, &mut cur, BATCH)?;
        }
        let mut next: Vec<u8> = Vec::new();
        loop {
            let eof = self.eof;
            let mut ranges = Vec::new();
            let mut p = 0;
            while let Some(e) = model_end(&cur, p, eof) {
                ranges.push((p, e));
                p = e;
            }
            if ranges.is_empty() {
                if eof {
                    // what is left is whitespace, or a model without its closing //
                    self.end = cur.len();
                    self.buf = cur;
                    if let Some(h) = self.read()? {
                        out.push(h);
                    }
                    return Ok(out);
                }
                // a single model larger than a batch
                self.eof = read_more(&mut self.r, &mut cur, BATCH)?;
                continue;
            }
            next.clear();
            next.extend_from_slice(&cur[p..]);
            let r = &mut self.r;
            let data = &cur;
            let (parsed, more) = rayon::join(
                || -> Vec<ParseResult> {
                    if ranges.len() == 1 {
                        vec![parse_model(&data[ranges[0].0..ranges[0].1], cache)]
                    } else {
                        ranges
                            .par_iter()
                            .map(|&(s, e)| parse_model(&data[s..e], cache))
                            .collect()
                    }
                },
                || {
                    if eof {
                        Ok(true)
                    } else {
                        read_more(r, &mut next, BATCH)
                    }
                },
            );
            out.reserve(parsed.len());
            for res in parsed {
                let h = self.accept(res)?;
                out.push(h);
            }
            self.eof = more?;
            std::mem::swap(&mut cur, &mut next);
        }
    }
}

/// Append up to `want` more bytes from `r`; true if the input ended.
fn read_more<R: Read>(r: &mut R, v: &mut Vec<u8>, want: usize) -> io::Result<bool> {
    let n = r.by_ref().take(want as u64).read_to_end(v)?;
    Ok(n < want)
}

impl<R: Read> Iterator for HmmReader<R> {
    type Item = Result<Hmm>;
    fn next(&mut self) -> Option<Self::Item> {
        self.read().transpose()
    }
}

/// The end of the next model in `data[from..]`: the index just past the line whose first token
/// is `//`. `None` if there is no complete model yet (more input may complete it).
fn model_end(data: &[u8], from: usize, eof: bool) -> Option<usize> {
    let mut i = from;
    while let Some(off) = memmem::find(&data[i..], b"//") {
        let at = i + off;
        let line_start = memrchr(b'\n', &data[from..at]).map_or(from, |p| from + p + 1);
        if data[line_start..at]
            .iter()
            .all(|&c| c == b' ' || c == b'\t')
        {
            let after = at + 2;
            if after == data.len() {
                return eof.then_some(after);
            }
            if is_ws(data[after]) {
                return match memchr(b'\n', &data[after..]) {
                    Some(p) => Some(after + p + 1),
                    None => eof.then_some(data.len()),
                };
            }
        }
        i = at + 1;
    }
    None
}

// ---- parsing one model from bytes ----

struct ParseError {
    /// 1-based line within the model's bytes
    line: usize,
    msg: String,
    /// The model's alphabet, if its ALPH line was read before the error: a mismatch with the
    /// file's earlier models is reported in preference, as HMMER reports it at the ALPH line.
    alphabet: Option<Alphabet>,
}

/// A model and the number of lines it took, or an error.
type ParseResult = std::result::Result<(Hmm, usize), ParseError>;
type PResult<T> = std::result::Result<T, ParseError>;

/// C's `isspace`.
#[inline(always)]
fn is_ws(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c)
}

/// Lines of one model; blank lines are skipped (`esl_fileparser_NextLine`) but counted.
struct Cursor<'a> {
    s: &'a [u8],
    pos: usize,
    line: usize,
}

impl<'a> Cursor<'a> {
    fn next_line(&mut self) -> Option<&'a [u8]> {
        while self.pos < self.s.len() {
            let rest = &self.s[self.pos..];
            let end = memchr(b'\n', rest).unwrap_or(rest.len());
            self.pos += (end + 1).min(rest.len());
            self.line += 1;
            let line = &rest[..end];
            if line.iter().any(|&c| !is_ws(c)) {
                return Some(line);
            }
        }
        None
    }

    fn need(&mut self, what: &str) -> PResult<&'a [u8]> {
        match self.next_line() {
            Some(l) => Ok(l),
            None => Err(self.err(format!("premature end of file: {what}"))),
        }
    }

    fn err(&self, msg: impl Into<String>) -> ParseError {
        ParseError {
            line: self.line,
            msg: msg.into(),
            alphabet: None,
        }
    }
}

/// Whitespace-separated tokens of a line.
#[derive(Clone)]
struct Toks<'a> {
    s: &'a [u8],
    i: usize,
}

impl<'a> Toks<'a> {
    fn new(s: &'a [u8]) -> Self {
        Toks { s, i: 0 }
    }

    /// What is left of the line after the tokens taken so far.
    fn rest(&self) -> &'a [u8] {
        &self.s[self.i..]
    }
}

impl<'a> Iterator for Toks<'a> {
    type Item = &'a [u8];
    #[inline]
    fn next(&mut self) -> Option<&'a [u8]> {
        let s = self.s;
        let mut i = self.i;
        while i < s.len() && is_ws(s[i]) {
            i += 1;
        }
        if i == s.len() {
            self.i = i;
            return None;
        }
        let start = i;
        while i < s.len() && !is_ws(s[i]) {
            i += 1;
        }
        self.i = i;
        Some(&s[start..i])
    }
}

fn first_tok(line: &[u8]) -> &[u8] {
    Toks::new(line).next().unwrap_or(b"")
}

fn lossy(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

/// The rest of a line, without leading whitespace or a trailing CR
/// (`esl_fileparser_GetRemainingLine`).
fn remainder(rest: &[u8]) -> &[u8] {
    let start = rest.iter().position(|&c| !is_ws(c)).unwrap_or(rest.len());
    let rest = &rest[start..];
    let end = rest
        .iter()
        .position(|&c| c == b'\r' || c == b'\n')
        .unwrap_or(rest.len());
    &rest[..end]
}

const POW10: [f64; 23] = [
    1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16,
    1e17, 1e18, 1e19, 1e20, 1e21, 1e22,
];

/// The value `atof` gives a token: `strtod` of its numeric prefix. `None` if there is no number
/// at the start, where `atof` would give 0.
///
/// Plain decimals of up to 18 digits with up to 22 after the point take Clinger's fast path: the
/// digits as an integer below 2^53 and the power of ten are both exact doubles, so one IEEE
/// division gives the correctly rounded value, which is what `strtod` returns. Everything else
/// goes to Rust's parser, which is also correctly rounded.
#[inline]
pub(crate) fn real(tok: &[u8]) -> Option<f64> {
    let mut i = 0;
    let neg = match tok.first() {
        Some(b'-') => {
            i = 1;
            true
        }
        Some(b'+') => {
            i = 1;
            false
        }
        _ => false,
    };
    let mut mant: u64 = 0;
    let mut ndig = 0usize;
    let mut frac = 0usize;
    while i < tok.len() && tok[i].is_ascii_digit() {
        mant = mant.wrapping_mul(10).wrapping_add((tok[i] - b'0') as u64);
        ndig += 1;
        i += 1;
    }
    if i < tok.len() && tok[i] == b'.' {
        i += 1;
        while i < tok.len() && tok[i].is_ascii_digit() {
            mant = mant.wrapping_mul(10).wrapping_add((tok[i] - b'0') as u64);
            ndig += 1;
            frac += 1;
            i += 1;
        }
    }
    let has_exp = i < tok.len() && (tok[i] | 0x20) == b'e';
    if ndig == 0 || has_exp || ndig > 18 || mant >= (1 << 53) || frac > 22 {
        return real_slow(tok);
    }
    let v = mant as f64 / POW10[frac];
    Some(if neg { -v } else { v })
}

/// `atof` for the tokens the fast path declines: exponents, long mantissas, inf and nan.
#[cold]
fn real_slow(tok: &[u8]) -> Option<f64> {
    let b = tok;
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
        return std::str::from_utf8(tok).ok()?.parse::<f64>().ok();
    }
    if i < b.len() && (b[i] | 0x20) == b'e' {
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
    // the prefix is ASCII digits, signs, '.' and 'e'
    std::str::from_utf8(&b[..i]).ok()?.parse::<f64>().ok()
}

/// `atoi()`: optional sign and leading digits; 0 if there are none.
pub(crate) fn atoi(tok: &[u8]) -> i64 {
    let (neg, digits) = match tok.first() {
        Some(b'-') => (true, &tok[1..]),
        Some(b'+') => (false, &tok[1..]),
        _ => (false, tok),
    };
    let mut v: i64 = 0;
    for &c in digits.iter().take_while(|c| c.is_ascii_digit()) {
        v = v.wrapping_mul(10).wrapping_add((c - b'0') as i64);
    }
    if neg { -v } else { v }
}

/// A count that must be positive (LENG, MAXL, NSEQ), read with `atoi`.
fn count(tok: &[u8]) -> Option<usize> {
    let v = atoi(tok);
    (v > 0).then_some(v as usize)
}

/// Entries in the probability table: `%.5f` values below 41.94304.
const CACHE_N: usize = 1 << 22;
static EXP_CACHE: OnceLock<Vec<AtomicU32>> = OnceLock::new();

/// `expf(-x)` for x = i / 1e5, by i; 0 means not yet computed, and stored entries have the sign
/// bit set (probabilities are never negative), so a stored +0.0 is distinguishable.
fn exp_cache() -> &'static [AtomicU32] {
    EXP_CACHE.get_or_init(|| (0..CACHE_N).map(|_| AtomicU32::new(0)).collect())
}

/// A probability token: `*` is 0, otherwise `expf(-atof(tok))`.
#[inline]
fn prob(tok: &[u8], cache: &[AtomicU32]) -> Option<f32> {
    if tok[0] == b'*' {
        return Some(0.0);
    }
    let n = tok.len();
    if (7..=12).contains(&n) && tok[n - 6] == b'.' {
        let mut m: u64 = 0;
        let mut ok = true;
        for (j, &c) in tok.iter().enumerate() {
            if j == n - 6 {
                continue;
            }
            let d = c.wrapping_sub(b'0');
            ok &= d <= 9;
            m = m * 10 + d as u64;
        }
        if ok && (m as usize) < CACHE_N {
            return Some(cached_prob(m as usize, cache));
        }
    }
    real(tok).map(prob_from_neglog)
}

/// Fill `out` from the next tokens of a line.
#[inline]
fn probs_into(
    t: &mut Toks,
    out: &mut [f32],
    cache: &[AtomicU32],
    c: &Cursor,
    what: &str,
) -> PResult<()> {
    if let Some(i) = probs_fast(t.s, t.i, out, cache) {
        t.i = i;
        return Ok(());
    }
    let n = out.len();
    for (x, slot) in out.iter_mut().enumerate() {
        let Some(tok) = t.next() else {
            return Err(c.err(format!("too few fields on {what}: expected {n}, got {x}")));
        };
        *slot =
            prob(tok, cache).ok_or_else(|| c.err(format!("invalid number {:?}", lossy(tok))))?;
    }
    Ok(())
}

/// The common case of [`probs_into`] in one pass: every token is `digits.ddddd` (1 to 6
/// integer digits, exactly 5 decimals) separated by spaces or tabs, and below the table's
/// limit. Returns the position after the last token, or `None` to fall back to the general
/// path (for `*`, other formats, or anything malformed), having written nothing that matters.
#[inline]
fn probs_fast(line: &[u8], mut i: usize, out: &mut [f32], cache: &[AtomicU32]) -> Option<usize> {
    let n = line.len();
    for slot in out.iter_mut() {
        while i < n && (line[i] == b' ' || line[i] == b'\t') {
            i += 1;
        }
        let start = i;
        let mut m: u32 = 0;
        while i < n {
            let d = line[i].wrapping_sub(b'0');
            if d > 9 {
                break;
            }
            m = m.wrapping_mul(10).wrapping_add(d as u32);
            i += 1;
        }
        let nint = i - start;
        if nint == 0 || nint > 6 || i + 6 > n || line[i] != b'.' {
            return None;
        }
        for &ch in &line[i + 1..i + 6] {
            let d = ch.wrapping_sub(b'0');
            if d > 9 {
                return None;
            }
            m = m * 10 + d as u32;
        }
        i += 6;
        if (i < n && !is_ws(line[i])) || m as usize >= CACHE_N {
            return None;
        }
        *slot = cached_prob(m as usize, cache);
    }
    Some(i)
}

/// `expf(-m / 1e5)` through the shared table.
#[inline(always)]
fn cached_prob(m: usize, cache: &[AtomicU32]) -> f32 {
    let slot = &cache[m];
    let v = slot.load(Ordering::Relaxed);
    if v != 0 {
        return f32::from_bits(v & 0x7fff_ffff);
    }
    // m / 1e5 is exactly what strtod gives for the token (see `real`)
    let p = prob_from_neglog(m as f64 / 1e5);
    slot.store(p.to_bits() | 0x8000_0000, Ordering::Relaxed);
    p
}

fn yes_no(tok: &[u8], tag: &[u8], c: &Cursor) -> PResult<bool> {
    if tok.eq_ignore_ascii_case(b"yes") {
        Ok(true)
    } else if tok.eq_ignore_ascii_case(b"no") {
        Ok(false)
    } else {
        Err(c.err(format!(
            "{} header line must say yes/no, not {}",
            lossy(tag),
            lossy(tok)
        )))
    }
}

/// Parse one model from its bytes (`read_asc30hmm`); also returns the number of lines.
fn parse_model(s: &[u8], cache: &[AtomicU32]) -> ParseResult {
    let mut abc = None;
    parse_model_inner(s, cache, &mut abc).map_err(|mut e| {
        e.alphabet = abc;
        e
    })
}

fn parse_model_inner(
    s: &[u8],
    cache: &[AtomicU32],
    seen_alphabet: &mut Option<Alphabet>,
) -> ParseResult {
    let mut c = Cursor { s, pos: 0, line: 0 };
    let Some(first) = c.next_line() else {
        return Err(c.err("no model found"));
    };
    let tag = first_tok(first);
    let format = match std::str::from_utf8(tag).ok().and_then(Format::from_tag) {
        Some(f) => f,
        None if tag.starts_with(b"HMMER2") => {
            return Err(c.err("HMMER2 model files are not supported; convert with `hmmconvert`"));
        }
        None => {
            return Err(c.err(format!("expected a HMMER3/a-f tag, found {:?}", lossy(tag))));
        }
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
    let num = |tok: &[u8], c: &Cursor| -> PResult<f64> {
        real(tok).ok_or_else(|| c.err(format!("invalid number {:?}", lossy(tok))))
    };

    // Header section, up to the "HMM" line.
    loop {
        let line = c.need("no HMM line after the header")?;
        let mut t = Toks::new(line);
        let tag = t.next().unwrap();
        let mut arg = |what: &str| -> PResult<&[u8]> {
            t.next()
                .ok_or_else(|| c.err(format!("no {what} on {} line", lossy(tag))))
        };
        match tag {
            b"NAME" => name = Some(lossy(arg("name")?)),
            b"ACC" => acc = Some(lossy(arg("accession")?)),
            b"DESC" | b"DATE" => {
                let mut t = Toks::new(line);
                t.next();
                let r = remainder(t.rest());
                if r.is_empty() {
                    return Err(c.err(format!("no value on {} line", lossy(tag))));
                }
                if tag == b"DESC" {
                    // p7_hmm_SetDescription() chops trailing whitespace; DATE keeps it
                    desc = Some(lossy(r).trim_end().to_string());
                } else {
                    ctime = Some(lossy(r));
                }
            }
            b"LENG" => {
                let a = arg("model length")?;
                m = count(a)
                    .ok_or_else(|| c.err(format!("invalid model length {:?}", lossy(a))))?;
            }
            b"MAXL" if format >= Format::V3c => {
                let a = arg("max length")?;
                max_length = Some(
                    count(a).ok_or_else(|| c.err(format!("invalid max length {:?}", lossy(a))))?,
                );
            }
            b"ALPH" => {
                let a = arg("alphabet type")?;
                alphabet = Some(
                    std::str::from_utf8(a)
                        .ok()
                        .and_then(Alphabet::from_name)
                        .ok_or_else(|| c.err(format!("unrecognised alphabet type {}", lossy(a))))?,
                );
                *seen_alphabet = alphabet;
            }
            b"RF" => has_rf = yes_no(arg("yes/no")?, tag, &c)?,
            b"MM" => has_mm = yes_no(arg("yes/no")?, tag, &c)?,
            b"CONS" => has_cons = yes_no(arg("yes/no")?, tag, &c)?,
            b"CS" => has_cs = yes_no(arg("yes/no")?, tag, &c)?,
            b"MAP" => has_map = yes_no(arg("yes/no")?, tag, &c)?,
            b"COM" => {
                // skip the "[1]" number, keep the rest of the line
                let mut t = Toks::new(line);
                t.next();
                if t.next().is_none() {
                    return Err(c.err("no command number on COM line"));
                }
                let r = remainder(t.rest());
                if r.is_empty() {
                    return Err(c.err("no command on COM line"));
                }
                match &mut comlog {
                    None => comlog = Some(lossy(r)),
                    Some(s) => {
                        s.push('\n');
                        s.push_str(&String::from_utf8_lossy(r));
                    }
                }
            }
            b"NSEQ" => {
                let a = arg("nseq")?;
                nseq = Some(
                    count(a).ok_or_else(|| c.err(format!("invalid nseq {:?}", lossy(a))))? as u32,
                );
            }
            b"EFFN" => {
                let a = arg("eff_nseq")?;
                let v = num(a, &c)? as f32;
                if v.is_nan() || v <= 0.0 {
                    return Err(c.err(format!("invalid eff_nseq {:?}", lossy(a))));
                }
                eff_nseq = Some(v);
            }
            b"CKSUM" => {
                let a = arg("checksum")?;
                checksum = Some(atoi(a) as u32); // atoll() into a uint32_t, as HMMER
            }
            b"STATS" => {
                let toks: Vec<&[u8]> = Toks::new(line).collect();
                let need = if format >= Format::V3b { 5 } else { 4 };
                if toks.len() < need {
                    return Err(c.err("too few fields on STATS line"));
                }
                if !toks[1].eq_ignore_ascii_case(b"LOCAL") {
                    return Err(c.err(format!(
                        "failed to parse STATS: {} unrecognised",
                        lossy(toks[1])
                    )));
                }
                let which = toks[2].to_ascii_uppercase();
                if format >= Format::V3b {
                    let (a, b) = (num(toks[3], &c)? as f32, num(toks[4], &c)? as f32);
                    let (i, bit) = match which.as_slice() {
                        b"MSV" => (0, 1),
                        b"VITERBI" => (2, 2),
                        b"FORWARD" => (4, 4),
                        _ => {
                            return Err(c.err(format!(
                                "failed to parse STATS: {} unrecognised",
                                lossy(toks[2])
                            )));
                        }
                    };
                    ev[i] = ftz(a);
                    ev[i + 1] = ftz(b);
                    stats |= bit;
                } else {
                    // 3/a: STATS LOCAL VLAMBDA|VMU|FTAU value
                    let v = ftz(num(toks[3], &c)? as f32);
                    match which.as_slice() {
                        b"VLAMBDA" => {
                            (ev[1], ev[3], ev[5]) = (v, v, v);
                            stats |= 1;
                        }
                        b"VMU" => {
                            (ev[0], ev[2]) = (v, v);
                            stats |= 2;
                        }
                        b"FTAU" => {
                            ev[4] = v;
                            stats |= 4;
                        }
                        _ => {
                            return Err(c.err(format!(
                                "failed to parse STATS: {} unrecognised",
                                lossy(toks[2])
                            )));
                        }
                    }
                }
            }
            b"GA" | b"TC" | b"NC" => {
                let Some(abc) = alphabet else {
                    return Err(c.err(format!("{} line before the ALPH line", lossy(tag))));
                };
                let a = ftz(num(arg("cutoff")?, &c)? as f32);
                let b = if abc.is_nucleic() {
                    a
                } else {
                    ftz(num(arg("second cutoff")?, &c)? as f32)
                };
                match tag {
                    b"GA" => cutoffs.ga = Some((a, b)),
                    b"TC" => cutoffs.tc = Some((a, b)),
                    _ => cutoffs.nc = Some((a, b)),
                }
            }
            b"HMM" => break,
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
        _ => return Err(c.err("missing one or more STATS parameter lines")),
    };
    let Some(name) = name else {
        return Err(c.err("no NAME found for HMM"));
    };
    if m == 0 {
        return Err(c.err("no LENG found for HMM (or LENG <= 0)"));
    }
    let Some(abc) = alphabet else {
        return Err(c.err("no ALPH found for HMM"));
    };
    let k = abc.k();

    // The transition header line, then COMPO or node 0's insert emissions.
    c.need("no main model section")?;
    let mut line = c.need("no main model section")?;
    let mut compo = None;
    if first_tok(line) == b"COMPO" {
        let mut v = vec![0f32; k];
        let mut t = Toks::new(line);
        t.next();
        probs_into(&mut t, &mut v, cache, &c, "COMPO line")?;
        compo = Some(v);
        line = c.need("nothing after the COMPO line")?;
    }
    let mut mat = vec![0f32; (m + 1) * k];
    let mut ins = vec![0f32; (m + 1) * k];
    let mut tr = vec![[0f32; 7]; m + 1];
    mat[0] = 1.0;
    probs_into(
        &mut Toks::new(line),
        &mut ins[..k],
        cache,
        &c,
        "insert line, node 0",
    )?;
    let line = c.need("no node 0 transition line")?;
    probs_into(
        &mut Toks::new(line),
        &mut tr[0],
        cache,
        &c,
        "begin (0) transition line",
    )?;

    let mut rf = has_rf.then(|| vec![b' '; m + 1]);
    let mut mm = has_mm.then(|| vec![b' '; m + 1]);
    let mut cons = has_cons.then(|| vec![b' '; m + 1]);
    let mut cs = has_cs.then(|| vec![b' '; m + 1]);
    let mut map = has_map.then(|| vec![0u32; m + 1]);
    let has_cons_col = format >= Format::V3e;
    let has_mm_col = format >= Format::V3f;

    for node in 1..=m {
        let line = c.need("in the main model section")?;
        let mut t = Toks::new(line);
        let idx = t.next().unwrap();
        if atoi(idx) != node as i64 {
            return Err(c.err(format!(
                "expected match line to start with {node} (of {m}); saw {}",
                lossy(idx)
            )));
        }
        probs_into(
            &mut t,
            &mut mat[node * k..(node + 1) * k],
            cache,
            &c,
            "match line",
        )?;
        // MAP, then CONS (3/e+), RF, MM (3/f), CS
        let mut annot = |what: &str| -> PResult<&[u8]> {
            t.next().ok_or_else(|| {
                c.err(format!(
                    "missing {what} field on match line for node {node}"
                ))
            })
        };
        let a = annot("MAP")?;
        if let Some(v) = &mut map {
            v[node] = atoi(a) as u32;
        }
        if has_cons_col {
            let a = annot("CONS")?;
            if let Some(v) = &mut cons {
                v[node] = a[0];
            }
        }
        let a = annot("RF")?;
        if let Some(v) = &mut rf {
            v[node] = a[0];
        }
        if has_mm_col {
            let a = annot("MM")?;
            if let Some(v) = &mut mm {
                v[node] = a[0];
            }
        }
        let a = annot("CS")?;
        if let Some(v) = &mut cs {
            v[node] = a[0];
        }
        let line = c.need("no insert emission line")?;
        probs_into(
            &mut Toks::new(line),
            &mut ins[node * k..(node + 1) * k],
            cache,
            &c,
            "insert line",
        )?;
        let line = c.need("no transition line")?;
        probs_into(
            &mut Toks::new(line),
            &mut tr[node],
            cache,
            &c,
            "transition line",
        )?;
    }
    let line = c.need("missing //")?;
    if first_tok(line) != b"//" {
        return Err(c.err(format!(
            "expected closing //; found {}",
            lossy(first_tok(line))
        )));
    }
    // Formats before 3/e have no CONS column; HMMER computes one, which only matters for
    // alignment display, so it is left out here.
    if !has_cons_col {
        cons = None;
    }
    // Lines in this model's bytes: every line up to the "//" line has been counted.
    let nlines = c.line;

    Ok((
        Hmm {
            format,
            name,
            acc,
            desc,
            alphabet: abc,
            m,
            mat,
            ins,
            t: tr,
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
        },
        nlines,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn atof_prefixes() {
        assert_eq!(real(b"21.1;"), Some(21.1));
        assert_eq!(real(b"-4.1637"), Some(-4.1637));
        assert_eq!(real(b"1e-3x"), Some(1e-3));
        assert_eq!(real(b"1e"), Some(1.0));
        assert_eq!(real(b".5"), Some(0.5));
        assert_eq!(real(b"5."), Some(5.0));
        assert_eq!(real(b"inf"), Some(f64::INFINITY));
        assert_eq!(real(b";"), None);
        assert_eq!(real(b"-"), None);
        assert!(real(b"-0.0").unwrap().is_sign_negative());
        assert_eq!(count(b"149;"), Some(149));
        assert_eq!(count(b"0"), None);
        assert_eq!(atoi(b"-"), 0);
    }

    /// The fast path must give exactly what the general parser gives (both correctly rounded).
    #[test]
    fn fast_path_is_exact() {
        let mut x: u64 = 0x9E3779B97F4A7C15;
        for _ in 0..200_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let digits = 1 + (x % 17) as usize;
            let frac = (x >> 8) as usize % (digits + 1);
            let mant = (x >> 16) % 10u64.pow(digits as u32);
            let s = format!("{:0width$}", mant, width = digits);
            let tok = if frac == 0 {
                s.clone()
            } else {
                format!("{}.{}", &s[..digits - frac], &s[digits - frac..])
            };
            let want: f64 = tok.parse().unwrap();
            assert_eq!(
                real(tok.as_bytes()).unwrap().to_bits(),
                want.to_bits(),
                "{tok}"
            );
        }
    }

    /// Probabilities from the table equal the direct computation, including a second read.
    #[test]
    fn cached_probabilities_are_exact() {
        let cache = exp_cache();
        for tok in [
            "0.00000", "2.36553", "17.31234", "41.94303", "41.94304", "99.12345",
        ] {
            let direct = prob_from_neglog(tok.parse().unwrap());
            for _ in 0..2 {
                assert_eq!(
                    prob(tok.as_bytes(), cache).unwrap().to_bits(),
                    direct.to_bits(),
                    "{tok}"
                );
            }
        }
        assert_eq!(prob(b"*", cache), Some(0.0));
        assert_eq!(prob(b"1.0x000", cache), Some(prob_from_neglog(1.0)));
    }

    /// The one-pass line parser gives what the token-by-token one gives, or declines.
    #[test]
    fn fast_line_path_agrees() {
        let cache = exp_cache();
        let lines: [&[u8]; 7] = [
            b"      1   2.62748  4.47174 0.00000 12.57996   ",
            b"\t0.10000\t2.50000  3.00000 *",
            b"  1.0  2.00000  3.00000  4.00000",
            b"  1.000001  2.00000  3.00000  4.00000",
            b"  1.00000;  2.00000  3.00000  4.00000",
            b"  1234567.00000  2.00000  3.00000  4.00000",
            b"  1.00000",
        ];
        for line in lines {
            let mut t = Toks::new(line);
            if line.starts_with(b"      1") {
                t.next();
            }
            let mut fast = [f32::NAN; 4];
            let got = probs_fast(line, t.i, &mut fast, cache);
            let mut slow = [f32::NAN; 4];
            let mut t2 = t.clone();
            let c = Cursor {
                s: line,
                pos: 0,
                line: 1,
            };
            let ok = (|| -> PResult<()> {
                for slot in slow.iter_mut() {
                    *slot = prob(t2.next().ok_or_else(|| c.err("short"))?, cache)
                        .ok_or_else(|| c.err("bad"))?;
                }
                Ok(())
            })();
            if let Some(i) = got {
                assert!(ok.is_ok(), "{:?}", String::from_utf8_lossy(line));
                assert_eq!(fast.map(f32::to_bits), slow.map(f32::to_bits));
                assert_eq!(i, t2.i);
            }
        }
        // the first line takes the fast path, the "*", short and junk ones don't
        let mut v = [0f32; 4];
        assert!(probs_fast(lines[0], 7, &mut v, cache).is_some());
        assert!(probs_fast(lines[1], 0, &mut v, cache).is_none());
        assert!(probs_fast(lines[4], 0, &mut v, cache).is_none());
        assert!(probs_fast(lines[6], 0, &mut v, cache).is_none());
    }

    fn read_str(s: &str) -> Result<Vec<Hmm>> {
        HmmReader::new(s.as_bytes()).read_all()
    }

    fn read_str_serial(s: &str) -> Result<Vec<Hmm>> {
        HmmReader::new(s.as_bytes()).collect()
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
        assert_eq!(v, read_str_serial(TINY).unwrap());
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
        for read in [read_str, read_str_serial] {
            let e = read(&TINY.replace("      2   3.00000", "      3   3.00000")).unwrap_err();
            assert!(
                e.to_string()
                    .starts_with("line 31: expected match line to start with 2"),
                "{e}"
            );
            // in a second model, the line counts on from the first
            let two = format!(
                "{TINY}\n{}",
                TINY.replace("      2   3.00000", "      3   3.00000")
            );
            let e = read(&two).unwrap_err();
            assert!(e.to_string().starts_with("line 66:"), "{e}");
            let e = read(&TINY.replace("//\n", "")).unwrap_err();
            assert!(e.to_string().contains("missing //"), "{e}");
            let e = read(&TINY.replace("STATS LOCAL MSV      -5.0000  0.70000\n", "")).unwrap_err();
            assert!(e.to_string().contains("STATS"), "{e}");
            let e = read("HMMER2.0  [2.3.2]\nNAME x\n").unwrap_err();
            assert!(e.to_string().contains("HMMER2"), "{e}");
            assert!(read("").unwrap().is_empty());
            assert!(read("\n  \n").unwrap().is_empty());
        }
    }

    #[test]
    fn several_models_and_alphabet_mismatch() {
        // "//" inside a description is not the end of a model
        let two = format!(
            "{}\n{}",
            TINY,
            TINY.replace("NAME  tiny", "NAME  tiny2")
                .replace("DESC  a two-node", "DESC  see http://x.org/ //")
        );
        for read in [read_str, read_str_serial] {
            let v = read(&two).unwrap();
            assert_eq!(
                v.iter().map(|h| h.name.as_str()).collect::<Vec<_>>(),
                ["tiny", "tiny2"]
            );
            assert_eq!(
                v[1].desc.as_deref(),
                Some("see http://x.org/ // test model")
            );
            let mixed = format!("{}{}", TINY, TINY.replace("ALPH  DNA", "ALPH  amino"));
            assert!(matches!(read(&mixed), Err(Error::Input(_))));
        }
    }

    /// A reader that returns a few bytes at a time, as a pipe might.
    struct Trickle<'a>(&'a [u8], usize);
    impl Read for Trickle<'_> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = self.1.min(buf.len()).min(self.0.len());
            buf[..n].copy_from_slice(&self.0[..n]);
            self.0 = &self.0[n..];
            Ok(n)
        }
    }

    #[test]
    fn short_reads() {
        let many: String = (0..50)
            .map(|i| TINY.replace("NAME  tiny", &format!("NAME  m{i}")))
            .collect();
        let want = read_str(&many).unwrap();
        assert_eq!(want.len(), 50);
        for step in [1, 7, 64, 4096] {
            let got: Vec<Hmm> = HmmReader::new(Trickle(many.as_bytes(), step))
                .collect::<Result<_>>()
                .unwrap();
            assert_eq!(got, want, "step {step}");
            let got = HmmReader::new(Trickle(many.as_bytes(), step))
                .read_all()
                .unwrap();
            assert_eq!(got, want, "step {step}");
        }
    }

    /// `read_batch`, in any batch size and over short reads, gives the models `read` gives, and
    /// on a broken model the ones before it, then the error.
    #[test]
    fn batches_match_one_at_a_time() {
        let many: String = (0..23)
            .map(|i| TINY.replace("NAME  tiny", &format!("NAME  m{i}")))
            .collect();
        let want = read_str(&many).unwrap();
        for step in [1, 13, 4096] {
            for n in [1, 2, 5, 23, 24, 100] {
                let mut r = HmmReader::new(Trickle(many.as_bytes(), step));
                let mut got = Vec::new();
                loop {
                    let before = got.len();
                    r.read_batch(n, &mut got).unwrap();
                    assert!(got.len() - before <= n);
                    if got.len() - before < n {
                        break;
                    }
                }
                assert_eq!(got, want, "step {step} n {n}");
            }
        }
        // model 6 (from 0) is cut short: models 0-5, then the same error as `read` gives
        let cut = many.find("NAME  m6").unwrap() + 200;
        let broken = format!("{}\n", &many[..cut]);
        let mut serial = HmmReader::new(broken.as_bytes());
        let mut ok = Vec::new();
        let err = loop {
            match serial.read() {
                Ok(Some(h)) => ok.push(h),
                Ok(None) => panic!("no error"),
                Err(e) => break e.to_string(),
            }
        };
        assert_eq!(ok.len(), 6);
        for n in [1, 4, 100] {
            let mut r = HmmReader::new(broken.as_bytes());
            let mut got = Vec::new();
            let e = loop {
                match r.read_batch(n, &mut got) {
                    Ok(()) => {}
                    Err(e) => break e.to_string(),
                }
            };
            assert_eq!(got, ok, "n {n}");
            assert_eq!(e, err, "n {n}");
        }
    }
}
