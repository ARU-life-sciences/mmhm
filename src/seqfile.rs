//! Target sequences from FASTA, parsed as Easel's FASTA reader parses them (`header_fasta`):
//! the name is the first run of non-space characters after `>` (spaces and tabs skipped), the
//! description the rest of the line after spaces and tabs, kept verbatim up to `\n`, `\r` or
//! Ctrl-A. Residues are digitised with the alphabet's FASTA input map: whitespace and the
//! characters Easel ignores are skipped, anything else outside the alphabet is an error.
//!
//! Compressed files are read too ([`open_input`]): gzip (Easel reads `.gz` files through
//! `gzip -dc`), BGZF and zstd, recognised from their first bytes whatever the file is called.
//!
//! [`read_fasta`] reads a whole file into [`Seq`] records; [`parse_fasta`] parses text in
//! memory; [`FastaStream`] reads a file a piece at a time, for genomes too large to hold.
//! Sequences are digitised with the alphabet given (the query model's), so a residue the
//! alphabet doesn't have is an error, as in HMMER.
//!
//! ```
//! use mmhm::{Alphabet, seqfile};
//!
//! # let path = "tests/data/seqs/globins45.fa";
//! let seqs = seqfile::read_fasta(path, Alphabet::Amino)?;
//! assert_eq!(seqs.len(), 45);
//! assert_eq!(seqs[0].name, "MYG_ESCGI");
//! // residues are digital codes: V L S D A ... in the amino alphabet's order
//! assert_eq!(&seqs[0].dsq[..3], &[17, 9, 15]);
//! assert_eq!(Alphabet::Amino.symbols()[seqs[0].dsq[0] as usize], b'V');
//! # Ok::<(), mmhm::Error>(())
//! ```

use std::io::Read;

use crate::alphabet::Alphabet;
use crate::error::{Error, Result};

/// One FASTA record: its name, description and digital residues.
#[derive(Clone, Debug, Default)]
pub struct Seq {
    /// The name: the first word after `>`.
    pub name: String,
    /// The description: the rest of the header line after the name and its following spaces
    /// and tabs, kept verbatim (trailing spaces too); empty if there is none.
    pub desc: String,
    /// Digital residues, unpadded: residue i (1-based) is `dsq[i-1]`.
    pub dsq: Vec<u8>,
}

fn io_err(path: &str, e: std::io::Error) -> Error {
    Error::Io(std::io::Error::new(e.kind(), format!("{path}: {e}")))
}

/// Opens a sequence file (`-` for stdin) as its decompressed text. gzip, BGZF and zstd are
/// recognised from the first bytes and decoded on up to `threads` threads (at least one);
/// anything else is read as it is. bzip2 and xz are refused with a message.
///
/// # Errors
///
/// [`Error::Io`] (with the path in the message) if the file can't be opened or its first
/// bytes can't be read; [`Error::Input`] for a compression format that isn't supported.
///
/// # Examples
///
/// ```
/// use std::io::Read;
///
/// # let path = "tests/data/seqs/7LESS_DROME.fa";
/// let mut text = String::new();
/// mmhm::seqfile::open_input(path, 1)?.read_to_string(&mut text)?;
/// assert!(text.starts_with(">7LESS_DROME"));
/// assert!(mmhm::seqfile::open_input("no/such/file.fa", 1).is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn open_input(path: &str, threads: usize) -> Result<Box<dyn Read + Send>> {
    if path != "-" {
        // the error a missing or unreadable file has always given
        std::fs::File::open(path).map_err(|e| io_err(path, e))?;
    }
    match mmft::io::input::open(path, threads.max(1)) {
        Ok((r, _)) => Ok(r),
        Err(e) => match e.root_cause().downcast_ref::<std::io::Error>() {
            Some(io) => Err(io_err(path, std::io::Error::new(io.kind(), io.to_string()))),
            None => Err(Error::Input(format!("{path}: {e:#}"))),
        },
    }
}

/// Threads to decompress input on for a search on `search_threads` threads: decoding outruns
/// any search by far, so a few are plenty.
pub fn decode_threads(search_threads: usize) -> usize {
    search_threads.clamp(1, 4)
}

/// Reads every record of a FASTA file (`-` for stdin), compressed or not, digitised with
/// `abc`. The whole file is held in memory while it is parsed; for large files use
/// [`FastaStream`].
///
/// # Errors
///
/// - [`Error::Io`] if the file can't be opened or read.
/// - [`Error::Input`] for a compression format that isn't supported, or text that isn't
///   FASTA as [`parse_fasta`] reads it (the message names the file and line).
///
/// # Examples
///
/// A gzip-compressed file reads as the plain one does:
///
/// ```
/// use std::io::Write;
/// use mmhm::{Alphabet, seqfile};
///
/// let dir = std::env::temp_dir().join(format!("mmhm-doc-read-fasta-{}", std::process::id()));
/// std::fs::create_dir_all(&dir)?;
/// let path = dir.join("two.fa.gz");
/// let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
/// gz.write_all(b">s1 first\nACGT\nNN\n>s2\nacgu\n")?;
/// std::fs::write(&path, gz.finish()?)?;
///
/// let seqs = seqfile::read_fasta(path.to_str().unwrap(), Alphabet::Dna)?;
/// assert_eq!(seqs.len(), 2);
/// assert_eq!((seqs[0].name.as_str(), seqs[0].desc.as_str()), ("s1", "first"));
/// assert_eq!(seqs[0].dsq, [0, 1, 2, 3, 15, 15]);
/// assert_eq!(seqs[1].dsq, [0, 1, 2, 3]); // U read as T
/// std::fs::remove_dir_all(&dir)?;
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn read_fasta(path: &str, abc: Alphabet) -> Result<Vec<Seq>> {
    read_fasta_threads(path, abc, 1)
}

/// [`read_fasta`], decompressing on up to `threads` threads.
///
/// # Errors
///
/// As [`read_fasta`].
pub fn read_fasta_threads(path: &str, abc: Alphabet, threads: usize) -> Result<Vec<Seq>> {
    read_fasta_from(open_input(path, threads)?, path, abc)
}

/// Reads every record from `r`, the text of the FASTA file `path` ([`open_input`]; the path
/// is for messages).
///
/// # Errors
///
/// [`Error::Io`] if reading `r` fails; [`Error::Input`] if the text isn't FASTA as
/// [`parse_fasta`] reads it, with `path` and the line in the message.
pub fn read_fasta_from(mut r: impl Read, path: &str, abc: Alphabet) -> Result<Vec<Seq>> {
    let mut text = Vec::new();
    r.read_to_end(&mut text).map_err(|e| io_err(path, e))?;
    parse_fasta(&text, abc).map_err(|m| Error::Input(format!("{path}: {m}")))
}

fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c)
}

/// Parses FASTA text. A record ends where a line starts with `>`. Whitespace before the first
/// record is skipped; a record may have no residues.
///
/// # Errors
///
/// A message `line N: ...` (N 1-based) for the first problem: text before the first `>`, a
/// header with no name, or a residue that is not in `abc` (such as a digit, or `-`).
///
/// # Examples
///
/// ```
/// use mmhm::{Alphabet, seqfile::parse_fasta};
///
/// let seqs = parse_fasta(b">a  first desc\nMKV\nLA\n>b\n", Alphabet::Amino).unwrap();
/// assert_eq!(seqs.len(), 2);
/// assert_eq!((seqs[0].name.as_str(), seqs[0].desc.as_str()), ("a", "first desc"));
/// assert_eq!((seqs[0].dsq.len(), seqs[1].dsq.len()), (5, 0));
/// let err = parse_fasta(b">x\nAC\nA1\n", Alphabet::Amino).unwrap_err();
/// assert_eq!(err, "line 3: illegal character '1' in sequence x");
/// ```
pub fn parse_fasta(text: &[u8], abc: Alphabet) -> std::result::Result<Vec<Seq>, String> {
    let mut out = Vec::new();
    let mut p = 0;
    let n = text.len();
    while p < n && is_space(text[p]) {
        p += 1;
    }
    let mut line = 1 + text[..p].iter().filter(|&&c| c == b'\n').count();
    while p < n {
        if text[p] != b'>' {
            let c = text[p] as char;
            return Err(format!(
                "line {line}: unexpected char {c:?}; expected FASTA to start with >"
            ));
        }
        p += 1;
        while p < n && matches!(text[p], b' ' | b'\t') {
            p += 1;
        }
        let s = p;
        while p < n && !is_space(text[p]) {
            p += 1;
        }
        if p == s {
            return Err(format!("line {line}: no FASTA name found"));
        }
        let name = String::from_utf8_lossy(&text[s..p]).into_owned();
        while p < n && matches!(text[p], b' ' | b'\t') {
            p += 1;
        }
        let s = p;
        while p < n && !matches!(text[p], b'\n' | b'\r' | 1) {
            p += 1;
        }
        let desc = String::from_utf8_lossy(&text[s..p]).into_owned();
        while p < n && !matches!(text[p], b'\n' | b'\r') {
            p += 1;
        }
        while p < n && matches!(text[p], b'\n' | b'\r') {
            if text[p] == b'\n' {
                line += 1;
            }
            p += 1;
        }
        // body: up to a '>' that starts a line
        let s = p;
        let mut e = p;
        loop {
            match memchr::memchr(b'>', &text[e..]) {
                None => {
                    e = n;
                    break;
                }
                Some(o) => {
                    let at = e + o;
                    if at == s || text[at - 1] == b'\n' || text[at - 1] == b'\r' {
                        e = at;
                        break;
                    }
                    e = at + 1;
                }
            }
        }
        let mut dsq = Vec::new();
        if let Err((i, c)) = abc.digitize_fasta(&text[s..e], &mut dsq) {
            let l = line + text[s..s + i].iter().filter(|&&c| c == b'\n').count();
            return Err(format!(
                "line {l}: illegal character {:?} in sequence {name}",
                c as char
            ));
        }
        line += text[s..e].iter().filter(|&&c| c == b'\n').count();
        out.push(Seq { name, desc, dsq });
        p = e;
    }
    Ok(out)
}

/// What [`FastaStream::next`] read.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Event {
    /// A record starts: the residues that follow are its.
    Seq {
        /// The record's name, as [`Seq::name`].
        name: String,
        /// The record's description, as [`Seq::desc`].
        desc: String,
    },
    /// Residues of the current record were appended; `last`: the record ended.
    Residues {
        /// True if the record ended with these residues (none may have been appended).
        last: bool,
    },
    /// No more records.
    Eof,
}

/// Bytes of text read at a time.
const STREAM_BUF: usize = 1 << 23;

/// A FASTA file read a piece at a time, parsed as [`parse_fasta`] parses it (same records,
/// residues and errors), so that a genome needn't be held in memory.
///
/// Call [`next`](Self::next) until [`Event::Eof`]: each record gives an [`Event::Seq`], then
/// [`Event::Residues`] until one has `last` set.
///
/// # Examples
///
/// ```
/// use mmhm::{Alphabet, seqfile::{Event, FastaStream}};
///
/// let text = b">chr1 a test\nACGT\nACGT\n>chr2\nNNNN\n";
/// let mut s = FastaStream::new(Box::new(&text[..]), "test.fa", Alphabet::Dna);
/// let mut records = Vec::new();
/// let mut dsq = Vec::new();
/// loop {
///     match s.next(&mut dsq, 1 << 20)? {
///         Event::Seq { name, .. } => records.push((name, 0)),
///         Event::Residues { .. } => {
///             records.last_mut().unwrap().1 += dsq.len();
///             dsq.clear();
///         }
///         Event::Eof => break,
///     }
/// }
/// assert_eq!(records, [("chr1".to_string(), 8), ("chr2".to_string(), 4)]);
/// # Ok::<(), mmhm::Error>(())
/// ```
pub struct FastaStream {
    r: Box<dyn Read + Send>,
    path: String,
    abc: Alphabet,
    buf: Vec<u8>,
    pos: usize,
    end: usize,
    eof: bool,
    /// Bytes of text before `buf[0]`.
    before: u64,
    /// Line number of `buf[pos]`.
    line: usize,
    /// Inside a record's sequence lines.
    in_body: bool,
    /// The byte before `buf[pos]` ended a line (or `pos` is the start of a body).
    at_line_start: bool,
    name: String,
    started: bool,
}

impl FastaStream {
    /// Opens a FASTA file (`-` for stdin), compressed or not ([`open_input`]).
    ///
    /// # Errors
    ///
    /// As [`open_input`]. Format errors come later, from [`next`](Self::next).
    pub fn open(path: &str, abc: Alphabet) -> Result<FastaStream> {
        FastaStream::open_threads(path, abc, 1)
    }

    /// [`FastaStream::open`], decompressing on up to `threads` threads.
    ///
    /// # Errors
    ///
    /// As [`open_input`].
    pub fn open_threads(path: &str, abc: Alphabet, threads: usize) -> Result<FastaStream> {
        Ok(FastaStream::new(open_input(path, threads)?, path, abc))
    }

    /// A stream over the text `r` (decompressed, as [`open_input`] gives it), digitised with
    /// `abc`; `path` is for messages. Reads 8 MiB of text at a time.
    pub fn new(r: Box<dyn Read + Send>, path: &str, abc: Alphabet) -> FastaStream {
        FastaStream::with_buffer(r, path, abc, STREAM_BUF)
    }

    /// [`FastaStream::new`] reading `bytes` of text at a time (the buffer grows only for a
    /// header line longer than that).
    pub fn with_buffer(
        r: Box<dyn Read + Send>,
        path: &str,
        abc: Alphabet,
        bytes: usize,
    ) -> FastaStream {
        FastaStream {
            r,
            path: path.to_string(),
            abc,
            buf: vec![0; bytes.max(1)],
            pos: 0,
            end: 0,
            eof: false,
            before: 0,
            line: 1,
            in_body: false,
            at_line_start: true,
            name: String::new(),
            started: false,
        }
    }

    /// Reads the rest of the file keeping nothing: the number of records and of residues,
    /// stopping at the errors [`parse_fasta`] gives (cmsearch's first pass over its target,
    /// `dbsize_and_seq_lengths()`). `progress` is called with [`FastaStream::text_read`] as it
    /// goes.
    ///
    /// # Errors
    ///
    /// As [`next`](Self::next).
    pub fn count(&mut self, mut progress: impl FnMut(u64)) -> Result<(u64, u64)> {
        const CHUNK: usize = 1 << 20;
        let mut buf = Vec::with_capacity(CHUNK);
        let (mut nseq, mut nres) = (0u64, 0u64);
        loop {
            buf.clear();
            match self.next(&mut buf, CHUNK)? {
                Event::Seq { .. } => nseq += 1,
                Event::Residues { .. } => nres += buf.len() as u64,
                Event::Eof => return Ok((nseq, nres)),
            }
            progress(self.text_read());
        }
    }

    fn err(&self, m: String) -> Error {
        Error::Input(format!("{}: {m}", self.path))
    }

    /// Moves the unread bytes to the front and reads more; false at the end of the input.
    fn refill(&mut self) -> Result<bool> {
        if self.eof {
            return Ok(false);
        }
        if self.pos > 0 {
            self.buf.copy_within(self.pos..self.end, 0);
            self.end -= self.pos;
            self.before += self.pos as u64;
            self.pos = 0;
        }
        if self.end == self.buf.len() {
            let n = self.buf.len() * 2;
            self.buf.resize(n, 0);
        }
        loop {
            match self.r.read(&mut self.buf[self.end..]) {
                Ok(0) => {
                    self.eof = true;
                    return Ok(false);
                }
                Ok(n) => {
                    self.end += n;
                    return Ok(true);
                }
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(self.err(e.to_string())),
            }
        }
    }

    /// The byte at `pos + i`, reading more if need be (`None` at the end of the input).
    fn peek(&mut self, i: usize) -> Result<Option<u8>> {
        while self.pos + i >= self.end {
            if !self.refill()? {
                return Ok(None);
            }
        }
        Ok(Some(self.buf[self.pos + i]))
    }

    /// Bytes of text parsed so far (of the decompressed text, for a compressed file): how far
    /// through the file the events returned so far reach, for a progress line. The file is
    /// read ahead of this, a buffer at a time.
    pub fn text_read(&self) -> u64 {
        self.before + self.pos as u64
    }

    /// The next event. Residues are appended to `out`, from at most `max_text` bytes of text
    /// (at least 1).
    ///
    /// # Errors
    ///
    /// [`Error::Input`] with the path and line in the message: reading failed, or the text is
    /// not FASTA as [`parse_fasta`] reads it (text before the first `>`, a header with no name,
    /// a residue not in the alphabet).
    pub fn next(&mut self, out: &mut Vec<u8>, max_text: usize) -> Result<Event> {
        if self.in_body {
            return self.body(out, max_text.max(1));
        }
        // whitespace before the first record
        if !self.started {
            while let Some(c) = self.peek(0)? {
                if !is_space(c) {
                    break;
                }
                if c == b'\n' {
                    self.line += 1;
                }
                self.pos += 1;
            }
            self.started = true;
        }
        let Some(c) = self.peek(0)? else {
            return Ok(Event::Eof);
        };
        if c != b'>' {
            let (line, c) = (self.line, c as char);
            return Err(self.err(format!(
                "line {line}: unexpected char {c:?}; expected FASTA to start with >"
            )));
        }
        // the whole header line, and the newlines after it, in the buffer
        let mut i = 1;
        loop {
            match self.peek(i)? {
                Some(b'\n' | b'\r') | None => break,
                Some(_) => i += 1,
            }
        }
        while let Some(b'\n' | b'\r') = self.peek(i)? {
            i += 1;
        }
        let text = &self.buf[self.pos..self.pos + i];
        let n = text.len();
        let mut p = 1;
        while p < n && matches!(text[p], b' ' | b'\t') {
            p += 1;
        }
        let s = p;
        while p < n && !is_space(text[p]) {
            p += 1;
        }
        if p == s {
            let line = self.line;
            return Err(self.err(format!("line {line}: no FASTA name found")));
        }
        let name = String::from_utf8_lossy(&text[s..p]).into_owned();
        while p < n && matches!(text[p], b' ' | b'\t') {
            p += 1;
        }
        let s = p;
        while p < n && !matches!(text[p], b'\n' | b'\r' | 1) {
            p += 1;
        }
        let desc = String::from_utf8_lossy(&text[s..p]).into_owned();
        self.line += text.iter().filter(|&&c| c == b'\n').count();
        self.pos += n;
        self.in_body = true;
        self.at_line_start = true;
        self.name = name.clone();
        Ok(Event::Seq { name, desc })
    }

    /// Sequence lines up to a `>` that starts a line.
    fn body(&mut self, out: &mut Vec<u8>, max_text: usize) -> Result<Event> {
        if self.pos == self.end && !self.refill()? {
            self.in_body = false;
            return Ok(Event::Residues { last: true });
        }
        let avail = &self.buf[self.pos..self.end];
        let lim = avail.len().min(max_text);
        // the record's end: a '>' at the start of a line
        let mut e = 0;
        let mut found = None;
        while let Some(o) = memchr::memchr(b'>', &avail[e..lim]) {
            let at = e + o;
            let starts = if at == 0 {
                self.at_line_start
            } else {
                matches!(avail[at - 1], b'\n' | b'\r')
            };
            if starts {
                found = Some(at);
                break;
            }
            e = at + 1;
        }
        let take = found.unwrap_or(lim);
        let text = &avail[..take];
        if let Err((i, c)) = self.abc.digitize_fasta(text, out) {
            let l = self.line + text[..i].iter().filter(|&&c| c == b'\n').count();
            let name = self.name.clone();
            return Err(self.err(format!(
                "line {l}: illegal character {:?} in sequence {name}",
                c as char
            )));
        }
        self.line += text.iter().filter(|&&c| c == b'\n').count();
        if take > 0 {
            self.at_line_start = matches!(text[take - 1], b'\n' | b'\r');
        }
        self.pos += take;
        if found.is_some() {
            self.in_body = false;
            return Ok(Event::Residues { last: true });
        }
        if self.pos == self.end && !self.refill()? {
            self.in_body = false;
            return Ok(Event::Residues { last: true });
        }
        Ok(Event::Residues { last: false })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every record and error of `parse_fasta`, read through the stream in small pieces, and
    /// the stream's parse position ([`FastaStream::text_read`]) as it goes.
    #[test]
    fn stream_matches_parse_fasta() {
        struct Trickle(Vec<u8>, usize, usize);
        impl Read for Trickle {
            fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
                let n = self.2.min(buf.len()).min(self.0.len() - self.1);
                buf[..n].copy_from_slice(&self.0[self.1..self.1 + n]);
                self.1 += n;
                Ok(n)
            }
        }
        let texts: Vec<&[u8]> = vec![
            b"\n>a  first desc  \r\nAC\nDE\n> b\tx\x01junk\nWW\n>c\n",
            b"\n\n  >x y\n\nACGT>A\nAC\n>z\n>w desc\nA C\nG\n",
            b">only\nACDEFGHIKLMNPQRSTVWY\nacdef",
            b">s1\nAAAA\n\n\n>s2 d\n\nCC\n\n>s3",
            b"",
            b"   \n\n",
            b"AC\n",
            b">x\nA1\n",
            b">x\nAC\nAC\nA*C\n>y\nWB\n",
            b"> \nAC\n",
            b">x\nAC\n>\nAC\n",
            b">x\nACGT\nAC>GT\n",
        ];
        for t in &texts {
            let want = parse_fasta(t, Alphabet::Amino);
            for step in [1, 2, 3, 7, 1000] {
                for max_text in [1, 2, 5, 1 << 20] {
                    let mut s = FastaStream::new(
                        Box::new(Trickle(t.to_vec(), 0, step)),
                        "x",
                        Alphabet::Amino,
                    );
                    s.buf = vec![0; 4];
                    let mut got = Vec::new();
                    // the parse position: never back, within the text, at its end at Eof
                    let mut at = 0;
                    let r = loop {
                        let mut dsq = Vec::new();
                        let ev = s.next(&mut dsq, max_text);
                        let pos = s.text_read();
                        assert!(
                            at <= pos && pos <= t.len() as u64,
                            "{t:?} step {step}: {pos} after {at}"
                        );
                        at = pos;
                        match ev {
                            Ok(Event::Eof) => {
                                assert_eq!(pos, t.len() as u64, "{t:?} step {step}");
                                break Ok(got);
                            }
                            Ok(Event::Seq { name, desc }) => got.push(Seq {
                                name,
                                desc,
                                dsq: Vec::new(),
                            }),
                            Ok(Event::Residues { .. }) => {
                                got.last_mut().unwrap().dsq.extend(dsq);
                            }
                            Err(e) => break Err(e.to_string()),
                        }
                    };
                    match (&want, r) {
                        (Ok(w), Ok(g)) => {
                            assert_eq!(w.len(), g.len(), "{t:?} step {step}");
                            for (a, b) in w.iter().zip(&g) {
                                assert_eq!(
                                    (&a.name, &a.desc, &a.dsq),
                                    (&b.name, &b.desc, &b.dsq),
                                    "{t:?} step {step} max {max_text}"
                                );
                            }
                        }
                        (Err(w), Err(g)) => assert_eq!(format!("x: {w}"), g, "{t:?} step {step}"),
                        (w, g) => panic!("{t:?} step {step}: {w:?} vs {g:?}"),
                    }
                }
            }
        }
    }

    #[test]
    fn easel_headers() {
        let t = b"\n>a  first desc  \r\nAC\nDE\n> b\tx\x01junk\nWW\n>c\n";
        let s = parse_fasta(t, Alphabet::Amino).unwrap();
        assert_eq!(s.len(), 3);
        assert_eq!(
            (s[0].name.as_str(), s[0].desc.as_str(), s[0].dsq.len()),
            ("a", "first desc  ", 4)
        );
        assert_eq!(
            (s[1].name.as_str(), s[1].desc.as_str(), s[1].dsq.len()),
            ("b", "x", 2)
        );
        assert_eq!(
            (s[2].name.as_str(), s[2].desc.as_str(), s[2].dsq.len()),
            ("c", "", 0)
        );
        assert!(parse_fasta(b"AC\n", Alphabet::Amino).is_err());
        assert!(parse_fasta(b">x\nA1\n", Alphabet::Amino).is_err());
    }
}
