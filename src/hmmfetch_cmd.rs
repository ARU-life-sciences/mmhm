//! `mmhm hmmfetch`: HMMER 3.4's hmmfetch, models out of a profile HMM file by name or accession,
//! written as hmmfetch writes them (read and saved again in HMMER3/f format), and `--index`,
//! which writes the same SSI index (`DB.ssi`) as `hmmfetch --index`, byte for byte, so either
//! tool can use the other's.
//!
//! Without an index the file is scanned: each model's NAME and ACC lines are looked at, and only
//! the models asked for are parsed. With `DB.ssi` (or a pressed database, `DB.h3m`, whose own
//! index HMMER would use) the models are found by key, in the key file's order; without, `-f`
//! gives them in the file's order, as HMMER does.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

use clap::Args;
use mmhm::HmmReader;
use mmhm::build::model::set_consensus;
use mmhm::build::write::hmm_ascii;
use mmhm::hmm::Format;
use mmio::log::{detail, step, warn};

use super::plural;

#[derive(Args)]
#[command(
    arg_required_else_help = true,
    before_help = concat!("# mmhm ", env!("CARGO_PKG_VERSION"), ", reimplementing HMMER 3.4 (Aug 2023)")
)]
pub struct HmmfetchArgs {
    /// Profile HMM file (`-` reads stdin; gzip, BGZF or zstd compressed too)
    pub hmmfile: String,
    /// Name or accession of the model to fetch (with -f: a file of them, one per line)
    #[arg(value_name = "KEY")]
    pub key: Vec<String>,
    /// The second argument is a file of names or accessions to fetch (first word of each line;
    /// lines starting with `#` are skipped)
    #[arg(short = 'f', conflicts_with = "index")]
    pub keyfile: bool,
    /// Write the models to FILE, not stdout
    #[arg(short = 'o', value_name = "FILE", conflicts_with_all = ["outkey", "index"])]
    pub output: Option<String>,
    /// Write the model to a file named after its key
    #[arg(short = 'O', conflicts_with_all = ["output", "keyfile", "index"])]
    pub outkey: bool,
    /// Index the HMM file, writing <hmmfile>.ssi (HMMER's SSI format)
    #[arg(long)]
    pub index: bool,
}

// ---- the SSI index (Easel's esl_ssi.c, version 3.0) ----

const SSI_MAGIC: u32 = 0xd3d3c9b3;

/// An open SSI index: what `esl_ssi_FindName` needs.
struct Ssi {
    f: File,
    plen: u32,
    slen: u32,
    precsize: u32,
    srecsize: u32,
    nprimary: u64,
    nsecondary: u64,
    poffset: u64,
    soffset: u64,
    offsz: u32,
}

fn be32(b: &[u8]) -> u32 {
    u32::from_be_bytes(b[..4].try_into().unwrap())
}
fn be64(b: &[u8]) -> u64 {
    u64::from_be_bytes(b[..8].try_into().unwrap())
}

impl Ssi {
    /// `esl_ssi_Open`; `None` when there is no index file.
    fn open(path: &str, hmmfile: &str) -> Result<Option<Ssi>, String> {
        let mut f = match File::open(path) {
            Ok(f) => f,
            Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(format!("failed to open SSI index {path}: {e}")),
        };
        let bad = || {
            format!(
                "a {hmmfile}.ssi file exists (an SSI index), but its SSI format is not recognized"
            )
        };
        let mut h = [0u8; 54];
        f.read_exact(&mut h[..12]).map_err(|_| bad())?;
        if be32(&h) != SSI_MAGIC {
            return Err(bad());
        }
        let offsz = be32(&h[8..]);
        if offsz != 4 && offsz != 8 {
            return Err(bad());
        }
        // nfiles (u16), nprimary, nsecondary (u64), flen, plen, slen, frecsize, precsize, srecsize
        // (u32), then foffset, poffset, soffset
        let rest = 2 + 16 + 24 + 3 * offsz as usize;
        let mut r = vec![0u8; rest];
        f.read_exact(&mut r).map_err(|_| bad())?;
        let nfiles = u16::from_be_bytes([r[0], r[1]]);
        if nfiles == 0 {
            return Err(bad());
        }
        let off = |i: usize| -> u64 {
            let p = 42 + i * offsz as usize;
            if offsz == 8 {
                be64(&r[p..])
            } else {
                be32(&r[p..]) as u64
            }
        };
        Ok(Some(Ssi {
            f,
            nprimary: be64(&r[2..]),
            nsecondary: be64(&r[10..]),
            plen: be32(&r[22..]),
            slen: be32(&r[26..]),
            precsize: be32(&r[34..]),
            srecsize: be32(&r[38..]),
            poffset: off(1),
            soffset: off(2),
            offsz,
        }))
    }

    /// `binary_search`: the record index of `key` among `n` records of `recsize` bytes at
    /// `base`, each starting with a NUL-padded key of `klen` bytes.
    fn search(
        &mut self,
        key: &[u8],
        klen: u32,
        base: u64,
        recsize: u32,
        n: u64,
    ) -> io::Result<Option<u64>> {
        if n == 0 {
            return Ok(None);
        }
        let mut name = vec![0u8; klen as usize];
        let (mut left, mut right) = (0u64, n - 1);
        loop {
            let mid = (left + right) / 2;
            self.f.seek(SeekFrom::Start(base + recsize as u64 * mid))?;
            self.f.read_exact(&mut name)?;
            let s = &name[..name.iter().position(|&c| c == 0).unwrap_or(name.len())];
            match s.cmp(key) {
                std::cmp::Ordering::Equal => return Ok(Some(mid)),
                _ if left >= right => return Ok(None),
                std::cmp::Ordering::Less => left = mid + 1,
                std::cmp::Ordering::Greater => {
                    if mid == 0 {
                        return Ok(None);
                    }
                    right = mid - 1;
                }
            }
        }
    }

    /// `esl_ssi_FindName`: the record offset of a primary key, or of the primary key a
    /// secondary key names.
    fn find(&mut self, key: &[u8]) -> io::Result<Option<u64>> {
        if let Some(i) = self.search(key, self.plen, self.poffset, self.precsize, self.nprimary)? {
            self.f.seek(SeekFrom::Start(
                self.poffset + self.precsize as u64 * i + self.plen as u64 + 2,
            ))?;
            let mut b = [0u8; 8];
            let n = self.offsz as usize;
            self.f.read_exact(&mut b[..n])?;
            return Ok(Some(if n == 8 { be64(&b) } else { be32(&b) as u64 }));
        }
        if self.nsecondary == 0 {
            return Ok(None);
        }
        match self.search(key, self.slen, self.soffset, self.srecsize, self.nsecondary)? {
            None => Ok(None),
            Some(i) => {
                self.f.seek(SeekFrom::Start(
                    self.soffset + self.srecsize as u64 * i + self.slen as u64,
                ))?;
                let mut p = vec![0u8; self.plen as usize];
                self.f.read_exact(&mut p)?;
                let p = &p[..p.iter().position(|&c| c == 0).unwrap_or(p.len())];
                match self.search(p, self.plen, self.poffset, self.precsize, self.nprimary)? {
                    None => Ok(None),
                    Some(j) => {
                        self.f.seek(SeekFrom::Start(
                            self.poffset + self.precsize as u64 * j + self.plen as u64 + 2,
                        ))?;
                        let mut b = [0u8; 8];
                        let n = self.offsz as usize;
                        self.f.read_exact(&mut b[..n])?;
                        Ok(Some(if n == 8 { be64(&b) } else { be32(&b) as u64 }))
                    }
                }
            }
        }
    }
}

/// A model's name, the offset of its record, and its accession.
type KeyRec = (Vec<u8>, u64, Option<Vec<u8>>);

/// `esl_newssi_Write` for one HMM file: the bytes of `<hmmfile>.ssi`. `keys` are (name, offset,
/// accession) per model. Errors name a repeated key.
fn ssi_bytes(hmmfile: &str, keys: &[KeyRec]) -> Result<Vec<u8>, String> {
    // the file record holds the file's tail, in a field as wide as the name given (+ NUL)
    let flen = hmmfile.len() + 1;
    let tail = hmmfile.rsplit('/').next().unwrap_or(hmmfile).as_bytes();
    let plen = keys.iter().map(|k| k.0.len() + 1).max().unwrap_or(0);
    let mut sec: Vec<(&[u8], &[u8])> = keys
        .iter()
        .filter_map(|(n, _, a)| a.as_deref().map(|a| (a, n.as_slice())))
        .collect();
    let slen = sec.iter().map(|(a, _)| a.len() + 1).max().unwrap_or(0);
    let mut prim: Vec<(&[u8], u64)> = keys.iter().map(|(n, o, _)| (n.as_slice(), *o)).collect();
    prim.sort_by(|a, b| a.0.cmp(b.0));
    sec.sort_by(|a, b| a.0.cmp(b.0));
    if let Some(w) = prim.windows(2).find(|w| w[0].0 == w[1].0) {
        return Err(format!(
            "primary keys not unique: '{}' occurs more than once",
            String::from_utf8_lossy(w[0].0)
        ));
    }
    if let Some(w) = sec.windows(2).find(|w| w[0].0 == w[1].0) {
        return Err(format!(
            "secondary keys not unique: '{}' occurs more than once",
            String::from_utf8_lossy(w[0].0)
        ));
    }
    let frecsize = (16 + flen) as u32;
    let precsize = (8 + 8 + 2 + 8 + plen) as u32;
    let srecsize = (slen + plen) as u32;
    let foffset: u64 = 9 * 4 + 2 * 8 + 2 + 3 * 8;
    let poffset = foffset + frecsize as u64;
    let soffset = poffset + precsize as u64 * prim.len() as u64;
    let mut o = Vec::with_capacity(soffset as usize + srecsize as usize * sec.len());
    o.extend_from_slice(&SSI_MAGIC.to_be_bytes());
    o.extend_from_slice(&0u32.to_be_bytes()); // header flags
    o.extend_from_slice(&8u32.to_be_bytes()); // sizeof(off_t)
    o.extend_from_slice(&1u16.to_be_bytes()); // nfiles
    o.extend_from_slice(&(prim.len() as u64).to_be_bytes());
    o.extend_from_slice(&(sec.len() as u64).to_be_bytes());
    for x in [
        flen as u32,
        plen as u32,
        slen as u32,
        frecsize,
        precsize,
        srecsize,
    ] {
        o.extend_from_slice(&x.to_be_bytes());
    }
    for x in [foffset, poffset, soffset] {
        o.extend_from_slice(&x.to_be_bytes());
    }
    // strncpy() pads with NULs
    let padded = |o: &mut Vec<u8>, s: &[u8], n: usize| {
        let s = &s[..s.len().min(n)];
        o.extend_from_slice(s);
        o.resize(o.len() + n - s.len(), 0);
    };
    padded(&mut o, tail, flen);
    for _ in 0..4 {
        // format, flags, bpl, rpl
        o.extend_from_slice(&0u32.to_be_bytes());
    }
    for (k, off) in &prim {
        padded(&mut o, k, plen);
        o.extend_from_slice(&0u16.to_be_bytes()); // file number
        o.extend_from_slice(&off.to_be_bytes()); // record offset
        o.extend_from_slice(&0u64.to_be_bytes()); // data offset
        o.extend_from_slice(&0i64.to_be_bytes()); // length
    }
    for (a, k) in &sec {
        padded(&mut o, a, slen);
        padded(&mut o, k, plen);
    }
    Ok(o)
}

// ---- scanning a model file ----

/// The most a scan reads at a time.
const SCAN_CHUNK: usize = 1 << 24;

fn is_ws(c: u8) -> bool {
    c == b' ' || c == b'\t' || c == b'\n' || c == b'\r'
}

/// The end of the model that starts at `from`: just after its `//` line (a line whose only
/// text is `//`), as HMMER's reader leaves the file there.
fn model_end(data: &[u8], from: usize, eof: bool) -> Option<usize> {
    let mut i = from;
    while let Some(off) = memchr::memmem::find(&data[i..], b"//") {
        let at = i + off;
        let line_start = memchr::memrchr(b'\n', &data[from..at]).map_or(from, |p| from + p + 1);
        if data[line_start..at]
            .iter()
            .all(|&c| c == b' ' || c == b'\t')
        {
            let after = at + 2;
            if after == data.len() {
                return eof.then_some(after);
            }
            if is_ws(data[after]) {
                return match memchr::memchr(b'\n', &data[after..]) {
                    Some(p) => Some(after + p + 1),
                    None => eof.then_some(data.len()),
                };
            }
        }
        i = at + 1;
    }
    None
}

/// What hmmfetch needs from a model's header lines.
struct Keys {
    name: Vec<u8>,
    acc: Option<Vec<u8>>,
    alph: Vec<u8>,
}

impl Keys {
    fn matches(&self, key: &[u8]) -> bool {
        self.name == key || self.acc.as_deref() == Some(key)
    }
}

/// The models HMMER reads in one pass must share an alphabet (its reader keeps the first's).
#[derive(Default)]
struct OneAlphabet(Option<Vec<u8>>);

impl OneAlphabet {
    fn check(&mut self, k: &Keys, fname: &str) -> Result<(), String> {
        match &self.0 {
            None => self.0 = Some(k.alph.clone()),
            Some(a) if !a.eq_ignore_ascii_case(&k.alph) => {
                return Err(format!("HMM file {fname} contains different alphabets"));
            }
            _ => {}
        }
        Ok(())
    }
}

/// A model's NAME, ACC and ALPH, from its header lines.
fn keys_of(rec: &[u8]) -> Result<Keys, String> {
    let mut name = None;
    let mut acc = None;
    let mut alph = Vec::new();
    let mut first = true;
    for line in rec.split(|&c| c == b'\n') {
        let mut t = line
            .split(|&c| c == b' ' || c == b'\t' || c == b'\r')
            .filter(|t| !t.is_empty());
        let Some(tag) = t.next() else { continue };
        if first {
            if tag.starts_with(b"HMMER2") {
                return Err(
                    "HMMER2 model files are not supported by mmhm; convert with `hmmconvert`"
                        .into(),
                );
            }
            if !tag.starts_with(b"HMMER3/") {
                return Err("bad file format: no HMMER3 tag at the start of a model".into());
            }
            first = false;
            continue;
        }
        match tag {
            b"NAME" => name = t.next().map(|x| x.to_vec()),
            b"ACC" => acc = t.next().map(|x| x.to_vec()),
            b"ALPH" => alph = t.next().unwrap_or_default().to_vec(),
            b"HMM" => break,
            _ => {}
        }
    }
    match name {
        Some(name) => Ok(Keys { name, acc, alph }),
        None => Err("a model has no NAME".into()),
    }
}

/// Calls `f(offset, record)` for each model of the stream in order, until it returns false. Reads
/// `first` bytes at a time to begin with, doubling up to 16 MB (a fetch at an indexed offset
/// usually needs one model, not 16 MB).
fn scan(
    r: &mut dyn Read,
    fname: &str,
    first: usize,
    mut f: impl FnMut(u64, &[u8]) -> Result<bool, String>,
) -> Result<(), String> {
    let mut buf: Vec<u8> = Vec::new();
    let (mut pos, mut base) = (0usize, 0u64);
    let mut eof = false;
    let mut chunk = vec![0u8; first.min(SCAN_CHUNK)];
    loop {
        while let Some(e) = model_end(&buf, pos, eof) {
            if !f(base + pos as u64, &buf[pos..e])? {
                return Ok(());
            }
            pos = e;
        }
        if eof {
            // HMMER's reader takes a model cut short by the end of the file as the end of the
            // file; anything else there is a format error
            let rest = &buf[pos..];
            let tag = rest.split(|&c| is_ws(c)).find(|t| !t.is_empty());
            return match tag {
                Some(t) if !t.starts_with(b"HMMER3/") => {
                    Err(format!("bad file format in HMM file {fname}"))
                }
                _ => Ok(()),
            };
        }
        // keep the unread tail, then read more
        buf.drain(..pos);
        base += pos as u64;
        pos = 0;
        let n = loop {
            match r.read(&mut chunk) {
                Ok(n) => break n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => {
                    return Err(format!(
                        "read failed, HMM file {fname} may be truncated? ({e})"
                    ));
                }
            }
        };
        eof = n == 0;
        buf.extend_from_slice(&chunk[..n]);
        if chunk.len() < SCAN_CHUNK {
            chunk.resize((2 * chunk.len()).min(SCAN_CHUNK), 0);
        }
    }
}

/// One model's text, read and saved again as `p7_hmmfile_WriteASCII` does (HMMER3/f; the
/// consensus line computed for files older than 3/e).
fn resave(rec: &[u8], fname: &str) -> Result<String, String> {
    let mut r = HmmReader::new(rec);
    let mut hmm = r
        .read()
        .map_err(|e| format!("bad file format in HMM file {fname}: {e}"))?
        .ok_or_else(|| format!("bad file format in HMM file {fname}: no model"))?;
    if hmm.format < Format::V3e {
        set_consensus(&mut hmm);
    }
    hmm_ascii(&hmm)
}

/// Where models are looked up by key.
enum Index {
    /// `<hmmfile>.ssi`
    Ssi(Ssi),
    /// A pressed database: HMMER reads `.h3m` and looks keys up in `.h3i`; here the text is
    /// scanned once for the same lookups.
    Pressed(HashMap<Vec<u8>, u64>, HashMap<Vec<u8>, Vec<u8>>),
}

impl Index {
    fn find(&mut self, key: &[u8]) -> Result<Option<u64>, String> {
        match self {
            Index::Ssi(s) => s
                .find(key)
                .map_err(|e| format!("failed to read the SSI index: {e}")),
            Index::Pressed(names, accs) => Ok(names
                .get(key)
                .copied()
                .or_else(|| accs.get(key).and_then(|n| names.get(n).copied()))),
        }
    }
}

/// The model that matches `key`, reading from `offset` on (`onefetch` after
/// `p7_hmmfile_PositionByKey`).
fn fetch_at(path: &str, fname: &str, offset: u64, key: &[u8]) -> Result<Option<String>, String> {
    let mut f = File::open(path).map_err(|e| format!("failed to open {path}: {e}"))?;
    f.seek(SeekFrom::Start(offset))
        .map_err(|e| format!("fseek failed: {e}"))?;
    first_match(&mut f, fname, key, 1 << 16)
}

/// The first model of the stream that `key` names, read and saved again (`onefetch`).
fn first_match(
    r: &mut dyn Read,
    fname: &str,
    key: &[u8],
    first: usize,
) -> Result<Option<String>, String> {
    let mut got = None;
    let mut abc = OneAlphabet::default();
    scan(r, fname, first, |_, rec| {
        let k = keys_of(rec).map_err(|e| format!("bad file format in HMM file {fname}: {e}"))?;
        abc.check(&k, fname)?;
        if k.matches(key) {
            got = Some(resave(rec, fname)?);
            return Ok(false);
        }
        Ok(true)
    })?;
    Ok(got)
}

fn create(path: &str) -> Result<Box<dyn Write>, String> {
    Ok(Box::new(BufWriter::new(File::create(path).map_err(
        |_| format!("Failed to open output file {path}"),
    )?)))
}

/// The keys of a key file (`esl_fileparser`: the first token of each line; a line whose first
/// token starts with `#` is a comment), and the error for a repeated key, which ends the list.
fn read_keys(keyfile: &str) -> Result<(Vec<Vec<u8>>, Option<String>), String> {
    let mut text = Vec::new();
    let ok = if keyfile == "-" {
        io::stdin().read_to_end(&mut text).is_ok()
    } else {
        File::open(keyfile)
            .and_then(|mut f| f.read_to_end(&mut text))
            .is_ok()
    };
    if !ok {
        return Err(format!("Failed to open key file {keyfile}"));
    }
    let mut keys = Vec::new();
    let mut seen = HashSet::new();
    for line in text.split(|&c| c == b'\n') {
        let line = &line[line
            .iter()
            .position(|c| !c.is_ascii_whitespace() && *c != 0x0b)
            .unwrap_or(line.len())..];
        if line.is_empty() || line[0] == b'#' {
            continue;
        }
        let tok = &line[..line
            .iter()
            .position(|&c| matches!(c, b' ' | b'\t' | b'\r'))
            .unwrap_or(line.len())];
        if !seen.insert(tok.to_vec()) {
            let e = format!(
                "HMM key {} occurs more than once in file {keyfile}",
                String::from_utf8_lossy(tok)
            );
            return Ok((keys, Some(e)));
        }
        keys.push(tok.to_vec());
    }
    Ok((keys, None))
}

pub fn hmmfetch(a: &HmmfetchArgs) -> Result<(), String> {
    let nargs = 1 + a.key.len();
    if a.index {
        if nargs != 1 {
            return Err("Incorrect number of command line arguments.".into());
        }
        if a.hmmfile == "-" {
            return Err("Can't use - with --index, can't index <stdin>.".into());
        }
    } else {
        if nargs != 2 {
            return Err("Incorrect number of command line arguments.".into());
        }
        if a.keyfile && a.hmmfile == "-" && a.key[0] == "-" {
            return Err("Either <hmmfile> or <keyfile> can be - but not both.".into());
        }
    }
    let path = a.hmmfile.as_str();
    let stdin = path == "-";
    let compressed = !stdin && {
        use mmft::io::input::{Compression, file_compression};
        matches!(file_compression(path), Ok(c) if c != Compression::Plain)
    };
    if !stdin && !Path::new(path).exists() {
        return Err(format!(
            "File existence/permissions problem in trying to open HMM file {path}.\nHMM file {path} not found (nor an .h3m binary of it)"
        ));
    }
    let pressed = !stdin && !compressed && Path::new(&format!("{path}.h3m")).exists();
    // the name HMMER gives the file in its messages
    let fname = if stdin {
        "[STDIN]".to_string()
    } else if pressed {
        format!("{path}.h3m")
    } else {
        path.to_string()
    };
    let open = || -> Result<Box<dyn Read + Send>, String> {
        mmhm::seqfile::open_input(path, 4).map_err(|e| e.to_string())
    };

    if a.index {
        return index(path, compressed, pressed, &open);
    }

    let mut index: Option<Index> = None;
    if pressed {
        step!("{fname} exists (a pressed database): looking models up by key, as HMMER does");
        let (mut names, mut accs) = (HashMap::new(), HashMap::new());
        scan(&mut *open()?, &fname, SCAN_CHUNK, |off, rec| {
            let k =
                keys_of(rec).map_err(|e| format!("bad file format in HMM file {fname}: {e}"))?;
            if let Some(acc) = k.acc {
                accs.insert(acc, k.name.clone());
            }
            names.entry(k.name).or_insert(off);
            Ok(true)
        })?;
        index = Some(Index::Pressed(names, accs));
    } else if !stdin && !compressed {
        index = Ssi::open(&format!("{path}.ssi"), path)?.map(Index::Ssi);
        if index.is_some() {
            step!("looking models up in the SSI index {path}.ssi");
        }
    }

    let key = a.key[0].as_str();
    let to_file = a.output.is_some() || a.outkey;
    let mut out: Box<dyn Write> = match (&a.output, a.outkey) {
        (_, true) => create(key)?,
        (Some(o), _) => create(o)?,
        _ => Box::new(BufWriter::new(io::stdout())),
    };
    let werr = |e: io::Error| format!("write failed: {e}");

    if a.keyfile {
        let (keys, dup) = read_keys(key)?;
        let mut n = 0usize;
        match &mut index {
            // each key in turn, in the key file's order, as the key file is read
            Some(ix) => {
                for k in &keys {
                    let ks = String::from_utf8_lossy(k);
                    let off = ix.find(k)?.ok_or_else(|| {
                        format!("HMM {ks} not found in SSI index for file {fname}")
                    })?;
                    let text = fetch_at(path, &fname, off, k)?
                        .ok_or_else(|| format!("HMM {ks} not found in file {fname}"))?;
                    out.write_all(text.as_bytes()).map_err(werr)?;
                    n += 1;
                }
                if let Some(e) = dup {
                    return Err(e);
                }
            }
            // the whole key file first, then one pass through the models, in the file's order
            None => {
                if let Some(e) = dup {
                    return Err(e);
                }
                let set: HashSet<&[u8]> = keys.iter().map(|k| k.as_slice()).collect();
                let mut err = None;
                let mut abc = OneAlphabet::default();
                scan(&mut *open()?, &fname, SCAN_CHUNK, |_, rec| {
                    let k = keys_of(rec)
                        .map_err(|e| format!("bad file format in HMM file {fname}: {e}"))?;
                    abc.check(&k, &fname)?;
                    if set.contains(k.name.as_slice())
                        || k.acc.as_deref().is_some_and(|x| set.contains(x))
                    {
                        let text = resave(rec, &fname)?;
                        if let Err(e) = out.write_all(text.as_bytes()) {
                            err = Some(werr(e));
                            return Ok(false);
                        }
                        n += 1;
                    }
                    Ok(true)
                })?;
                if let Some(e) = err {
                    return Err(e);
                }
            }
        }
        out.flush().map_err(werr)?;
        if to_file {
            print!("\nRetrieved {n} HMMs.\n");
        }
        detail!(
            "{} fetched for {} asked for",
            plural(n, "model"),
            plural(keys.len(), "key")
        );
    } else {
        let k = key.as_bytes();
        let text = match &mut index {
            Some(ix) => {
                let off = ix
                    .find(k)?
                    .ok_or_else(|| format!("HMM {key} not found in SSI index for file {fname}"))?;
                fetch_at(path, &fname, off, k)?
            }
            None => first_match(&mut *open()?, &fname, k, SCAN_CHUNK)?,
        };
        let text = text.ok_or_else(|| format!("HMM {key} not found in file {fname}"))?;
        out.write_all(text.as_bytes()).map_err(werr)?;
        out.flush().map_err(werr)?;
        if to_file {
            print!("\n\nRetrieved HMM {key}.\n");
        }
    }
    io::stdout().flush().map_err(werr)?;
    Ok(())
}

/// `create_ssi_index`: writes `<hmmfile>.ssi`.
fn index(
    path: &str,
    compressed: bool,
    pressed: bool,
    open: &dyn Fn() -> Result<Box<dyn Read + Send>, String>,
) -> Result<(), String> {
    if compressed {
        return Err(format!(
            "{path} is compressed: an SSI index needs the file's own byte offsets"
        ));
    }
    if pressed {
        return Err(format!(
            "{path}.h3m exists (a pressed database): HMMER would index the binary file, which mmhm does not read"
        ));
    }
    let ssifile = format!("{path}.ssi");
    for f in [
        ssifile.clone(),
        format!("{ssifile}.1"),
        format!("{ssifile}.2"),
    ] {
        if Path::new(&f).exists() {
            return Err(format!(
                "SSI index {ssifile} already exists; delete or rename it"
            ));
        }
    }
    let mut stdout = io::stdout();
    let werr = |e: io::Error| format!("write failed: {e}");
    write!(stdout, "Working...    ").map_err(werr)?;
    stdout.flush().map_err(werr)?;
    let mut keys = Vec::new();
    let mut abc = OneAlphabet::default();
    scan(&mut *open()?, path, SCAN_CHUNK, |off, rec| {
        let k = keys_of(rec).map_err(|e| format!("bad file format in HMM file {path}: {e}"))?;
        abc.check(&k, path)?;
        keys.push((k.name, off, k.acc));
        Ok(true)
    })?;
    let fail = |e: String| {
        warn!("{e}");
        format!("Failed to write keys to ssi file {ssifile}")
    };
    let bytes = ssi_bytes(path, &keys).map_err(fail)?;
    std::fs::write(&ssifile, &bytes).map_err(|e| fail(e.to_string()))?;
    let nsec = keys.iter().filter(|k| k.2.is_some()).count();
    writeln!(stdout, "done.").map_err(werr)?;
    if nsec > 0 {
        writeln!(
            stdout,
            "Indexed {} HMMs ({} names and {} accessions).",
            keys.len(),
            keys.len(),
            nsec
        )
        .map_err(werr)?;
    } else {
        writeln!(
            stdout,
            "Indexed {} HMMs ({} names).",
            keys.len(),
            keys.len()
        )
        .map_err(werr)?;
    }
    writeln!(stdout, "SSI index written to file {ssifile}").map_err(werr)?;
    stdout.flush().map_err(werr)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn model_ends_after_slash_line() {
        let d = b"HMMER3/f\nNAME a\n//\n\nHMMER3/f\nNAME b\n//\n";
        let e = model_end(d, 0, true).unwrap();
        assert_eq!(&d[..e], b"HMMER3/f\nNAME a\n//\n");
        assert_eq!(model_end(d, e, true), Some(d.len()));
        assert_eq!(keys_of(&d[e..]).unwrap().name, b"b");
    }

    #[test]
    fn ssi_layout() {
        let keys = vec![
            (b"bb".to_vec(), 100u64, Some(b"PF2".to_vec())),
            (b"a".to_vec(), 0u64, None),
        ];
        let b = ssi_bytes("dir/x.hmm", &keys).unwrap();
        assert_eq!(be32(&b), SSI_MAGIC);
        // header 78, one file record of 16 + 10, two primary records of 26 + 3, one secondary
        assert_eq!(b.len(), 78 + 26 + 2 * 29 + (4 + 3));
        assert_eq!(&b[78..83], b"x.hmm");
        // primary keys sorted: a first
        assert_eq!(&b[104..107], b"a\0\0");
    }
}
