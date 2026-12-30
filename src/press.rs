//! The model cache: `mmhm hmmpress DB.hmm` writes the database's models to one binary file,
//! `DB.hmm.mmhm`, next to it, and the scans read that instead of the text while it is fresh.
//!
//! The file is a 72-byte header, one record per model in the database's order, and an index
//! of the records (so that threads read runs of them at once):
//!
//! ```text
//! header   magic "MMHMCACH", format version (u32), flags (u32), the source's size (u64),
//!          mtime (i64 s, u32 ns), alphabet (u8, 3 zero bytes), quick fingerprint (u64),
//!          models (u64), the index's offset (u64), then xxh3-64 of those 64 bytes
//! record   payload length (u64), xxh3-64 of the payload (u64), payload
//! payload  model length (u64), the model; with flag STRIPED, its striped profile after it
//! index    each record's offset (u64), then xxh3-64 of the offsets; the file ends there
//! ```
//!
//! Integers are little-endian, floats their IEEE bits little-endian, so a model read back is the
//! parsed one bit for bit. The striped profile (protein databases only) is hmmscan's:
//! `p7_ProfileConfig` local multihit at L = 100, then `p7_oprofile_Convert`, as
//! `scan_profile` makes it, without the float Forward parameters (`rfv`, `tfv`), which the
//! pipeline reads as vectors (`rf4`, `tf4`). It is length-independent: the length-dependent
//! parts are set again for each query. As with HMMER's pressed files, its values are those
//! computed where the database was pressed.
//!
//! A cache is fresh when its header is intact and names the source as it is now: size, mtime
//! and the quick fingerprint (xxh3-64 of the size as a little-endian u64, the first MiB and
//! the last MiB not already read, as mm-io's provenance line has it). Every record's checksum
//! is checked before it is used: a cache that is out of date, cut short or damaged anywhere
//! is never used, and the text is parsed instead.
//!
//! [`press`] writes a database's cache (`mmhm hmmpress`) and [`load_models`] reads a database's
//! models, from its cache when that is fresh. hmmscan's database reader,
//! [`crate::pipeline::scan::ScanDb::open`], reads the striped profiles from the cache too.
//! Unlike HMMER's `hmmpress`, which writes four files (`.h3m`, `.h3i`, `.h3f`, `.h3p`), this
//! writes one, which HMMER does not read.

use std::fs::File;
use std::io::{self, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::time::UNIX_EPOCH;

use rayon::prelude::*;
use xxhash_rust::xxh3::{Xxh3, xxh3_64};

use crate::alphabet::Alphabet;
use crate::bg::Bg;
use crate::dp::f4::F4;
use crate::error::{Error, Result};
use crate::hmm::{Cutoffs, EvParams, Format, Hmm};
use crate::hmmfile::HmmReader;
use crate::oprofile::OProfile;
use crate::profile::{Mode, Profile};

/// The first 8 bytes of every cache.
pub const MAGIC: [u8; 8] = *b"MMHMCACH";
/// The layout's version: a cache of any other is out of date.
pub const VERSION: u32 = 2;
const HEADER: usize = 72;
/// Flag: every record holds hmmscan's striped profile after the model.
const STRIPED: u32 = 1;
/// Models read and encoded at a time when pressing: a few per thread. (Each Pfam-A model held
/// whole, its text and its record take about 300 KB; 512 at a time made `hmmpress` peak at
/// 152 MB on one thread.)
fn press_batch() -> usize {
    (8 * rayon::current_num_threads()).clamp(32, 512)
}

/// The cache of database `db`: `db` with `.mmhm` added, next to it.
pub fn cache_path(db: &str) -> String {
    format!("{db}.mmhm")
}

/// The warning for a cache that can't be used (out of date, cut short or damaged).
pub fn stale_warning(db: &str) -> String {
    format!(
        "cache {} is out of date or unreadable; parsing {db}; rerun mmhm hmmpress -f",
        cache_path(db)
    )
}

/// hmmscan's striped profile of `hmm`: local multihit, configured at L = 100 (hmmpress uses
/// 400; every length-dependent value is set again for each query).
// public for dev/cache_cmp.rs (tests/press.rs), which checks cached profiles against it; not API
#[doc(hidden)]
pub fn scan_profile(hmm: &Hmm) -> OProfile {
    let bg = Bg::new(hmm.alphabet);
    let gm = Profile::config(hmm, &bg, 100, Mode::Local);
    OProfile::convert(&gm)
}

/// Where a database's models came from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LoadedFrom {
    /// Its cache, fresh.
    Cache,
    /// Its text: no cache, or the cache was not to be used.
    Text,
    /// Its text, because its cache is out of date or unreadable (see [`stale_warning`]).
    StaleCache,
}

/// The source's identity as a cache records it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Source {
    size: u64,
    mtime_s: i64,
    mtime_ns: u32,
    fingerprint: u64,
}

fn source_of(db: &str) -> io::Result<Source> {
    let mut f = File::open(db)?;
    let md = f.metadata()?;
    let size = md.len();
    let (mtime_s, mtime_ns) = match md.modified()?.duration_since(UNIX_EPOCH) {
        Ok(d) => (d.as_secs() as i64, d.subsec_nanos()),
        Err(e) => (
            -(e.duration().as_secs() as i64),
            e.duration().subsec_nanos(),
        ),
    };
    let fingerprint = quick_fingerprint(&mut f, size)?;
    Ok(Source {
        size,
        mtime_s,
        mtime_ns,
        fingerprint,
    })
}

/// mm-io's quick fingerprint: xxh3-64 of the size (u64, little-endian), the first MiB, and
/// the last MiB not already read.
fn quick_fingerprint<R: Read + Seek>(r: &mut R, size: u64) -> io::Result<u64> {
    const PART: u64 = 1 << 20;
    let mut h = Xxh3::new();
    h.update(&size.to_le_bytes());
    let mut buf = vec![0u8; size.min(PART) as usize];
    r.seek(SeekFrom::Start(0))?;
    r.read_exact(&mut buf)?;
    h.update(&buf);
    if size > PART {
        let start = (size - PART).max(PART);
        r.seek(SeekFrom::Start(start))?;
        buf.resize((size - start) as usize, 0);
        r.read_exact(&mut buf)?;
        h.update(&buf);
    }
    Ok(h.digest())
}

fn alphabet_code(a: Alphabet) -> u8 {
    match a {
        Alphabet::Amino => 0,
        Alphabet::Dna => 1,
        Alphabet::Rna => 2,
    }
}

fn alphabet_of(c: u8) -> Option<Alphabet> {
    Some(match c {
        0 => Alphabet::Amino,
        1 => Alphabet::Dna,
        2 => Alphabet::Rna,
        _ => return None,
    })
}

fn header_bytes(src: &Source, flags: u32, abc: Alphabet, nmodels: u64, index: u64) -> [u8; HEADER] {
    let mut h = [0u8; HEADER];
    h[0..8].copy_from_slice(&MAGIC);
    h[8..12].copy_from_slice(&VERSION.to_le_bytes());
    h[12..16].copy_from_slice(&flags.to_le_bytes());
    h[16..24].copy_from_slice(&src.size.to_le_bytes());
    h[24..32].copy_from_slice(&src.mtime_s.to_le_bytes());
    h[32..36].copy_from_slice(&src.mtime_ns.to_le_bytes());
    h[36] = alphabet_code(abc);
    h[40..48].copy_from_slice(&src.fingerprint.to_le_bytes());
    h[48..56].copy_from_slice(&nmodels.to_le_bytes());
    h[56..64].copy_from_slice(&index.to_le_bytes());
    let sum = xxh3_64(&h[..64]);
    h[64..72].copy_from_slice(&sum.to_le_bytes());
    h
}

fn le_u64(b: &[u8]) -> u64 {
    u64::from_le_bytes(b[..8].try_into().unwrap())
}

// ---- encoding ----

struct Enc(Vec<u8>);

impl Enc {
    fn u8(&mut self, v: u8) {
        self.0.push(v);
    }
    fn u32(&mut self, v: u32) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn u64(&mut self, v: u64) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn i16(&mut self, v: i16) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn f32(&mut self, v: f32) {
        self.u32(v.to_bits());
    }
    fn bytes(&mut self, v: &[u8]) {
        self.u64(v.len() as u64);
        self.0.extend_from_slice(v);
    }
    fn str(&mut self, v: &str) {
        self.bytes(v.as_bytes());
    }
    fn f32s(&mut self, v: &[f32]) {
        self.u64(v.len() as u64);
        for x in v {
            self.f32(*x);
        }
    }
    fn i16s(&mut self, v: &[i16]) {
        self.u64(v.len() as u64);
        for x in v {
            self.i16(*x);
        }
    }
    fn opt<T>(&mut self, v: &Option<T>, f: impl FnOnce(&mut Self, &T)) {
        match v {
            None => self.u8(0),
            Some(x) => {
                self.u8(1);
                f(self, x);
            }
        }
    }
}

fn format_code(f: Format) -> u8 {
    match f {
        Format::V3a => 0,
        Format::V3b => 1,
        Format::V3c => 2,
        Format::V3d => 3,
        Format::V3e => 4,
        Format::V3f => 5,
    }
}

fn mode_code(m: Mode) -> u8 {
    match m {
        Mode::Local => 0,
        Mode::Glocal => 1,
        Mode::UniLocal => 2,
        Mode::UniGlocal => 3,
    }
}

/// The model's fields, the small ones first and its probabilities last (so a reader that
/// doesn't want them can skip them).
fn enc_hmm(e: &mut Enc, h: &Hmm) {
    e.u8(format_code(h.format));
    e.str(&h.name);
    e.opt(&h.acc, |e, s| e.str(s));
    e.opt(&h.desc, |e, s| e.str(s));
    e.u8(alphabet_code(h.alphabet));
    e.u64(h.m as u64);
    e.opt(&h.compo, |e, v| e.f32s(v));
    e.opt(&h.evparams, |e, p| {
        for x in [
            p.msv_mu,
            p.msv_lambda,
            p.vit_mu,
            p.vit_lambda,
            p.fwd_tau,
            p.fwd_lambda,
        ] {
            e.f32(x);
        }
    });
    for c in [h.cutoffs.ga, h.cutoffs.tc, h.cutoffs.nc] {
        e.opt(&c, |e, &(a, b)| {
            e.f32(a);
            e.f32(b);
        });
    }
    e.opt(&h.max_length, |e, &v| e.u64(v as u64));
    e.opt(&h.nseq, |e, &v| e.u32(v));
    e.opt(&h.eff_nseq, |e, &v| e.f32(v));
    e.opt(&h.checksum, |e, &v| e.u32(v));
    e.opt(&h.ctime, |e, s| e.str(s));
    e.opt(&h.comlog, |e, s| e.str(s));
    for a in [&h.rf, &h.mm, &h.consensus, &h.cs] {
        e.opt(a, |e, v| e.bytes(v));
    }
    e.opt(&h.map, |e, v| {
        e.u64(v.len() as u64);
        for x in v {
            e.u32(*x);
        }
    });
    e.f32s(&h.mat);
    e.f32s(&h.ins);
    e.u64(h.t.len() as u64);
    for row in &h.t {
        for x in row {
            e.f32(*x);
        }
    }
}

fn enc_f4s(e: &mut Enc, v: &[F4]) {
    e.u64(v.len() as u64);
    for x in v {
        for y in x.to_array() {
            e.f32(y);
        }
    }
}

/// The striped profile's fields, all but `rfv` and `tfv`.
fn enc_om(e: &mut Enc, om: &OProfile) {
    e.u8(alphabet_code(om.abc));
    e.u64(om.m as u64);
    e.u8(mode_code(om.mode));
    e.u64(om.l as u64);
    e.f32(om.nj);
    e.opt(&om.max_length, |e, &v| e.u64(v as u64));
    e.bytes(&om.rbv);
    e.bytes(&om.sbv);
    for b in [om.tbm_b, om.tec_b, om.tjb_b] {
        e.u8(b);
    }
    e.f32(om.scale_b);
    e.u8(om.base_b);
    e.u8(om.bias_b);
    e.i16s(&om.rwv);
    e.i16s(&om.twv);
    for s in om.xw {
        for v in s {
            e.i16(v);
        }
    }
    e.f32(om.scale_w);
    e.i16(om.base_w);
    e.i16(om.ddbound_w);
    e.f32(om.ncj_roundoff);
    for s in om.xf {
        for v in s {
            e.f32(v);
        }
    }
    enc_f4s(e, &om.rf4);
    enc_f4s(e, &om.tf4);
}

/// One model's record: length, checksum, payload.
fn record(h: &Hmm, striped: bool) -> Vec<u8> {
    let mut m = Enc(Vec::new());
    enc_hmm(&mut m, h);
    let mut p = Enc(Vec::with_capacity(m.0.len() * 3 + 8));
    p.bytes(&m.0);
    if striped {
        enc_om(&mut p, &scan_profile(h));
    }
    let mut r = Vec::with_capacity(p.0.len() + 16);
    r.extend_from_slice(&(p.0.len() as u64).to_le_bytes());
    r.extend_from_slice(&xxh3_64(&p.0).to_le_bytes());
    r.extend_from_slice(&p.0);
    r
}

// ---- decoding ----

fn corrupt() -> Error {
    Error::Input("damaged cache record".into())
}

struct Dec<'a> {
    b: &'a [u8],
}

impl<'a> Dec<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        if n > self.b.len() {
            return Err(corrupt());
        }
        let (a, rest) = self.b.split_at(n);
        self.b = rest;
        Ok(a)
    }
    fn u8(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(le_u64(self.take(8)?))
    }
    fn usize(&mut self) -> Result<usize> {
        usize::try_from(self.u64()?).map_err(|_| corrupt())
    }
    fn i16(&mut self) -> Result<i16> {
        Ok(i16::from_le_bytes(self.take(2)?.try_into().unwrap()))
    }
    fn f32(&mut self) -> Result<f32> {
        Ok(f32::from_bits(self.u32()?))
    }
    /// A length prefix for items of `size` bytes, checked against what is left.
    fn len(&mut self, size: usize) -> Result<usize> {
        let n = self.usize()?;
        if n.checked_mul(size).is_none_or(|b| b > self.b.len()) {
            return Err(corrupt());
        }
        Ok(n)
    }
    fn bytes(&mut self) -> Result<Vec<u8>> {
        let n = self.len(1)?;
        Ok(self.take(n)?.to_vec())
    }
    /// [`bytes`](Self::bytes) into `v`, replacing what it held.
    fn bytes_into(&mut self, v: &mut Vec<u8>) -> Result<()> {
        let n = self.len(1)?;
        v.clear();
        v.extend_from_slice(self.take(n)?);
        Ok(())
    }
    fn skip_bytes(&mut self) -> Result<()> {
        let n = self.len(1)?;
        self.take(n).map(|_| ())
    }
    fn str(&mut self) -> Result<String> {
        String::from_utf8(self.bytes()?).map_err(|_| corrupt())
    }
    fn f32s(&mut self) -> Result<Vec<f32>> {
        let n = self.len(4)?;
        Ok(self
            .take(4 * n)?
            .as_chunks::<4>()
            .0
            .iter()
            .map(|c| f32::from_le_bytes(*c))
            .collect())
    }
    fn skip_f32s(&mut self) -> Result<()> {
        let n = self.len(4)?;
        self.take(4 * n).map(|_| ())
    }
    /// Little-endian `i16`s into `v`, replacing what it held.
    fn i16s_into(&mut self, v: &mut Vec<i16>) -> Result<()> {
        let n = self.len(2)?;
        v.clear();
        v.extend(
            self.take(2 * n)?
                .as_chunks::<2>()
                .0
                .iter()
                .map(|c| i16::from_le_bytes(*c)),
        );
        Ok(())
    }
    fn f4s(&mut self) -> Result<Vec<F4>> {
        let n = self.len(16)?;
        Ok(self
            .take(16 * n)?
            .as_chunks::<16>()
            .0
            .iter()
            .map(|c| {
                F4::from_array(std::array::from_fn(|i| {
                    f32::from_le_bytes(c[4 * i..4 * i + 4].try_into().unwrap())
                }))
            })
            .collect())
    }
    fn opt<T>(&mut self, f: impl FnOnce(&mut Self) -> Result<T>) -> Result<Option<T>> {
        match self.u8()? {
            0 => Ok(None),
            1 => f(self).map(Some),
            _ => Err(corrupt()),
        }
    }
    fn done(&self) -> Result<()> {
        if self.b.is_empty() {
            Ok(())
        } else {
            Err(corrupt())
        }
    }
}

/// A model; with `full` false its probabilities (`mat`, `ins`, `t`) and annotation (`ctime`,
/// `comlog`, `rf`, `mm`, `consensus`, `cs`, `map`) are left empty, as a scan reads neither.
fn dec_hmm(d: &mut Dec, full: bool) -> Result<Hmm> {
    let format = match d.u8()? {
        0 => Format::V3a,
        1 => Format::V3b,
        2 => Format::V3c,
        3 => Format::V3d,
        4 => Format::V3e,
        5 => Format::V3f,
        _ => return Err(corrupt()),
    };
    let name = d.str()?;
    let acc = d.opt(|d| d.str())?;
    let desc = d.opt(|d| d.str())?;
    let alphabet = alphabet_of(d.u8()?).ok_or_else(corrupt)?;
    let m = d.usize()?;
    let compo = d.opt(|d| d.f32s())?;
    let evparams = d.opt(|d| {
        Ok(EvParams {
            msv_mu: d.f32()?,
            msv_lambda: d.f32()?,
            vit_mu: d.f32()?,
            vit_lambda: d.f32()?,
            fwd_tau: d.f32()?,
            fwd_lambda: d.f32()?,
        })
    })?;
    let mut cut = [None; 3];
    for c in &mut cut {
        *c = d.opt(|d| Ok((d.f32()?, d.f32()?)))?;
    }
    let max_length = d.opt(|d| d.usize())?;
    let nseq = d.opt(|d| d.u32())?;
    let eff_nseq = d.opt(|d| d.f32())?;
    let checksum = d.opt(|d| d.u32())?;
    // the annotation, which a scan never reads (left out, the record already checked whole)
    let (ctime, comlog, rf, mm, consensus, cs, map);
    if full {
        ctime = d.opt(|d| d.str())?;
        comlog = d.opt(|d| d.str())?;
        rf = d.opt(|d| d.bytes())?;
        mm = d.opt(|d| d.bytes())?;
        consensus = d.opt(|d| d.bytes())?;
        cs = d.opt(|d| d.bytes())?;
        map = d.opt(|d| {
            let n = d.len(4)?;
            Ok(d.take(4 * n)?
                .as_chunks::<4>()
                .0
                .iter()
                .map(|c| u32::from_le_bytes(*c))
                .collect())
        })?;
    } else {
        for _ in 0..6 {
            d.opt(|d| d.skip_bytes())?;
        }
        d.opt(|d| {
            let n = d.len(4)?;
            d.take(4 * n).map(|_| ())
        })?;
        (ctime, comlog, rf, mm, consensus, cs, map) = (None, None, None, None, None, None, None);
    }
    let (mat, ins, t) = if full {
        let mat = d.f32s()?;
        let ins = d.f32s()?;
        let n = d.len(28)?;
        let t = d
            .take(28 * n)?
            .as_chunks::<28>()
            .0
            .iter()
            .map(|c| {
                std::array::from_fn(|i| f32::from_le_bytes(c[4 * i..4 * i + 4].try_into().unwrap()))
            })
            .collect();
        (mat, ins, t)
    } else {
        d.skip_f32s()?;
        d.skip_f32s()?;
        let n = d.len(28)?;
        d.take(28 * n)?;
        (Vec::new(), Vec::new(), Vec::new())
    };
    Ok(Hmm {
        format,
        name,
        acc,
        desc,
        alphabet,
        m,
        mat,
        ins,
        t,
        compo,
        evparams,
        cutoffs: Cutoffs {
            ga: cut[0],
            tc: cut[1],
            nc: cut[2],
        },
        max_length,
        nseq,
        eff_nseq,
        checksum,
        ctime,
        comlog,
        rf,
        mm,
        consensus,
        cs,
        map,
    })
}

/// Buffers reused from one model to the next while a scan loads a cache: the striped byte
/// and word scores, which are read only to build the filters' own vectors. [`decode`] moves
/// them into the profile it returns (leaving these empty); [`Scratch::reclaim`] takes them
/// back once the filters are built.
#[derive(Default)]
pub(crate) struct Scratch {
    rbv: Vec<u8>,
    sbv: Vec<u8>,
    rwv: Vec<i16>,
    twv: Vec<i16>,
}

impl Scratch {
    /// Takes `om`'s byte and word scores for the next model, leaving them empty.
    pub(crate) fn reclaim(&mut self, om: &mut OProfile) {
        self.rbv = std::mem::take(&mut om.rbv);
        self.sbv = std::mem::take(&mut om.sbv);
        self.rwv = std::mem::take(&mut om.rwv);
        self.twv = std::mem::take(&mut om.twv);
    }
}

fn dec_om(d: &mut Dec, s: &mut Scratch) -> Result<OProfile> {
    let abc = alphabet_of(d.u8()?).ok_or_else(corrupt)?;
    let m = d.usize()?;
    let mode = match d.u8()? {
        0 => Mode::Local,
        1 => Mode::Glocal,
        2 => Mode::UniLocal,
        3 => Mode::UniGlocal,
        _ => return Err(corrupt()),
    };
    let l = d.usize()?;
    let nj = d.f32()?;
    let max_length = d.opt(|d| d.usize())?;
    d.bytes_into(&mut s.rbv)?;
    d.bytes_into(&mut s.sbv)?;
    let (tbm_b, tec_b, tjb_b) = (d.u8()?, d.u8()?, d.u8()?);
    let scale_b = d.f32()?;
    let (base_b, bias_b) = (d.u8()?, d.u8()?);
    d.i16s_into(&mut s.rwv)?;
    d.i16s_into(&mut s.twv)?;
    let mut xw = [[0i16; 2]; 4];
    for s in &mut xw {
        for v in s {
            *v = d.i16()?;
        }
    }
    let scale_w = d.f32()?;
    let base_w = d.i16()?;
    let ddbound_w = d.i16()?;
    let ncj_roundoff = d.f32()?;
    let mut xf = [[0f32; 2]; 4];
    for s in &mut xf {
        for v in s {
            *v = d.f32()?;
        }
    }
    let rf4 = d.f4s()?;
    let tf4 = d.f4s()?;
    Ok(OProfile {
        abc,
        m,
        mode,
        l,
        nj,
        max_length,
        rbv: std::mem::take(&mut s.rbv),
        sbv: std::mem::take(&mut s.sbv),
        tbm_b,
        tec_b,
        tjb_b,
        scale_b,
        base_b,
        bias_b,
        rwv: std::mem::take(&mut s.rwv),
        twv: std::mem::take(&mut s.twv),
        xw,
        scale_w,
        base_w,
        ddbound_w,
        ncj_roundoff,
        rfv: Vec::new(),
        tfv: Vec::new(),
        xf,
        rf4,
        tf4,
        fb: Default::default(),
    })
}

/// A record's payload, checked against its checksum: the model (with `full` false, only what a
/// scan reads of it: see [`dec_hmm`]) and, if the cache has them and `striped` asks for it, the
/// striped profile, its byte and word scores in `s`'s buffers (moved into it).
pub(crate) fn decode(
    rec: &[u8],
    full: bool,
    striped: bool,
    s: &mut Scratch,
) -> Result<(Hmm, Option<OProfile>)> {
    if rec.len() < 16 || xxh3_64(&rec[16..]) != le_u64(&rec[8..16]) {
        return Err(corrupt());
    }
    let mut d = Dec { b: &rec[16..] };
    let n = d.len(1)?;
    let mut md = Dec { b: d.take(n)? };
    let hmm = dec_hmm(&mut md, full)?;
    md.done()?;
    let om = if striped {
        let om = dec_om(&mut d, s)?;
        d.done()?;
        if om.m != hmm.m || om.abc != hmm.alphabet {
            return Err(corrupt());
        }
        Some(om)
    } else {
        None
    };
    Ok((hmm, om))
}

// ---- reading a cache ----

/// An open, fresh cache: its records' offsets, checked.
pub(crate) struct CacheFile {
    f: File,
    /// Where each record starts, then where the last ends (the index's offset).
    offsets: Vec<u64>,
    pub(crate) alphabet: Alphabet,
    /// Whether the records hold hmmscan's striped profiles.
    pub(crate) striped: bool,
}

/// What [`CacheFile::open`] found.
pub(crate) enum Opened {
    /// No cache file.
    Missing,
    /// A cache that can't be used: out of date, or its header or index unreadable or damaged.
    Stale,
    Fresh(CacheFile),
}

/// `buf.len()` bytes of `f` from `off` (positioned reads: threads share the file).
fn read_at(f: &File, buf: &mut [u8], off: u64) -> io::Result<()> {
    #[cfg(unix)]
    {
        std::os::unix::fs::FileExt::read_exact_at(f, buf, off)
    }
    #[cfg(not(unix))]
    {
        let mut f = f;
        f.seek(SeekFrom::Start(off))?;
        f.read_exact(buf)
    }
}

impl CacheFile {
    /// The cache of `db`, if it is there, its header and index are intact, and it matches `db`
    /// as it is now.
    pub(crate) fn open(db: &str) -> Opened {
        let path = cache_path(db);
        let f = match File::open(&path) {
            Ok(f) => f,
            Err(e) if e.kind() == io::ErrorKind::NotFound => return Opened::Missing,
            Err(_) => return Opened::Stale,
        };
        match Self::check(f, db) {
            Some(c) => Opened::Fresh(c),
            None => Opened::Stale,
        }
    }

    fn check(f: File, db: &str) -> Option<CacheFile> {
        let len = f.metadata().ok()?.len();
        let mut h = [0u8; HEADER];
        read_at(&f, &mut h, 0).ok()?;
        if h[0..8] != MAGIC || le_u64(&h[64..]) != xxh3_64(&h[..64]) {
            return None;
        }
        let version = u32::from_le_bytes(h[8..12].try_into().unwrap());
        let flags = u32::from_le_bytes(h[12..16].try_into().unwrap());
        if version != VERSION || flags & !STRIPED != 0 {
            return None;
        }
        let alphabet = alphabet_of(h[36])?;
        let models = le_u64(&h[48..]);
        let index = le_u64(&h[56..]);
        let src = Source {
            size: le_u64(&h[16..]),
            mtime_s: i64::from_le_bytes(h[24..32].try_into().unwrap()),
            mtime_ns: u32::from_le_bytes(h[32..36].try_into().unwrap()),
            fingerprint: le_u64(&h[40..]),
        };
        // the index: each record's offset, then its checksum, ending the file
        let ilen = models.checked_mul(8)?;
        if models == 0 || index.checked_add(ilen)?.checked_add(8)? != len {
            return None;
        }
        let mut ix = vec![0u8; usize::try_from(ilen + 8).ok()?];
        read_at(&f, &mut ix, index).ok()?;
        let (ix, sum) = ix.split_at(ilen as usize);
        if xxh3_64(ix) != le_u64(sum) {
            return None;
        }
        let mut offsets: Vec<u64> = ix
            .as_chunks::<8>()
            .0
            .iter()
            .map(|b| u64::from_le_bytes(*b))
            .collect();
        offsets.push(index);
        if offsets[0] != HEADER as u64 || offsets.windows(2).any(|w| w[1] < w[0].saturating_add(16))
        {
            return None;
        }
        if source_of(db).ok()? != src {
            return None;
        }
        Some(CacheFile {
            f,
            offsets,
            alphabet,
            striped: flags & STRIPED != 0,
        })
    }

    /// The number of records (models).
    pub(crate) fn len(&self) -> usize {
        self.offsets.len() - 1
    }

    /// The bytes that records `a..b` take in the file.
    pub(crate) fn bytes(&self, a: usize, b: usize) -> u64 {
        self.offsets[b] - self.offsets[a]
    }
}

/// Models read and decoded by one task when loading a cache.
const READ_RUN: usize = 64;

/// Reads `db`'s cache whole with `decode(record)` on rayon's pool: each task reads a run of
/// consecutive records with one positioned read and decodes them; `None` if any of it can't
/// be used.
pub(crate) fn read_cache<T: Send>(
    c: CacheFile,
    decode: impl Fn(&[u8]) -> Result<T> + Sync,
) -> Option<Vec<T>> {
    read_cache_with(c, || (), |_, rec| decode(rec))
}

/// [`read_cache`] with `decode(state, record)`, each worker's `state` made by `init` and kept
/// from one record to the next (as is the buffer the runs are read into).
pub(crate) fn read_cache_with<S, T: Send>(
    c: CacheFile,
    init: impl Fn() -> S + Sync + Send,
    decode: impl Fn(&mut S, &[u8]) -> Result<T> + Sync + Send,
) -> Option<Vec<T>> {
    read_records_with(&c, 0..c.len(), READ_RUN, init, decode)
}

/// [`read_cache_with`] for records `range` of the cache only, `run` records to a task (hmmscan
/// reads a large database a batch at a time). Each record's length is checked here, and its
/// checksum by `decode` ([`decode`] does).
pub(crate) fn read_records_with<S, T: Send>(
    c: &CacheFile,
    range: std::ops::Range<usize>,
    run: usize,
    init: impl Fn() -> S + Sync + Send,
    decode: impl Fn(&mut S, &[u8]) -> Result<T> + Sync + Send,
) -> Option<Vec<T>> {
    let n = range.end;
    let run = run.max(1);
    let runs: Vec<usize> = range.step_by(run).collect();
    let got: Vec<Vec<T>> = runs
        .par_iter()
        .map_init(
            || (Vec::new(), init()),
            |(buf, st), &a| {
                let b = (a + run).min(n);
                let base = c.offsets[a];
                buf.clear();
                buf.resize((c.offsets[b] - base) as usize, 0u8);
                read_at(&c.f, buf, base).map_err(|_| corrupt())?;
                let mut out = Vec::with_capacity(b - a);
                for i in a..b {
                    let (s, e) = (c.offsets[i] - base, c.offsets[i + 1] - base);
                    let rec = &buf[s as usize..e as usize];
                    if le_u64(rec) != e - s - 16 {
                        return Err(corrupt());
                    }
                    out.push(decode(st, rec)?);
                }
                Ok(out)
            },
        )
        .collect::<Result<_>>()
        .ok()?;
    Some(got.into_iter().flatten().collect())
}

/// Every model of database `db`, from its cache when `use_cache` and the cache is fresh, else
/// parsed from the text.
///
/// The second value says where the models came from: [`LoadedFrom::StaleCache`] when there is
/// a cache that couldn't be used (tell the user, with [`stale_warning`]). The models are the
/// same either way, bit for bit.
///
/// # Errors
///
/// [`Error::Input`] when the text has to be read and can't be: a missing or unreadable file,
/// or a format error in it (the message starts with `db`). A stale or damaged cache is not an
/// error.
///
/// # Examples
///
/// ```
/// use mmhm::press::{self, LoadedFrom};
///
/// # let db = "tests/data/models/mixed_dna.hmm";
/// let (models, from) = press::load_models(db, false)?; // false: parse the text
/// assert_eq!(from, LoadedFrom::Text);
/// assert_eq!(models.len(), 5);
/// # Ok::<(), mmhm::Error>(())
/// ```
pub fn load_models(db: &str, use_cache: bool) -> Result<(Vec<Hmm>, LoadedFrom)> {
    let mut from = LoadedFrom::Text;
    if use_cache {
        match CacheFile::open(db) {
            Opened::Missing => {}
            Opened::Stale => from = LoadedFrom::StaleCache,
            Opened::Fresh(c) => match read_cache(c, |r| {
                decode(r, true, false, &mut Scratch::default()).map(|x| x.0)
            }) {
                Some(v) => return Ok((v, LoadedFrom::Cache)),
                None => from = LoadedFrom::StaleCache,
            },
        }
    }
    let models = HmmReader::open(db)
        .and_then(|mut r| r.read_all())
        .map_err(|e| Error::Input(format!("{db}: {e}")))?;
    Ok((models, from))
}

/// Everything in `db`'s cache, if it is fresh and intact: each model whole, and its striped
/// profile if the cache has them (`rfv` and `tfv` empty). For checks: the scans read only
/// what they need.
// public for dev/cache_cmp.rs (tests/press.rs, examples/cache_roundtrip.rs); not API
#[doc(hidden)]
pub fn load_cached(db: &str) -> Option<Vec<(Hmm, Option<OProfile>)>> {
    match CacheFile::open(db) {
        Opened::Fresh(c) => {
            let striped = c.striped;
            read_cache_with(c, Scratch::default, |s, r| decode(r, true, striped, s))
        }
        _ => None,
    }
}

// ---- pressing ----

/// What [`press`] wrote.
#[derive(Clone, Debug)]
pub struct Pressed {
    /// The cache's path ([`cache_path`]).
    pub path: String,
    /// The number of models.
    pub models: usize,
    /// The models' nodes, summed.
    pub nodes: usize,
    /// The cache's size in bytes.
    pub bytes: u64,
    /// Whether the records hold hmmscan's striped profiles (protein databases).
    pub striped: bool,
}

/// Deletes the temporary file unless it was renamed into place.
struct TmpFile(Option<PathBuf>);

impl Drop for TmpFile {
    fn drop(&mut self) {
        if let Some(p) = &self.0 {
            let _ = std::fs::remove_file(p);
        }
    }
}

/// Writes the cache of database `db` ([`cache_path`]), as `mmhm hmmpress` does.
///
/// The file is written under a temporary name in the same folder and renamed into place, so a
/// reader sees the old cache or the new one, never part of one. The models are read and
/// encoded in batches on the current rayon pool. A protein database's records also hold
/// hmmscan's striped profiles.
///
/// # Errors
///
/// [`Error::Input`] when the cache exists and `force` is false; when `db` can't be read, has
/// no models, has a format error anywhere, or has models of more than one alphabet (as
/// hmmpress fails); when `db` changes while it is pressed; or when the cache can't be written.
///
/// # Examples
///
/// ```
/// use mmhm::press::{self, LoadedFrom};
///
/// // a copy of a model file in a folder of its own
/// let dir = std::env::temp_dir().join(format!("mmhm-doc-press-{}", std::process::id()));
/// # let _ = std::fs::remove_dir_all(&dir);
/// std::fs::create_dir_all(&dir)?;
/// let db = dir.join("globins4.hmm");
/// std::fs::copy("tests/data/models/globins4.hmm", &db)?;
/// let db = db.to_str().unwrap();
///
/// let p = press::press(db, false)?;
/// assert_eq!((p.models, p.nodes, p.striped), (1, 149, true));
/// assert_eq!(p.path, press::cache_path(db)); // globins4.hmm.mmhm
///
/// let (models, from) = press::load_models(db, true)?;
/// assert_eq!(from, LoadedFrom::Cache);
/// assert_eq!(models[0].name, "globins4");
///
/// assert!(press::press(db, false).is_err()); // there is a cache: `force` replaces it
/// std::fs::remove_dir_all(&dir)?;
/// # Ok::<(), mmhm::Error>(())
/// ```
pub fn press(db: &str, force: bool) -> Result<Pressed> {
    let out = cache_path(db);
    let src = source_of(db).map_err(|e| Error::Input(format!("{db}: {e}")))?;
    if !force && Path::new(&out).exists() {
        return Err(Error::Input(format!(
            "{out} already exists; use -f to overwrite it"
        )));
    }
    let outp = Path::new(&out);
    let dir = match outp.parent() {
        Some(d) if !d.as_os_str().is_empty() => d.to_path_buf(),
        _ => PathBuf::from("."),
    };
    let name = outp.file_name().unwrap().to_string_lossy();
    let tmp_path = dir.join(format!(".{name}.tmp{}", std::process::id()));
    let cant = |e: io::Error| Error::Input(format!("cannot write {out}: {e}"));
    let file = File::create(&tmp_path).map_err(cant)?;
    let mut tmp = TmpFile(Some(tmp_path.clone()));
    let mut w = BufWriter::with_capacity(1 << 22, file);
    w.write_all(&[0u8; HEADER]).map_err(cant)?;

    let ctx = |e: Error| Error::Input(format!("{db}: {e}"));
    let mut reader = HmmReader::open(db).map_err(ctx)?;
    let (mut models, mut nodes, mut bytes) = (0usize, 0usize, HEADER as u64);
    let mut abc = None;
    let mut striped = false;
    let mut offsets: Vec<u8> = Vec::new();
    let mut batch = Vec::new();
    let nbatch = press_batch();
    loop {
        batch.clear();
        reader.read_batch(nbatch, &mut batch).map_err(ctx)?;
        if batch.is_empty() {
            break;
        }
        let a = *abc.get_or_insert_with(|| {
            striped = batch[0].alphabet == Alphabet::Amino;
            batch[0].alphabet
        });
        if batch.iter().any(|h| h.alphabet != a) {
            return Err(Error::Input(format!(
                "HMM file {db} contains different alphabets"
            )));
        }
        let recs: Vec<Vec<u8>> = batch.par_iter().map(|h| record(h, striped)).collect();
        for r in &recs {
            offsets.extend_from_slice(&bytes.to_le_bytes());
            w.write_all(r).map_err(cant)?;
            bytes += r.len() as u64;
        }
        models += batch.len();
        nodes += batch.iter().map(|h| h.m).sum::<usize>();
    }
    let Some(abc) = abc else {
        return Err(Error::Input(format!("{db}: no models")));
    };
    if source_of(db).ok() != Some(src) {
        return Err(Error::Input(format!("{db} changed while it was pressed")));
    }
    let flags = if striped { STRIPED } else { 0 };
    let index = bytes;
    w.write_all(&offsets).map_err(cant)?;
    w.write_all(&xxh3_64(&offsets).to_le_bytes())
        .map_err(cant)?;
    bytes += offsets.len() as u64 + 8;
    let mut file = w.into_inner().map_err(|e| cant(e.into_error()))?;
    file.seek(SeekFrom::Start(0)).map_err(cant)?;
    file.write_all(&header_bytes(&src, flags, abc, models as u64, index))
        .map_err(cant)?;
    file.sync_all().map_err(cant)?;
    drop(file);
    std::fs::rename(&tmp_path, &out).map_err(cant)?;
    tmp.0 = None;
    Ok(Pressed {
        path: out,
        models,
        nodes,
        bytes,
        striped,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// mm-io's definition written out: one-shot xxh3 of size ++ head ++ tail.
    #[test]
    fn quick_fingerprint_is_mm_io_s() {
        const PART: usize = 1 << 20;
        for n in [
            0,
            1,
            5,
            PART - 1,
            PART,
            PART + 1,
            2 * PART - 1,
            2 * PART,
            2 * PART + 7,
            3 * PART + 5,
        ] {
            let data: Vec<u8> = (0..n).map(|i| (i * 31 + i / 7) as u8).collect();
            let mut v = (n as u64).to_le_bytes().to_vec();
            v.extend_from_slice(&data[..n.min(PART)]);
            if n > PART {
                v.extend_from_slice(&data[(n - PART).max(PART)..]);
            }
            let got = quick_fingerprint(&mut io::Cursor::new(&data), n as u64).unwrap();
            assert_eq!(got, xxh3_64(&v), "{n} bytes");
        }
    }
}
