//! Output as tRNAscan-SE's Perl writes it, and its temporary files kept in memory.
//!
//! Every output named "-" goes to the one standard output (Perl opens ">-" and ">>-" as
//! STDOUT itself), so its content is the writes in program order. A file is written through
//! its own handle with Perl's 8192-byte buffer, so two options naming the same file interleave
//! as they do in Perl. Temporary files (the sequences searched, the search results, the
//! intermediate tables) are never written to disk: they live in [`Io::vfs`] under the names
//! tRNAscan-SE gives them.

use std::collections::HashMap;
use std::ffi::OsStr;
use std::fs::{File, OpenOptions};
use std::io::Write;
use std::os::unix::ffi::OsStrExt;

use crate::Die;
use crate::trna::B;

const PERLIO_BUFSIZ: usize = 8192;

pub fn path(p: &[u8]) -> &std::path::Path {
    std::path::Path::new(OsStr::from_bytes(p))
}

fn errno(e: &std::io::Error) -> i32 {
    e.raw_os_error().unwrap_or(255)
}

enum Dest {
    Stdout,
    Disk(File),
}

/// An open output handle.
pub struct Fh {
    dest: Dest,
    buf: B,
}

impl Fh {
    fn flush_full(&mut self) {
        if let Dest::Disk(f) = &mut self.dest {
            while self.buf.len() >= PERLIO_BUFSIZ {
                let _ = f.write_all(&self.buf[..PERLIO_BUFSIZ]);
                self.buf.drain(..PERLIO_BUFSIZ);
            }
        }
    }
}

impl Drop for Fh {
    fn drop(&mut self) {
        if let Dest::Disk(f) = &mut self.dest
            && !self.buf.is_empty()
        {
            let _ = f.write_all(&self.buf);
            self.buf.clear();
        }
    }
}

pub struct Io {
    stdout: B,
    /// temporary files by name
    pub vfs: HashMap<B, B>,
}

impl Default for Io {
    fn default() -> Self {
        Self::new()
    }
}

impl Io {
    pub fn new() -> Io {
        Io {
            stdout: B::new(),
            vfs: HashMap::new(),
        }
    }

    /// Print to standard output.
    pub fn out(&mut self, b: &[u8]) {
        self.stdout.extend_from_slice(b);
        if self.stdout.len() >= 1 << 16 {
            self.flush_stdout();
        }
    }

    pub fn flush_stdout(&mut self) {
        if !self.stdout.is_empty() {
            let mut o = std::io::stdout().lock();
            let _ = o.write_all(&self.stdout);
            let _ = o.flush();
            self.stdout.clear();
        }
    }

    /// Print to standard error (unbuffered, as Perl's STDERR).
    pub fn err(&mut self, b: &[u8]) {
        let _ = std::io::stderr().lock().write_all(b);
    }

    fn open(&mut self, name: &[u8], append: bool) -> std::io::Result<Fh> {
        if name == b"-" {
            return Ok(Fh {
                dest: Dest::Stdout,
                buf: B::new(),
            });
        }
        let f = if append {
            OpenOptions::new()
                .append(true)
                .create(true)
                .open(path(name))?
        } else {
            File::create(path(name))?
        };
        Ok(Fh {
            dest: Dest::Disk(f),
            buf: B::new(),
        })
    }

    /// `open_for_append`
    pub fn open_append(&mut self, name: &[u8]) -> Result<Fh, Die> {
        self.open(name, true).map_err(|e| {
            let mut m = b"FATAL:  Unable to open output file ".to_vec();
            m.extend_from_slice(&crate::utils::print_filename(name));
            m.extend_from_slice(b"\n\n");
            Die::new(m, errno(&e))
        })
    }

    /// `open_for_write`
    pub fn open_write(&mut self, name: &[u8]) -> Result<Fh, Die> {
        self.open(name, false)
            .map_err(|e| Die::new(unable_write(name), errno(&e)))
    }

    /// The log's `open_file` (">FILE"; its message has one space before "Aborting").
    pub fn open_log(&mut self, name: &[u8]) -> Result<Fh, Die> {
        self.open(name, false).map_err(|e| {
            let mut m = b"Unable to open ".to_vec();
            m.extend_from_slice(name);
            m.extend_from_slice(b" for writing. Aborting program.\n");
            Die::new(m, errno(&e))
        })
    }

    pub fn write(&mut self, h: &mut Fh, b: &[u8]) {
        match h.dest {
            Dest::Stdout => self.out(b),
            Dest::Disk(_) => {
                h.buf.extend_from_slice(b);
                h.flush_full();
            }
        }
    }

    pub fn close(&mut self, h: Fh) {
        drop(h);
    }

    /// Append to a file in one open/print/close (the common Perl pattern).
    pub fn append_once(&mut self, name: &[u8], b: &[u8]) -> Result<(), Die> {
        let mut h = self.open_append(name)?;
        self.write(&mut h, b);
        self.close(h);
        Ok(())
    }

    /// A temporary file: write (truncate) or append.
    pub fn tmp_write(&mut self, name: &[u8], b: B) {
        self.vfs.insert(name.to_vec(), b);
    }

    pub fn tmp_append(&mut self, name: &[u8], b: &[u8]) {
        self.vfs
            .entry(name.to_vec())
            .or_default()
            .extend_from_slice(b);
    }

    pub fn tmp(&self, name: &[u8]) -> &[u8] {
        self.vfs.get(name).map(|v| v.as_slice()).unwrap_or(&[])
    }

    pub fn tmp_remove(&mut self, name: &[u8]) {
        self.vfs.remove(name);
    }
}

pub fn unable_write(name: &[u8]) -> B {
    let mut m = b"Unable to open ".to_vec();
    m.extend_from_slice(name);
    m.extend_from_slice(b" for writing.  Aborting program.\n");
    m
}

/// The line of `text` starting at `pos` (with its newline) and the position after it, as
/// `seek` then `<FH>`; None at the end.
pub fn line_at(text: &[u8], pos: usize) -> Option<(&[u8], usize)> {
    if pos >= text.len() {
        return None;
    }
    let end = memchr::memchr(b'\n', &text[pos..]).map_or(text.len(), |e| pos + e + 1);
    Some((&text[pos..end], end))
}

/// Lines of `text` with their start positions (each with its newline).
pub fn lines_with_pos(text: &[u8]) -> impl Iterator<Item = (usize, &[u8])> {
    let mut pos = 0;
    std::iter::from_fn(move || {
        let (l, next) = line_at(text, pos)?;
        let p = pos;
        pos = next;
        Some((p, l))
    })
}
