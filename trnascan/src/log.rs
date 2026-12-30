//! The progress log (LogFile.pm): `-l FILE`, `-d` (standard output) or /dev/null, plus the
//! status, warning and error lines that also go to standard output unless `-q`.

use crate::Die;
use crate::io::{Fh, Io};
use crate::trna::B;

pub struct Log {
    pub file_name: B,
    fh: Option<Fh>,
    /// `log_file`: set when the log was named (always, as tRNAscan-SE names it "default")
    on: bool,
    pub quiet: bool,
}

impl Default for Log {
    fn default() -> Self {
        Log {
            file_name: b"default".to_vec(),
            fh: None,
            on: true,
            quiet: false,
        }
    }
}

/// Perl's scalar `localtime`, as "Tue Dec 29 10:00:00 2026": English names whatever the
/// locale, as Perl's are, so `date` runs in the C locale.
pub fn localtime() -> B {
    let out = std::process::Command::new("date")
        .arg("+%a %b %e %H:%M:%S %Y")
        .env("LC_ALL", "C")
        .output();
    match out {
        Ok(o) => {
            let mut v = o.stdout;
            crate::perl::chomp(&mut v);
            v
        }
        Err(_) => B::new(),
    }
}

/// The output of `hostname` (with its newline), as Perl's backticks give it.
pub fn hostname() -> B {
    std::process::Command::new("hostname")
        .output()
        .map(|o| o.stdout)
        .unwrap_or_default()
}

/// The output of `date` (with its newline).
pub fn date() -> B {
    std::process::Command::new("date")
        .output()
        .map(|o| o.stdout)
        .unwrap_or_default()
}

/// Perl's `getlogin`: the login name of the terminal, which jobs and pipes lack.
pub fn getlogin() -> B {
    use std::os::unix::ffi::OsStrExt;
    std::env::var_os("LOGNAME")
        .map(|s| s.as_bytes().to_vec())
        .unwrap_or_default()
}

impl Log {
    /// `open_file`: "-" and "/dev/null" may fail quietly (false); other files die.
    pub fn open_file(&mut self, io: &mut Io, file: &[u8]) -> Result<bool, Die> {
        if file == b"-" || file == b"/dev/null" {
            self.file_name = file.to_vec();
            if file == b"/dev/null" {
                // nothing written there is ever seen
                self.fh = None;
                return Ok(std::fs::OpenOptions::new()
                    .write(true)
                    .open("/dev/null")
                    .is_ok());
            }
            self.fh = io.open_write(file).ok();
            return Ok(self.fh.is_some());
        }
        self.fh = Some(io.open_log(file)?);
        self.file_name = file.to_vec();
        Ok(true)
    }

    pub fn close_file(&mut self, io: &mut Io) {
        if let Some(h) = self.fh.take() {
            io.close(h);
        }
    }

    pub fn write_line(&mut self, io: &mut Io, line: &[u8]) {
        if let Some(h) = self.fh.as_mut() {
            let mut v = line.to_vec();
            v.push(b'\n');
            io.write(h, &v);
        }
    }

    /// `initialize_log("tRNAscan-SE", "", "")`
    pub fn initialize_log(&mut self, io: &mut Io) -> Result<(), Die> {
        if self.on {
            let file = self.file_name.clone();
            if self.open_file(io, &file)? {
                self.write_line(io, b"Application: tRNAscan-SE");
                let mut l = b"User: ".to_vec();
                l.extend_from_slice(&getlogin());
                self.write_line(io, &l);
                let mut l = b"Host: ".to_vec();
                l.extend_from_slice(&hostname());
                self.write_line(io, &l);
                let mut l = b"Start Time: ".to_vec();
                l.extend_from_slice(&localtime());
                self.write_line(io, &l);
                self.write_line(io, b"");
            }
        }
        Ok(())
    }

    pub fn finish_process(&mut self, io: &mut Io) {
        if self.on {
            self.write_line(io, b"");
            let mut l = b"End Time: ".to_vec();
            l.extend_from_slice(&localtime());
            self.write_line(io, &l);
            self.close_file(io);
        }
    }

    pub fn broadcast(&mut self, io: &mut Io, line: &[u8]) {
        if self.on {
            self.write_line(io, line);
        }
    }

    fn tagged(&mut self, io: &mut Io, tag: &[u8], line: &[u8]) {
        let mut l = tag.to_vec();
        l.extend_from_slice(line);
        if self.on {
            self.write_line(io, &l);
        }
        if !self.quiet {
            l.push(b'\n');
            io.out(&l);
        }
    }

    pub fn status(&mut self, io: &mut Io, line: &[u8]) {
        self.tagged(io, b"Status: ", line);
    }

    pub fn error(&mut self, io: &mut Io, line: &[u8]) {
        self.tagged(io, b"Error: ", line);
    }

    pub fn warning(&mut self, io: &mut Io, line: &[u8]) {
        self.tagged(io, b"Warning: ", line);
    }

    /// `debug`: to the log file only.
    pub fn debug(&mut self, io: &mut Io, line: &[u8]) {
        if self.on {
            let mut l = b"Debug: ".to_vec();
            l.extend_from_slice(line);
            self.write_line(io, &l);
        }
    }

    /// Whether log lines go anywhere (to build them only then).
    pub fn active(&self) -> bool {
        self.on && self.fh.is_some()
    }
}
