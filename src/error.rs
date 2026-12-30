//! The error type of the library: [`Error`], and [`Result`] as its alias.
//!
//! Readers and searches return [`Error::Io`] when reading or writing fails,
//! [`Error::Format`] (with a 1-based line number) for a malformed model file, and
//! [`Error::Input`] for any other invalid input. Every variant prints as a message for people
//! (`Display`; [`Error::Format`] as `line N: ...`), and [`Error::Io`] also gives its source
//! error.
//!
//! ```
//! use mmhm::{Error, HmmReader};
//!
//! let text = "HMMER3/f [3.4 | Aug 2023]\nNAME  x\nLENG  abc\n";
//! let err = HmmReader::new(text.as_bytes()).read().unwrap_err();
//! assert!(matches!(err, Error::Format { line: 3, .. }));
//! assert_eq!(err.to_string(), "line 3: invalid model length \"abc\"");
//! ```

use std::fmt;

/// An mmhm error: what [`Result`] holds when an operation fails.
#[derive(Debug)]
pub enum Error {
    /// Reading or writing failed.
    Io(std::io::Error),
    /// A model file (HMMER or Infernal) is malformed.
    Format {
        /// Line of the file where the problem was found, 1-based.
        line: usize,
        /// What is wrong, as a message for people.
        msg: String,
    },
    /// Any other invalid input, such as an illegal residue or mismatched alphabets.
    Input(String),
}

/// `std::result::Result` with [`Error`] as the error type.
pub type Result<T> = std::result::Result<T, Error>;

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Io(e) => write!(f, "{e}"),
            Error::Format { line, msg } => write!(f, "line {line}: {msg}"),
            Error::Input(msg) => write!(f, "{msg}"),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Error::Io(e) => Some(e),
            _ => None,
        }
    }
}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Error::Io(e)
    }
}
