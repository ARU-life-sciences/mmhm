//! Target sequences from FASTA, parsed as Easel's FASTA reader parses them (`header_fasta`):
//! the name is the first run of non-space characters after `>` (spaces and tabs skipped), the
//! description the rest of the line after spaces and tabs, kept verbatim up to `\n`, `\r` or
//! Ctrl-A. Residues are digitised with the alphabet's FASTA input map: whitespace and the
//! characters Easel ignores are skipped, anything else outside the alphabet is an error.

use std::io::Read;

use crate::alphabet::Alphabet;
use crate::error::{Error, Result};

#[derive(Clone, Debug, Default)]
pub struct Seq {
    pub name: String,
    pub desc: String,
    /// Digital residues, unpadded: residue i (1-based) is `dsq[i-1]`.
    pub dsq: Vec<u8>,
}

/// Reads every record of a FASTA file (`-` for stdin).
pub fn read_fasta(path: &str, abc: Alphabet) -> Result<Vec<Seq>> {
    let mut text = Vec::new();
    if path == "-" {
        std::io::stdin().read_to_end(&mut text)?;
    } else {
        text = std::fs::read(path)
            .map_err(|e| Error::Io(std::io::Error::new(e.kind(), format!("{path}: {e}"))))?;
    }
    parse_fasta(&text, abc).map_err(|m| Error::Input(format!("{path}: {m}")))
}

fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c)
}

/// Parses FASTA text. A record ends where a line starts with `>`.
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

#[cfg(test)]
mod tests {
    use super::*;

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
