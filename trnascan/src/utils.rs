//! Utils.pm: reverse complement, segment overlap, zero padding.

use crate::trna::B;

fn comp(c: u8) -> Option<u8> {
    Some(match c {
        b'A' => b'T',
        b'T' => b'A',
        b'U' => b'A',
        b'G' => b'C',
        b'C' => b'G',
        b'Y' => b'R',
        b'R' => b'Y',
        b'S' => b'S',
        b'W' => b'W',
        b'M' => b'K',
        b'K' => b'M',
        b'B' => b'V',
        b'V' => b'B',
        b'H' => b'D',
        b'D' => b'H',
        b'N' => b'N',
        b'X' => b'X',
        b'?' => b'?',
        b'-' => b'-',
        _ => return None,
    })
}

/// `rev_comp_seq`, as Perl runs it: the result starts as `X` x length and each position is
/// replaced by the complement; a character with no complement replaces one `X` by nothing, so
/// the result is shorter and keeps an `X` further on. Perl dies (substr outside of string) when
/// enough such characters come early; that is the error. Perl's message names the module file it
/// loaded, `Utils.pm` in tRNAscan-SE's library folder, the configuration file's `lib_dir`.
pub fn rev_comp_try(seq: &[u8], lib_dir: &[u8]) -> Result<B, crate::Die> {
    if seq.iter().all(|&c| comp(c).is_some()) {
        return Ok(seq.iter().rev().map(|&c| comp(c).unwrap()).collect());
    }
    let n = seq.len();
    let mut rc: B = vec![b'X'; n];
    for j in 0..n {
        let c = comp(seq[n - 1 - j]);
        if j < rc.len() {
            match c {
                Some(c) => rc[j] = c,
                None => {
                    rc.remove(j);
                }
            }
        } else if j == rc.len() {
            if let Some(c) = c {
                rc.push(c);
            }
        } else {
            let mut msg = b"substr outside of string at ".to_vec();
            msg.extend_from_slice(lib_dir);
            msg.extend_from_slice(b"/tRNAscanSE/Utils.pm line 118.\n");
            return Err(crate::Die::new(msg, 255));
        }
    }
    Ok(rc)
}

/// [`rev_comp_try`] where the input is known to be complementable (anticodons, table codons)
/// or where the oddity cannot reach the error.
pub fn rev_comp_seq(seq: &[u8]) -> B {
    rev_comp_try(seq, b"").unwrap_or_default()
}

/// `seg_overlap`
pub fn seg_overlap(a1: i64, b1: i64, a2: i64, b2: i64, range: i64) -> bool {
    if range == 0 {
        (a1 >= a2 && a1 <= b2)
            || (b1 >= a2 && b1 <= b2)
            || (a2 >= a1 && a2 <= b1)
            || (b2 >= a1 && b2 <= b1)
    } else {
        (a1 >= a2 - range && a1 <= a2 + range)
            || (b1 >= b2 - range && b1 <= b2 + range)
            || (a2 >= a1 - range && a2 <= a1 + range)
            || (b2 >= b1 - range && b2 <= b1 + range)
    }
}

/// `pad_num(n, len)`: `%d`, zero-padded on the left to `len`.
pub fn pad_num(n: i64, len: usize) -> B {
    let s = n.to_string();
    let mut v: B = std::iter::repeat_n(b'0', len.saturating_sub(s.len())).collect();
    v.extend_from_slice(s.as_bytes());
    v
}

/// `trim`: leading and trailing whitespace off.
pub fn trim(s: &[u8]) -> B {
    let ws = |c: &u8| matches!(*c, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c);
    let start = s.iter().position(|c| !ws(c)).unwrap_or(s.len());
    let end = s.iter().rposition(|c| !ws(c)).map_or(start, |e| e + 1);
    s[start..end.max(start)].to_vec()
}

/// `print_filename`: "-" is "Standard output".
pub fn print_filename(f: &[u8]) -> B {
    if f == b"-" {
        b"Standard output".to_vec()
    } else {
        f.to_vec()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revcomp() {
        assert_eq!(rev_comp_seq(b"ACGTN"), b"NACGT");
        // an unknown character keeps an X further on and shortens the result
        assert_eq!(rev_comp_try(b"AZ", b"").unwrap(), b"XT");
        assert_eq!(rev_comp_try(b"ZA", b"").unwrap(), b"T");
        assert_eq!(rev_comp_try(b"ZZA", b"").unwrap(), b"TX");
        // the message names Utils.pm in the installation's library folder
        let e = rev_comp_try(b"ZZZA", b"/opt/trnascan/lib/tRNAscan-SE").unwrap_err();
        assert_eq!(
            e.msg,
            b"substr outside of string at /opt/trnascan/lib/tRNAscan-SE/tRNAscanSE/Utils.pm line 118.\n"
        );
        assert_eq!(e.code, 255);
    }

    #[test]
    fn overlap() {
        assert!(seg_overlap(1, 10, 10, 20, 0));
        assert!(!seg_overlap(1, 9, 10, 20, 0));
        assert!(seg_overlap(1, 9, 5, 30, 4));
    }

    #[test]
    fn padding() {
        assert_eq!(pad_num(12, 6), b"000012");
        assert_eq!(trim(b"  ab c \n"), b"ab c");
    }
}
