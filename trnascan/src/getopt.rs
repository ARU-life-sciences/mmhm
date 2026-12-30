//! Getopt::Long 2.52 as tRNAscan-SE configures it (`bundling`, `no_ignore_case`,
//! `no_auto_abbrev`): the same options found, the same values, the same warnings on stderr and
//! the same arguments left over.
//!
//! Options start with `--` (long names, `--name=value` allowed), `-` (a bundle of one-letter
//! options; a value option takes the rest of the bundle, or the next argument) or `+` (a name,
//! as `--`, without `=value`). `--` ends the options. Arguments that are not options are kept,
//! in order, ahead of those after `--` (PERMUTE); with POSIXLY_CORRECT set the prefixes are
//! `--` and `-` only and the first non-option ends the options.

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    /// a switch: stores 1
    Flag,
    /// `=s`: a string, mandatory
    Str,
    /// `=i`: an integer, mandatory
    Int,
    /// `=f`: a real number, mandatory, kept as written (Getopt::Long keeps the string)
    Float,
}

/// A value found: switches store 1, integers their numeric value, strings and reals the text.
#[derive(Clone, Debug, PartialEq)]
pub enum Val {
    Flag,
    Int(i64),
    Text(Vec<u8>),
}

/// One option: its names (the first is the one values are stored under) and kind.
pub struct Spec {
    pub names: &'static [&'static str],
    pub kind: Kind,
}

/// The outcome: (option name, value) in the order found, and the arguments left.
pub struct Parsed {
    pub found: Vec<(&'static str, Val)>,
    pub args: Vec<Vec<u8>>,
}

impl Parsed {
    /// The last value given for `name`.
    pub fn get(&self, name: &str) -> Option<&Val> {
        self.found
            .iter()
            .rev()
            .find(|(n, _)| *n == name)
            .map(|(_, v)| v)
    }
}

const ARGEND: &[u8] = b"--";

fn find<'a>(specs: &'a [Spec], name: &[u8]) -> Option<&'a Spec> {
    specs
        .iter()
        .find(|s| s.names.iter().any(|n| n.as_bytes() == name))
}

fn cat(a: &[u8], b: &[u8]) -> Vec<u8> {
    let mut v = a.to_vec();
    v.extend_from_slice(b);
    v
}

/// PAT_INT `[-+]?_*[0-9][0-9_]*` at the start of `s`: its length.
fn pat_int(s: &[u8]) -> Option<usize> {
    let mut i = 0;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        i += 1;
    }
    while i < s.len() && s[i] == b'_' {
        i += 1;
    }
    if i < s.len() && s[i].is_ascii_digit() {
        i += 1;
    } else {
        return None;
    }
    while i < s.len() && (s[i].is_ascii_digit() || s[i] == b'_') {
        i += 1;
    }
    Some(i)
}

/// PAT_FLOAT `[-+]?(?=[0-9.])[0-9_]*(\.[0-9_]+)?([eE][-+]?[0-9_]+)?` at the start of `s`.
fn pat_float(s: &[u8]) -> Option<usize> {
    let mut i = 0;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        i += 1;
    }
    if !(i < s.len() && (s[i].is_ascii_digit() || s[i] == b'.')) {
        return None;
    }
    while i < s.len() && (s[i].is_ascii_digit() || s[i] == b'_') {
        i += 1;
    }
    if i + 1 < s.len() && s[i] == b'.' && (s[i + 1].is_ascii_digit() || s[i + 1] == b'_') {
        i += 2;
        while i < s.len() && (s[i].is_ascii_digit() || s[i] == b'_') {
            i += 1;
        }
    }
    if i < s.len() && (s[i] == b'e' || s[i] == b'E') {
        let mut k = i + 1;
        if k < s.len() && (s[k] == b'+' || s[k] == b'-') {
            k += 1;
        }
        if k < s.len() && (s[k].is_ascii_digit() || s[k] == b'_') {
            while k < s.len() && (s[k].is_ascii_digit() || s[k] == b'_') {
                k += 1;
            }
            i = k;
        }
    }
    Some(i)
}

/// The whole of `s` is PAT (Perl's `$` also allows one final newline).
fn whole(s: &[u8], m: Option<usize>) -> bool {
    match m {
        Some(n) => n == s.len() || (n + 1 == s.len() && s[n] == b'\n'),
        None => false,
    }
}

fn strip_underscores(s: &[u8]) -> Vec<u8> {
    s.iter().copied().filter(|&c| c != b'_').collect()
}

enum Found {
    /// not an option: an argument
    No,
    /// an option, with an error or nothing to store
    Skip,
    /// an option and its value
    Val(&'static str, Val),
}

fn find_option(
    specs: &[Spec],
    argv: &mut Vec<Vec<u8>>,
    opt: &[u8],
    posix: bool,
    warn: &mut dyn FnMut(Vec<u8>),
) -> Found {
    let starter: &[u8] = if opt.starts_with(b"--") {
        b"--"
    } else if opt.starts_with(b"-") {
        b"-"
    } else if !posix && opt.starts_with(b"+") {
        b"+"
    } else {
        return Found::No;
    };
    if opt == b"-" {
        return Found::No;
    }
    let mut name: Vec<u8> = opt[starter.len()..].to_vec();
    let mut optarg: Option<Vec<u8>> = None;
    let mut rest: Option<Vec<u8>> = None;
    if starter == b"--"
        && let Some(p) = name.iter().skip(1).position(|&c| c == b'=').map(|p| p + 1)
    {
        optarg = Some(name[p + 1..].to_vec());
        name.truncate(p);
    }
    let tryopt: Vec<u8> = if starter == b"-" {
        let r = name[1..].to_vec();
        rest = if r.is_empty() { None } else { Some(r) };
        name[..1].to_vec()
    } else {
        name.clone()
    };
    let Some(spec) = find(specs, &tryopt) else {
        let mut shown = name.clone();
        if starter.len() == 1 {
            shown.truncate(1);
            if let Some(r) = &rest {
                argv.insert(0, cat(starter, r));
            }
        }
        if shown.is_empty() {
            warn(cat(b"Missing option after ", &cat(starter, b"\n")));
        } else {
            warn(cat(b"Unknown option: ", &cat(&shown, b"\n")));
        }
        return Found::Skip;
    };
    let cname = spec.names[0];
    let shown = tryopt;
    if spec.kind == Kind::Flag {
        let r = if optarg.is_some() {
            warn(cat(
                b"Option ",
                &cat(&shown, b" does not take an argument\n"),
            ));
            Found::Skip
        } else {
            Found::Val(cname, Val::Flag)
        };
        if let Some(rs) = &rest {
            argv.insert(0, cat(starter, rs));
        }
        return r;
    }
    let missing = match &optarg {
        Some(a) => a.is_empty(),
        None => rest.is_none() && argv.is_empty(),
    };
    if missing {
        warn(cat(b"Option ", &cat(&shown, b" requires an argument\n")));
        return Found::Skip;
    }
    let arg: Vec<u8> = if let Some(r) = &rest {
        r.clone()
    } else if let Some(a) = &optarg {
        a.clone()
    } else {
        argv.remove(0)
    };
    match spec.kind {
        Kind::Str => Found::Val(cname, Val::Text(arg)),
        Kind::Int => {
            if let Some(r) = rest.as_ref().filter(|r| pat_int(r).is_some()) {
                let n = pat_int(r).unwrap();
                let v = crate::perl::int_of(&r[..n]);
                let tail = &r[n..];
                if !tail.is_empty() {
                    argv.insert(0, cat(starter, tail));
                }
                Found::Val(cname, Val::Int(v))
            } else if whole(&arg, pat_int(&arg)) {
                Found::Val(
                    cname,
                    Val::Int(crate::perl::int_of(&strip_underscores(&arg))),
                )
            } else {
                warn(cat(
                    b"Value \"",
                    &cat(
                        &arg,
                        &cat(
                            b"\" invalid for option ",
                            &cat(&shown, b" (number expected)\n"),
                        ),
                    ),
                ));
                if let Some(r) = &rest {
                    argv.insert(0, cat(starter, r));
                }
                Found::Skip
            }
        }
        Kind::Float => {
            if let Some(r) = rest.as_ref().filter(|r| pat_float(r).is_some()) {
                let n = pat_float(r).unwrap();
                let tail = &r[n..];
                if !tail.is_empty() {
                    argv.insert(0, cat(starter, tail));
                }
                Found::Val(cname, Val::Text(r[..n].to_vec()))
            } else if whole(&arg, pat_float(&arg)) {
                Found::Val(cname, Val::Text(strip_underscores(&arg)))
            } else {
                warn(cat(
                    b"Value \"",
                    &cat(
                        &arg,
                        &cat(
                            b"\" invalid for option ",
                            &cat(&shown, b" (real number expected)\n"),
                        ),
                    ),
                ));
                if let Some(r) = &rest {
                    argv.insert(0, cat(starter, r));
                }
                Found::Skip
            }
        }
        Kind::Flag => unreachable!(),
    }
}

/// Parse `args` (without the program name). Warnings go to `warn` as Getopt::Long writes them.
pub fn parse(specs: &[Spec], args: Vec<Vec<u8>>, warn: &mut dyn FnMut(Vec<u8>)) -> Parsed {
    let posix = std::env::var_os("POSIXLY_CORRECT").is_some();
    let mut argv = args;
    let mut found = Vec::new();
    let mut ret: Vec<Vec<u8>> = Vec::new();
    while !argv.is_empty() {
        let opt = argv.remove(0);
        if opt == ARGEND {
            break;
        }
        match find_option(specs, &mut argv, &opt, posix, warn) {
            Found::No => {
                if posix {
                    argv.insert(0, opt);
                    break;
                }
                ret.push(opt);
            }
            Found::Skip => {}
            Found::Val(n, v) => found.push((n, v)),
        }
    }
    ret.extend(argv);
    Parsed { found, args: ret }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SPECS: &[Spec] = &[
        Spec {
            names: &["output", "o"],
            kind: Kind::Str,
        },
        Spec {
            names: &["euk", "E"],
            kind: Kind::Flag,
        },
        Spec {
            names: &["quiet", "q"],
            kind: Kind::Flag,
        },
        Spec {
            names: &["pad", "z"],
            kind: Kind::Int,
        },
        Spec {
            names: &["score", "X"],
            kind: Kind::Float,
        },
        Spec {
            names: &["fasta", "a"],
            kind: Kind::Str,
        },
    ];

    fn run(args: &[&str]) -> (Parsed, String) {
        let mut w = Vec::new();
        let p = parse(
            SPECS,
            args.iter().map(|a| a.as_bytes().to_vec()).collect(),
            &mut |m| w.extend(m),
        );
        (p, String::from_utf8(w).unwrap())
    }

    #[test]
    fn bundles_and_values() {
        let (p, w) = run(&["-qEo", "out.txt", "in.fa", "-z20", "--score=30"]);
        assert_eq!(w, "");
        assert_eq!(p.get("output"), Some(&Val::Text(b"out.txt".to_vec())));
        assert_eq!(p.get("quiet"), Some(&Val::Flag));
        assert_eq!(p.get("pad"), Some(&Val::Int(20)));
        assert_eq!(p.get("score"), Some(&Val::Text(b"30".to_vec())));
        assert_eq!(p.args, vec![b"in.fa".to_vec()]);
    }

    #[test]
    fn warnings() {
        let (_, w) = run(&["-Y", "--nosuch", "-o"]);
        assert_eq!(
            w,
            "Unknown option: Y\nUnknown option: nosuch\nOption o requires an argument\n"
        );
        let (p, w) = run(&["-zabc", "x"]);
        assert_eq!(w, "Value \"abc\" invalid for option z (number expected)\n");
        // the rest of the bundle is read again: -abc is -a with value bc
        assert_eq!(p.get("fasta"), Some(&Val::Text(b"bc".to_vec())));
        let (_, w) = run(&["--euk=1", "+", "-X", "1e"]);
        assert_eq!(
            w,
            "Option euk does not take an argument\nMissing option after +\nValue \"1e\" invalid for option X (real number expected)\n"
        );
    }

    #[test]
    fn ends_and_dashes() {
        let (p, _) = run(&["a.fa", "--", "-E", "-"]);
        assert_eq!(
            p.args,
            vec![b"a.fa".to_vec(), b"-E".to_vec(), b"-".to_vec()]
        );
        assert!(p.get("euk").is_none());
        let (p, _) = run(&["-o", "-E", "--E", "-z1_0", "-X1_5"]);
        assert_eq!(p.get("output"), Some(&Val::Text(b"-E".to_vec())));
        assert_eq!(p.get("euk"), Some(&Val::Flag));
        assert_eq!(p.get("pad"), Some(&Val::Int(1)));
        assert_eq!(p.get("score"), Some(&Val::Text(b"1_5".to_vec())));
    }
}
