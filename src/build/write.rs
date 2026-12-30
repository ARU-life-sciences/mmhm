//! `p7_hmmfile_WriteASCII` in HMMER3/f format: a model as hmmbuild 3.4 saves it.
//!
//! [`hmm_ascii`] gives the text of one model; hmmbuild and hmmfetch write it to their output.
//! A model read with [`crate::HmmReader`] is written as HMMER's `hmmfetch` writes it, which
//! for a file saved by HMMER 3.4 is the original text.

use std::fmt::Write;

use crate::cfmt::f;
use crate::float::logf;
use crate::hmm::Hmm;

/// `printprob`: ` %8.5f` of -log(p), `*` for zero, 0 for one.
fn prob(out: &mut String, p: f32) {
    if p == 0.0 {
        out.push_str("        *");
    } else if p == 1.0 {
        out.push_str("  0.00000");
    } else {
        out.push(' ');
        out.push_str(&f(-logf(p) as f64, 8, 5));
    }
}

/// The text of `hmm` in HMMER3/f format, as `p7_hmmfile_WriteASCII` writes it: the header
/// lines from the model's fields (optional ones only when set), then the probabilities as
/// `-log` values with 5 decimals, ending with `//` and a newline. Concatenated texts make a
/// multi-model file.
///
/// # Errors
///
/// HMMER's "input alignment contains an RF line with spaces" when the RF line has a space in a
/// match column (HMMER refuses to write that).
///
/// # Panics
///
/// If the model's parameter or annotation vectors are shorter than its length `m` needs
/// (as [`crate::Hmm`] describes them).
///
/// # Examples
///
/// ```
/// use mmhm::HmmReader;
/// use mmhm::build::write::hmm_ascii;
///
/// # let path = "tests/data/fetch/mixed_abc.hmm";
/// let text = std::fs::read_to_string(path).unwrap(); // written by HMMER 3.4
/// let hmm = HmmReader::new(text.as_bytes()).read().unwrap().unwrap();
/// let out = hmm_ascii(&hmm).unwrap();
/// assert!(out.starts_with("HMMER3/f [3.4 | Aug 2023]\nNAME  XYPPX\n"));
/// assert!(text.starts_with(&out)); // the first model, byte for byte
/// ```
pub fn hmm_ascii(hmm: &Hmm) -> Result<String, String> {
    let abc = hmm.alphabet;
    let k = abc.k();
    let m = hmm.m;
    let mut o = String::with_capacity(256 + (m + 1) * (3 * k + 7) * 9 + 64);
    o.push_str("HMMER3/f [3.4 | Aug 2023]\n");
    let _ = writeln!(o, "NAME  {}", hmm.name);
    if let Some(a) = &hmm.acc {
        let _ = writeln!(o, "ACC   {a}");
    }
    if let Some(d) = &hmm.desc {
        let _ = writeln!(o, "DESC  {d}");
    }
    let _ = writeln!(o, "LENG  {m}");
    if let Some(ml) = hmm.max_length.filter(|&l| l > 0) {
        let _ = writeln!(o, "MAXL  {ml}");
    }
    let _ = writeln!(o, "ALPH  {}", abc.name());
    let yn = |b: bool| if b { "yes" } else { "no" };
    let _ = writeln!(o, "RF    {}", yn(hmm.rf.is_some()));
    let _ = writeln!(o, "MM    {}", yn(hmm.mm.is_some()));
    let _ = writeln!(o, "CONS  {}", yn(hmm.consensus.is_some()));
    let _ = writeln!(o, "CS    {}", yn(hmm.cs.is_some()));
    let _ = writeln!(o, "MAP   {}", yn(hmm.map.is_some()));
    if let Some(d) = &hmm.ctime {
        let _ = writeln!(o, "DATE  {d}");
    }
    if let Some(c) = &hmm.comlog {
        // multiline(): one COM line per line of the command log; a final newline ends the
        // last line rather than starting an empty one
        let c = c.strip_suffix('\n').unwrap_or(c);
        for (i, line) in c.split('\n').enumerate() {
            let _ = writeln!(o, "COM   [{}] {line}", i + 1);
        }
    }
    if let Some(n) = hmm.nseq.filter(|&n| n > 0) {
        let _ = writeln!(o, "NSEQ  {n}");
    }
    if let Some(e) = hmm.eff_nseq.filter(|&e| e >= 0.0) {
        let _ = writeln!(o, "EFFN  {}", f(e as f64, 0, 6));
    }
    if let Some(c) = hmm.checksum {
        let _ = writeln!(o, "CKSUM {c}");
    }
    let cut = |o: &mut String, tag: &str, v: Option<(f32, f32)>| {
        if let Some((a, b)) = v {
            if abc.is_nucleic() {
                let _ = writeln!(o, "{tag}    {}", f(a as f64, 0, 2));
            } else {
                let _ = writeln!(o, "{tag}    {} {}", f(a as f64, 0, 2), f(b as f64, 0, 2));
            }
        }
    };
    cut(&mut o, "GA", hmm.cutoffs.ga);
    cut(&mut o, "TC", hmm.cutoffs.tc);
    cut(&mut o, "NC", hmm.cutoffs.nc);
    if let Some(e) = &hmm.evparams {
        let _ = writeln!(
            o,
            "STATS LOCAL MSV      {} {}",
            f(e.msv_mu as f64, 8, 4),
            f(e.msv_lambda as f64, 8, 5)
        );
        let _ = writeln!(
            o,
            "STATS LOCAL VITERBI  {} {}",
            f(e.vit_mu as f64, 8, 4),
            f(e.vit_lambda as f64, 8, 5)
        );
        let _ = writeln!(
            o,
            "STATS LOCAL FORWARD  {} {}",
            f(e.fwd_tau as f64, 8, 4),
            f(e.fwd_lambda as f64, 8, 5)
        );
    }
    o.push_str("HMM     ");
    for &s in &abc.symbols()[..k] {
        let _ = write!(o, "     {}   ", s as char);
    }
    o.push('\n');
    o.push_str("            m->m     m->i     m->d     i->m     i->i     d->m     d->d\n");
    if let Some(c) = &hmm.compo {
        o.push_str("  COMPO ");
        for &p in c {
            prob(&mut o, p);
        }
        o.push('\n');
    }
    o.push_str("        ");
    for &p in hmm.ins(0) {
        prob(&mut o, p);
    }
    o.push('\n');
    o.push_str("        ");
    for &p in &hmm.t[0] {
        prob(&mut o, p);
    }
    o.push('\n');
    let any_lower = abc.symbols()[abc.kp() - 3].to_ascii_lowercase();
    for kk in 1..=m {
        let _ = write!(o, " {kk:6} ");
        for &p in hmm.mat(kk) {
            prob(&mut o, p);
        }
        match &hmm.map {
            Some(map) => {
                let _ = write!(o, " {:6}", map[kk]);
            }
            None => o.push_str("      -"),
        }
        let cons = match (&hmm.mm, &hmm.consensus) {
            (Some(mm), _) if mm[kk] == b'm' => any_lower,
            (_, Some(c)) => c[kk],
            _ => b'-',
        };
        if let Some(rf) = &hmm.rf
            && rf[kk] == b' '
        {
            return Err("input alignment contains an RF line with spaces".into());
        }
        let ann = |v: &Option<Vec<u8>>| v.as_ref().map_or(b'-', |v| v[kk]) as char;
        let _ = writeln!(
            o,
            " {} {} {} {}",
            cons as char,
            ann(&hmm.rf),
            ann(&hmm.mm),
            ann(&hmm.cs)
        );
        o.push_str("        ");
        for &p in hmm.ins(kk) {
            prob(&mut o, p);
        }
        o.push_str("\n        ");
        for &p in &hmm.t[kk] {
            prob(&mut o, p);
        }
        o.push('\n');
    }
    o.push_str("//\n");
    Ok(o)
}
