//! The genetic code (GeneticCode.pm): anticodon to isotype, the standard table plus an
//! alternate one from a file (-g, -M), and the isotype/anticodon lists of the summary.

use std::collections::{BTreeMap, HashMap};

use crate::perl::re;
use crate::trna::B;
use crate::utils::rev_comp_seq;

pub const UNDEF_ANTICODON: &[u8] = b"NNN";
pub const UNDEF_ISOTYPE: &[u8] = b"Undet";

pub const ISOTYPES: &[&str] = &[
    "Ala", "Gly", "Pro", "Thr", "Val", "Ser", "Arg", "Leu", "Phe", "Asn", "Lys", "Asp", "Glu",
    "His", "Gln", "Ile", "Met", "Tyr", "Supres", "Cys", "Trp", "SelCys",
];

/// `ac_list`: the anticodons shown for each isotype, `&nbsp` for a blank column.
pub fn ac_list(aa: &str) -> &'static [&'static str] {
    match aa {
        "Ala" => &["AGC", "GGC", "CGC", "TGC"],
        "Gly" => &["ACC", "GCC", "CCC", "TCC"],
        "Pro" => &["AGG", "GGG", "CGG", "TGG"],
        "Thr" => &["AGT", "GGT", "CGT", "TGT"],
        "Val" => &["AAC", "GAC", "CAC", "TAC"],
        "Ser" => &["AGA", "GGA", "CGA", "TGA", "ACT", "GCT"],
        "Arg" => &["ACG", "GCG", "CCG", "TCG", "CCT", "TCT"],
        "Leu" => &["AAG", "GAG", "CAG", "TAG", "CAA", "TAA"],
        "Phe" => &["AAA", "GAA", "&nbsp", "&nbsp"],
        "Asn" => &["ATT", "GTT", "&nbsp", "&nbsp"],
        "Lys" => &["&nbsp", "&nbsp", "CTT", "TTT"],
        "Asp" => &["ATC", "GTC", "&nbsp", "&nbsp"],
        "Glu" => &["&nbsp", "&nbsp", "CTC", "TTC"],
        "His" => &["ATG", "GTG", "&nbsp", "&nbsp"],
        "Gln" => &["&nbsp", "&nbsp", "CTG", "TTG"],
        "Tyr" => &["ATA", "GTA", "&nbsp", "&nbsp"],
        "Supres" => &["&nbsp", "CTA", "TTA", "TCA"],
        "Ile" => &["AAT", "GAT", "CAT", "TAT"],
        "Met" => &["&nbsp", "&nbsp", "CAT", "&nbsp"],
        "Cys" => &["ACA", "GCA", "&nbsp", "&nbsp"],
        "Trp" => &["&nbsp", "&nbsp", "CCA", "&nbsp"],
        "SelCys" => &["&nbsp", "&nbsp", "&nbsp", "TCA"],
        _ => &[],
    }
}

const STANDARD: &str = "GCN        Ala        A
TGY        Cys        C
GAY        Asp        D
GAR        Glu        E
TTY        Phe        F
GGN        Gly        G
CAY        His        H
ATH        Ile        I
AAR        Lys        K
TTR        Leu        L
CTN        Leu        L
ATG        Met        M
AAY        Asn        N
CCN        Pro        P
CAR        Gln        Q
AGR        Arg        R
CGN        Arg        R
AGY        Ser        S
TCN        Ser        S
ACN        Thr        T
GTN        Val        V
TGG        Trp        W
TAY        Tyr        Y
TAR        Sup        ?
TGA        SeC        Z
";

/// `get_vert_mito_type`
pub fn vert_mito_type(ac: &[u8]) -> B {
    let t = match ac {
        b"TGC" => "Ala",
        b"TCC" => "Gly",
        b"TGG" => "Pro",
        b"TGT" => "Thr",
        b"TAC" => "Val",
        b"TGA" | b"GCT" => "Ser",
        b"TCG" => "Arg",
        b"TAG" | b"TAA" => "Leu",
        b"GAA" => "Phe",
        b"GTT" => "Asn",
        b"TTT" => "Lys",
        b"GTC" | b"GCC" => "Asp",
        b"TTC" => "Glu",
        b"GTG" => "His",
        b"TTG" => "Gln",
        b"GTA" => "Tyr",
        b"GAT" => "Ile",
        b"TAT" | b"CAT" => "Met",
        b"GCA" => "Cys",
        b"TCA" => "Trp",
        _ => "",
    };
    t.as_bytes().to_vec()
}

#[derive(Default)]
pub struct GeneticCode {
    pub trans_map: HashMap<B, B>,
    pub one_let: HashMap<B, B>,
}

/// `expand_ambig`: every codon an ambiguous one stands for, by Perl's substitutions.
pub fn expand_ambig(ac: &[u8]) -> Vec<B> {
    let mut s = b" ".to_vec();
    s.extend_from_slice(ac);
    s.push(b' ');
    let sub = |s: &mut B, base: u8, subs: &[u8]| {
        let pat = format!(r"(.*)\s(\S*){}(\S*)\s(.*)", base as char);
        let r = re(&pat);
        while s.contains(&base) {
            let mut out = B::new();
            let mut last = 0;
            let text = s.clone();
            let mut changed = false;
            for c in r.captures_iter(&text) {
                let m = c.get(0).unwrap();
                out.extend_from_slice(&text[last..m.start()]);
                out.extend_from_slice(&c[1]);
                for &b in subs {
                    out.push(b' ');
                    out.extend_from_slice(&c[2]);
                    out.push(b);
                    out.extend_from_slice(&c[3]);
                }
                out.push(b' ');
                out.extend_from_slice(&c[4]);
                last = m.end();
                changed = true;
            }
            out.extend_from_slice(&text[last..]);
            if !changed {
                // Perl would loop for ever here; there is always a match in practice
                break;
            }
            *s = out;
        }
    };
    sub(&mut s, b'N', b"ACGT");
    sub(&mut s, b'Y', b"CT");
    sub(&mut s, b'R', b"AG");
    sub(&mut s, b'W', b"AT");
    sub(&mut s, b'S', b"CG");
    sub(&mut s, b'M', b"AC");
    sub(&mut s, b'K', b"GT");
    sub(&mut s, b'V', b"ACG");
    sub(&mut s, b'B', b"CGT");
    sub(&mut s, b'H', b"ACT");
    sub(&mut s, b'D', b"AGT");
    crate::perl::split_byte(&s[1..], b' ', false)
}

fn read_table(text: &[u8], map: &mut BTreeMap<B, B>, one_let: &mut HashMap<B, B>) {
    let line_re = re(r"(?i)^([ACGTUNRYSWMKBDHV]{3,3})\s+(\S+)\s+(\S)");
    for line in text.split_inclusive(|&c| c == b'\n') {
        if line.is_empty() || line[0] == b'#' {
            continue;
        }
        if let Some(c) = line_re.captures(line) {
            let acodon = crate::perl::uc(&c[1]);
            map.insert(rev_comp_seq(&acodon), c[2].to_vec());
            one_let.insert(c[2].to_vec(), c[3].to_vec());
        }
    }
}

impl GeneticCode {
    /// `read_transl_table`: the standard table, then `gc_file`'s if given. Errors are the die
    /// message.
    pub fn read(gc_file: Option<&[u8]>) -> Result<GeneticCode, crate::Die> {
        let mut g = GeneticCode::default();
        let mut amb = BTreeMap::new();
        read_table(STANDARD.as_bytes(), &mut amb, &mut g.one_let);
        g.one_let.insert(UNDEF_ISOTYPE.to_vec(), b"?".to_vec());
        g.one_let.insert(b"SeC(p)".to_vec(), b"Z".to_vec());
        g.one_let.insert(b"SeC(e)".to_vec(), b"Z".to_vec());
        for (ac, aa) in &amb {
            for e in expand_ambig(ac) {
                g.trans_map.insert(e, aa.clone());
            }
        }
        if let Some(f) = gc_file {
            use std::os::unix::ffi::OsStrExt;
            let fail = || {
                let mut m = b"FATAL: Could not find ".to_vec();
                m.extend_from_slice(f);
                m.extend_from_slice(b" translation codon file\n\n");
                m
            };
            let p1 = std::path::Path::new(std::ffi::OsStr::from_bytes(f)).to_path_buf();
            let mut p2 = b"/usr/local/lib/tRNAscanSE/".to_vec();
            p2.extend_from_slice(f);
            let p2 = std::path::Path::new(std::ffi::OsStr::from_bytes(&p2)).to_path_buf();
            let text = match std::fs::read(&p1) {
                Ok(t) => t,
                Err(_) => match std::fs::read(&p2) {
                    Ok(t) => t,
                    Err(e) => return Err(crate::Die::new(fail(), e.raw_os_error().unwrap_or(2))),
                },
            };
            let mut alt = BTreeMap::new();
            read_table(&text, &mut alt, &mut g.one_let);
            for (ac, aa) in &alt {
                for e in expand_ambig(ac) {
                    g.trans_map.insert(e, aa.clone());
                }
            }
        }
        Ok(g)
    }

    /// `get_tRNA_type`: the isotype an anticodon decodes. `None` is Perl's undef (an anticodon
    /// with characters the table lacks).
    pub fn trna_type(
        &self,
        ac: &[u8],
        cm_file: &[u8],
        pselc: &[u8],
        eselc: &[u8],
        model: &[u8],
    ) -> Option<B> {
        if ac == UNDEF_ANTICODON {
            return Some(UNDEF_ISOTYPE.to_vec());
        }
        if cm_file == pselc || cm_file == eselc {
            return Some(b"SeC".to_vec());
        }
        let mut prev: Option<Option<B>> = None;
        let mut ty: Option<B> = None;
        for e in expand_ambig(ac) {
            ty = self.trans_map.get(&e).cloned();
            if ty.as_deref() == Some(b"SeC") && model != b"SeC" {
                ty = Some(b"Sup".to_vec());
            }
            if let Some(p) = &prev {
                let a = ty.clone().unwrap_or_default();
                let b = p.clone().unwrap_or_default();
                if a != b {
                    return Some(UNDEF_ISOTYPE.to_vec());
                }
            }
            prev = Some(ty.clone());
        }
        ty
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn expands() {
        let mut v = expand_ambig(b"ANY");
        v.sort();
        assert_eq!(v.len(), 8);
        assert_eq!(v[0], b"AAC");
        assert_eq!(expand_ambig(b"TCA"), vec![b"TCA".to_vec()]);
    }

    #[test]
    fn standard_table() {
        let g = GeneticCode::read(None).unwrap();
        assert_eq!(
            g.trna_type(b"TGC", b"x", b"", b"", b"Domain"),
            Some(b"Ala".to_vec())
        );
        assert_eq!(
            g.trna_type(b"TCA", b"x", b"", b"", b"Domain"),
            Some(b"Sup".to_vec())
        );
        assert_eq!(
            g.trna_type(b"TCA", b"x", b"", b"", b"SeC"),
            Some(b"SeC".to_vec())
        );
        assert_eq!(
            g.trna_type(b"NNN", b"x", b"", b"", b"Domain"),
            Some(b"Undet".to_vec())
        );
        assert_eq!(
            g.trna_type(b"TCN", b"x", b"", b"", b"Domain"),
            Some(b"Undet".to_vec())
        );
        assert_eq!(
            g.trna_type(b"GCN", b"x", b"", b"", b"Domain"),
            Some(b"Undet".to_vec())
        );
        assert_eq!(
            g.trna_type(b"NGC", b"x", b"", b"", b"Domain"),
            Some(b"Ala".to_vec())
        );
    }
}
