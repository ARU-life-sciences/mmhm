//! Easel's digital alphabets (`esl_alphabet.c`): amino, DNA and RNA.
//!
//! A residue is stored as a digital code: `0..K` are the canonical residues, `K` is the gap,
//! `K+1..Kp-3` the degenerate codes, `Kp-3` "any" (X or N), `Kp-2` the nonresidue `*` and `Kp-1`
//! the missing-data symbol `~`. The order of the symbols, the synonyms (`U` read as `T` in DNA,
//! `X` as `N`, ...) and the degeneracies are Easel's, because profile scores for degenerate
//! residues are averages over exactly these sets.
//!
//! [`Alphabet`] is the type to start from: it gives the sizes ([`Alphabet::k`],
//! [`Alphabet::kp`]), the special codes, the input maps and [`Alphabet::digitize_fasta`]. The
//! byte constants [`SENTINEL`], [`ILLEGAL`] and [`IGNORED`] are the values Easel's input maps
//! use for bytes that are not residues.
//!
//! ```
//! use mmhm::Alphabet;
//!
//! let abc = Alphabet::Dna;
//! assert_eq!((abc.k(), abc.kp()), (4, 18));
//! let mut dsq = Vec::new();
//! abc.digitize_fasta(b"ACGTN\nacgu", &mut dsq).unwrap();
//! assert_eq!(dsq, [0, 1, 2, 3, 15, 0, 1, 2, 3]); // U is read as T in DNA
//! assert_eq!(abc.symbols()[dsq[4] as usize], b'N');
//! assert_eq!(dsq[4], abc.any());
//! ```

/// Sentinel byte at positions 0 and L+1 of a digital sequence (`eslDSQ_SENTINEL`). The
/// sequences [`crate::seqfile`] reads are unpadded and hold no sentinels.
pub const SENTINEL: u8 = 255;
/// An input byte that is not a residue (`eslDSQ_ILLEGAL`).
pub const ILLEGAL: u8 = 254;
/// An input byte that is skipped, such as whitespace (`eslDSQ_IGNORED`).
pub const IGNORED: u8 = 253;

/// A biological alphabet as Easel defines it (`eslAMINO`, `eslDNA`, `eslRNA`).
///
/// A model's alphabet comes from its `ALPH` line ([`crate::Hmm::alphabet`]); sequences are
/// digitised with the alphabet of the model they are searched with.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Alphabet {
    /// Protein: 20 canonical residues `ACDEFGHIKLMNPQRSTVWY`, 29 codes in all (`eslAMINO`).
    Amino,
    /// DNA: canonical residues `ACGT`, 18 codes in all; `U` is read as `T` (`eslDNA`).
    Dna,
    /// RNA: canonical residues `ACGU`, 18 codes in all; `T` is read as `U` (`eslRNA`).
    Rna,
}

const AMINO_SYM: &[u8; 29] = b"ACDEFGHIKLMNPQRSTVWY-BJZOUX*~";
const DNA_SYM: &[u8; 18] = b"ACGT-RYMKSWHBVDN*~";
const RNA_SYM: &[u8; 18] = b"ACGU-RYMKSWHBVDN*~";

impl Alphabet {
    /// Number of canonical residues: 20 or 4.
    pub const fn k(self) -> usize {
        match self {
            Alphabet::Amino => 20,
            Alphabet::Dna | Alphabet::Rna => 4,
        }
    }

    /// Size of the full digital alphabet, including gap, degeneracies, `*` and `~`: 29 or 18.
    pub const fn kp(self) -> usize {
        match self {
            Alphabet::Amino => 29,
            Alphabet::Dna | Alphabet::Rna => 18,
        }
    }

    /// The symbols in digital-code order: `symbols()[x]` is the upper-case character of code
    /// `x`, for every code `0..Kp`.
    pub const fn symbols(self) -> &'static [u8] {
        match self {
            Alphabet::Amino => AMINO_SYM,
            Alphabet::Dna => DNA_SYM,
            Alphabet::Rna => RNA_SYM,
        }
    }

    /// The name used on a model file's `ALPH` line (`esl_abc_DecodeType`).
    pub const fn name(self) -> &'static str {
        match self {
            Alphabet::Amino => "amino",
            Alphabet::Dna => "DNA",
            Alphabet::Rna => "RNA",
        }
    }

    /// Parse an `ALPH` value, case-insensitively, as `esl_abc_EncodeType` does.
    pub fn from_name(s: &str) -> Option<Alphabet> {
        if s.eq_ignore_ascii_case("amino") {
            Some(Alphabet::Amino)
        } else if s.eq_ignore_ascii_case("dna") {
            Some(Alphabet::Dna)
        } else if s.eq_ignore_ascii_case("rna") {
            Some(Alphabet::Rna)
        } else {
            None
        }
    }

    /// True for DNA and RNA.
    pub const fn is_nucleic(self) -> bool {
        matches!(self, Alphabet::Dna | Alphabet::Rna)
    }

    /// The gap code (`K`).
    pub const fn gap(self) -> u8 {
        self.k() as u8
    }

    /// The fully degenerate code, X or N (`Kp-3`).
    pub const fn any(self) -> u8 {
        (self.kp() - 3) as u8
    }

    /// The nonresidue code, `*` (`Kp-2`).
    pub const fn nonresidue(self) -> u8 {
        (self.kp() - 2) as u8
    }

    /// The missing-data code, `~` (`Kp-1`).
    pub const fn missing(self) -> u8 {
        (self.kp() - 1) as u8
    }

    /// True if `x` is a canonical residue code (`esl_abc_XIsCanonical`).
    pub const fn is_canonical(self, x: u8) -> bool {
        (x as usize) < self.k()
    }

    /// True if `x` is a residue: canonical or degenerate, but not gap, `*` or `~`
    /// (`esl_abc_XIsResidue`).
    pub const fn is_residue(self, x: u8) -> bool {
        (x as usize) < self.k() || ((x as usize) > self.k() && (x as usize) < self.kp() - 2)
    }

    /// Easel's input map: ASCII byte to digital code, or [`ILLEGAL`]. Both cases map to the
    /// same code, and the synonyms (`U`/`T`, `X`/`N`, `I` as `A` in DNA and RNA, `_` and `.`
    /// as the gap) are filled in.
    pub fn inmap(self) -> &'static [u8; 256] {
        match self {
            Alphabet::Amino => &AMINO_INMAP,
            Alphabet::Dna => &DNA_INMAP,
            Alphabet::Rna => &RNA_INMAP,
        }
    }

    /// The map used when reading FASTA, as Easel's `inmap_fasta()` builds it: the alphabet's
    /// map, except that `-` is illegal (FASTA is ungapped) and space, tab, CR and LF are ignored.
    pub fn fasta_inmap(self) -> &'static [u8; 256] {
        match self {
            Alphabet::Amino => &AMINO_FASTA,
            Alphabet::Dna => &DNA_FASTA,
            Alphabet::Rna => &RNA_FASTA,
        }
    }

    /// The canonical residues that degenerate code `x` stands for, as a bit mask over `0..K`.
    /// Canonical codes stand for themselves; gap, `*` and `~` stand for none.
    ///
    /// # Panics
    ///
    /// If `x` is not a code of this alphabet (`x >= kp()`).
    pub fn degeneracy(self, x: u8) -> u32 {
        match self {
            Alphabet::Amino => AMINO_DEGEN[x as usize],
            Alphabet::Dna | Alphabet::Rna => NUC_DEGEN[x as usize],
        }
    }

    /// Number of canonical residues code `x` stands for (`abc->ndegen[x]`).
    ///
    /// # Panics
    ///
    /// If `x` is not a code of this alphabet (`x >= kp()`).
    pub fn ndegen(self, x: u8) -> u32 {
        self.degeneracy(x).count_ones()
    }

    /// The complement of a nucleotide code (`abc->complement`); `None` for amino acids.
    /// Degenerate codes complement to the code for the complemented set (R to Y, N to N);
    /// gap, `*` and `~` complement to themselves.
    ///
    /// # Panics
    ///
    /// For DNA and RNA, if `x` is not a code of this alphabet (`x >= kp()`).
    pub fn complement(self, x: u8) -> Option<u8> {
        match self {
            Alphabet::Amino => None,
            Alphabet::Dna | Alphabet::Rna => Some(NUC_COMPLEMENT[x as usize]),
        }
    }

    /// Digitise residues read from FASTA (with or without line breaks), appending codes to `out`.
    /// Bytes are mapped with [`fasta_inmap`](Self::fasta_inmap): whitespace is skipped, `*` is
    /// kept as the nonresidue code, and `.` and `_` give the gap code, as Easel's FASTA reader
    /// gives them.
    ///
    /// # Errors
    ///
    /// Returns `Err((offset, byte))` for the first byte the FASTA reader would reject: `-`, a
    /// digit, or any other byte that is not a residue or synonym of this alphabet. `offset` is
    /// the byte's index in `seq`; the codes before it have been appended to `out`.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmhm::Alphabet;
    ///
    /// let mut dsq = Vec::new();
    /// Alphabet::Amino.digitize_fasta(b"MKV\nLA", &mut dsq).unwrap();
    /// assert_eq!(dsq.len(), 5);
    /// dsq.clear();
    /// assert_eq!(Alphabet::Dna.digitize_fasta(b"AC-GT", &mut dsq), Err((2, b'-')));
    /// assert_eq!(dsq, [0, 1]);
    /// ```
    pub fn digitize_fasta(self, seq: &[u8], out: &mut Vec<u8>) -> Result<(), (usize, u8)> {
        let map = self.fasta_inmap();
        out.reserve(seq.len());
        for (i, &c) in seq.iter().enumerate() {
            let x = map[c as usize];
            if x < IGNORED {
                out.push(x);
            } else if x == ILLEGAL {
                return Err((i, c));
            }
        }
        Ok(())
    }
}

// ---- tables, built at compile time from Easel's definitions ----

const fn index_of(sym: &[u8], c: u8) -> usize {
    let mut i = 0;
    while i < sym.len() {
        if sym[i] == c {
            return i;
        }
        i += 1;
    }
    panic!("symbol not in alphabet");
}

/// `esl_alphabet_CreateCustom` + `SetEquiv` + `SetCaseInsensitive`.
const fn build_inmap(sym: &[u8], equiv: &[(u8, u8)]) -> [u8; 256] {
    let mut m = [ILLEGAL; 256];
    let mut i = 0;
    while i < sym.len() {
        m[sym[i] as usize] = i as u8;
        i += 1;
    }
    let mut j = 0;
    while j < equiv.len() {
        m[equiv[j].0 as usize] = m[equiv[j].1 as usize];
        j += 1;
    }
    // Case insensitivity: copy whichever case is defined to the other.
    let mut lc = b'a';
    while lc <= b'z' {
        let uc = lc - 32;
        if m[lc as usize] != ILLEGAL && m[uc as usize] == ILLEGAL {
            m[uc as usize] = m[lc as usize];
        } else if m[uc as usize] != ILLEGAL && m[lc as usize] == ILLEGAL {
            m[lc as usize] = m[uc as usize];
        }
        lc += 1;
    }
    m
}

/// `inmap_fasta()`: `-` illegal, whitespace ignored; `*` is kept as the nonresidue code.
const fn build_fasta(inmap: &[u8; 256]) -> [u8; 256] {
    let mut m = *inmap;
    m[b'-' as usize] = ILLEGAL;
    m[b' ' as usize] = IGNORED;
    m[b'\t' as usize] = IGNORED;
    m[b'\r' as usize] = IGNORED;
    m[b'\n' as usize] = IGNORED;
    m
}

/// `CreateCustom` sets canonical codes and "any"; `SetDegeneracy` adds the rest.
const fn build_degen<const KP: usize>(sym: &[u8], k: usize, degen: &[(u8, &[u8])]) -> [u32; KP] {
    let mut d = [0u32; KP];
    let mut x = 0;
    while x < k {
        d[x] = 1 << x;
        x += 1;
    }
    d[KP - 3] = (1u32 << k) - 1;
    let mut j = 0;
    while j < degen.len() {
        let code = index_of(sym, degen[j].0);
        let set = degen[j].1;
        let mut s = 0;
        while s < set.len() {
            d[code] |= 1 << index_of(sym, set[s]);
            s += 1;
        }
        j += 1;
    }
    d
}

const AMINO_INMAP: [u8; 256] = build_inmap(AMINO_SYM, &[(b'_', b'-'), (b'.', b'-')]);
const DNA_INMAP: [u8; 256] = build_inmap(
    DNA_SYM,
    &[
        (b'U', b'T'),
        (b'X', b'N'),
        (b'I', b'A'),
        (b'_', b'-'),
        (b'.', b'-'),
    ],
);
const RNA_INMAP: [u8; 256] = build_inmap(
    RNA_SYM,
    &[
        (b'T', b'U'),
        (b'X', b'N'),
        (b'I', b'A'),
        (b'_', b'-'),
        (b'.', b'-'),
    ],
);
const AMINO_FASTA: [u8; 256] = build_fasta(&AMINO_INMAP);
const DNA_FASTA: [u8; 256] = build_fasta(&DNA_INMAP);
const RNA_FASTA: [u8; 256] = build_fasta(&RNA_INMAP);

const AMINO_DEGEN: [u32; 29] = build_degen::<29>(
    AMINO_SYM,
    20,
    &[
        (b'B', b"ND"),
        (b'J', b"IL"),
        (b'Z', b"QE"),
        (b'U', b"C"),
        (b'O', b"K"),
    ],
);
// DNA and RNA have the same codes in the same order; only T/U differs, and the masks are by code.
const NUC_DEGEN: [u32; 18] = build_degen::<18>(
    DNA_SYM,
    4,
    &[
        (b'R', b"AG"),
        (b'Y', b"CT"),
        (b'M', b"AC"),
        (b'K', b"GT"),
        (b'S', b"CG"),
        (b'W', b"AT"),
        (b'H', b"ACT"),
        (b'B', b"CGT"),
        (b'V', b"ACG"),
        (b'D', b"AGT"),
    ],
);
/// `set_complementarity()`.
const NUC_COMPLEMENT: [u8; 18] = [3, 2, 1, 0, 4, 6, 5, 8, 7, 9, 10, 14, 13, 12, 11, 15, 16, 17];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sizes_and_special_codes() {
        for a in [Alphabet::Amino, Alphabet::Dna, Alphabet::Rna] {
            assert_eq!(a.symbols().len(), a.kp());
            assert_eq!(a.symbols()[a.gap() as usize], b'-');
            assert_eq!(a.symbols()[a.nonresidue() as usize], b'*');
            assert_eq!(a.symbols()[a.missing() as usize], b'~');
            assert_eq!(a.ndegen(a.any()), a.k() as u32);
            assert_eq!(a.ndegen(a.gap()), 0);
        }
        assert_eq!(
            Alphabet::Amino.symbols()[Alphabet::Amino.any() as usize],
            b'X'
        );
        assert_eq!(Alphabet::Dna.symbols()[Alphabet::Dna.any() as usize], b'N');
    }

    #[test]
    fn synonyms_and_case() {
        let d = Alphabet::Dna.inmap();
        assert_eq!(d[b'u' as usize], 3); // U read as T
        assert_eq!(d[b'x' as usize], 15); // X read as N
        assert_eq!(d[b'I' as usize], 0); // inosine read as A
        assert_eq!(d[b'.' as usize], 4);
        let r = Alphabet::Rna.inmap();
        assert_eq!(r[b't' as usize], 3);
        let a = Alphabet::Amino.inmap();
        assert_eq!(a[b'w' as usize], 18);
        assert_eq!(a[b'J' as usize], 22);
        assert_eq!(a[b'1' as usize], ILLEGAL);
        assert_eq!(a[0xC3], ILLEGAL);
    }

    #[test]
    fn degeneracies() {
        let a = Alphabet::Amino;
        // U (selenocysteine) is scored as C, O (pyrrolysine) as K
        assert_eq!(a.degeneracy(a.inmap()[b'U' as usize]), 1 << 1);
        assert_eq!(a.degeneracy(a.inmap()[b'O' as usize]), 1 << 8);
        assert_eq!(a.degeneracy(a.inmap()[b'B' as usize]), (1 << 11) | (1 << 2));
        let d = Alphabet::Dna;
        assert_eq!(d.degeneracy(d.inmap()[b'R' as usize]), 0b0101);
        assert_eq!(d.degeneracy(d.inmap()[b'H' as usize]), 0b1011);
        assert_eq!(d.ndegen(d.inmap()[b'*' as usize]), 0);
    }

    #[test]
    fn complements_pair_up() {
        let d = Alphabet::Dna;
        for x in 0..18u8 {
            let c = d.complement(x).unwrap();
            assert_eq!(d.complement(c).unwrap(), x);
            // the complement of a degenerate code stands for the complemented set
            let mut set = 0u32;
            for y in 0..4u8 {
                if d.degeneracy(x) & (1 << y) != 0 {
                    set |= 1 << d.complement(y).unwrap();
                }
            }
            assert_eq!(d.degeneracy(c), set, "code {x}");
        }
    }

    #[test]
    fn fasta_digitisation() {
        let mut v = Vec::new();
        Alphabet::Dna
            .digitize_fasta(b"ACgt\r\nNx* u", &mut v)
            .unwrap();
        assert_eq!(v, [0, 1, 2, 3, 15, 15, 16, 3]);
        v.clear();
        assert_eq!(
            Alphabet::Dna.digitize_fasta(b"AC-GT", &mut v),
            Err((2, b'-'))
        );
        v.clear();
        assert_eq!(
            Alphabet::Amino.digitize_fasta(b"MK1", &mut v),
            Err((2, b'1'))
        );
        v.clear();
        // '.' and '_' are gap synonyms that Easel's FASTA reader still accepts
        Alphabet::Amino.digitize_fasta(b"M.K", &mut v).unwrap();
        assert_eq!(v, [10, 20, 8]);
    }
}
