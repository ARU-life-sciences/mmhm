//! Easel's alignment writers (`esl_msafile_*.c`, Easel 0.49) for a text-mode alignment: all ten
//! output formats `hmmalign --outformat` takes, byte for byte.
//!
//! [`write`](fn@write) writes a [`TextMsa`] (from [`super::msa::build`]) in a [`Format`];
//! [`Format::from_name`] parses `--outformat`'s names.

use std::collections::HashSet;
use std::io::{self, Write};

use super::msa::TextMsa;

/// `eslMSAFILE_*` output formats: the ten `hmmalign --outformat` takes.
///
/// Only Stockholm and Pfam carry the posterior probability lines (`#=GR PP`, `#=GC PP_cons`)
/// and the `#=GC RF` and `MM` lines; SELEX has RF and MM lines but no posteriors; A2M and
/// PSI-BLAST use the RF line to tell match from insert columns; the others hold the rows
/// only.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    /// Stockholm 1.0 in blocks of 200 columns (hmmalign's default).
    Stockholm,
    /// Pfam: Stockholm with each sequence on one line.
    Pfam,
    /// UCSC A2M: match columns upper case or `-`, insert residues lower case, insert gaps
    /// dropped; 60 columns per line.
    A2m,
    /// PSI-BLAST's alignment input: blocks of 60 columns, `-` for every gap.
    Psiblast,
    /// SELEX: blocks of 60 columns with `#=RF` (and `#=MM`) lines.
    Selex,
    /// Aligned FASTA, 60 columns per line.
    Afa,
    /// Clustal, with the `CLUSTAL 2.1 multiple sequence alignment` header and a `*`
    /// conservation line.
    Clustal,
    /// Clustal layout with Easel's `EASEL (0.49) multiple sequence alignment` header.
    ClustalLike,
    /// Interleaved PHYLIP, names cut to 10 characters.
    Phylip,
    /// Sequential PHYLIP, names cut to 10 characters.
    Phylips,
}

impl Format {
    /// `esl_msafile_EncodeFormat`: the name, any case.
    pub fn from_name(s: &str) -> Option<Format> {
        Some(match s.to_ascii_lowercase().as_str() {
            "stockholm" => Format::Stockholm,
            "pfam" => Format::Pfam,
            "a2m" => Format::A2m,
            "psiblast" => Format::Psiblast,
            "selex" => Format::Selex,
            "afa" => Format::Afa,
            "clustal" => Format::Clustal,
            "clustallike" => Format::ClustalLike,
            "phylip" => Format::Phylip,
            "phylips" => Format::Phylips,
            _ => return None,
        })
    }

    /// Whether a comment line can follow the format's first line (Stockholm and Pfam: the
    /// provenance record goes there).
    pub fn takes_comments(self) -> bool {
        matches!(self, Format::Stockholm | Format::Pfam)
    }
}

/// `esl_msafile_Write`. `comment` (a whole line, with its newline) goes after the first line
/// of a Stockholm or Pfam file.
///
/// The other formats have no place for a comment, and ignore `comment`. Sequence names that
/// are not unique get a `<seq#>|` prefix in Stockholm and Pfam, as Easel writes them.
///
/// # Errors
///
/// The first I/O error from `w`.
///
/// # Panics
///
/// If `msa`'s fields are inconsistent (see [`TextMsa`]): fewer `descs`, `aseq` or `pp` rows
/// than `names`, or an `rf` line shorter than `alen`.
///
/// # Examples
///
/// ```
/// use mmhm::align::msa::TextMsa;
/// use mmhm::align::write::{Format, write};
///
/// let msa = TextMsa {
///     names: vec!["s1".into(), "s2".into()],
///     descs: vec![None, Some("second".into())],
///     aseq: vec![b"AC-GT".to_vec(), b"ACgGT".to_vec()],
///     pp: vec![b"99.99".to_vec(), b"99999".to_vec()],
///     pp_cons: b"99.99".to_vec(),
///     rf: b"xx.xx".to_vec(),
///     mm: None,
///     alen: 5,
/// };
/// let mut out = Vec::new();
/// write(&mut out, &msa, Format::Afa, None).unwrap();
/// assert_eq!(out, b">s1\nAC-GT\n>s2 second\nACgGT\n");
///
/// let fmt = Format::from_name("stockholm").unwrap();
/// let mut out = Vec::new();
/// write(&mut out, &msa, fmt, Some("# a comment\n")).unwrap();
/// assert!(out.starts_with(b"# STOCKHOLM 1.0\n# a comment\n\n#=GS s2 DE second\n"));
/// ```
pub fn write(
    w: &mut dyn Write,
    msa: &TextMsa,
    fmt: Format,
    comment: Option<&str>,
) -> io::Result<()> {
    match fmt {
        Format::Stockholm => stockholm(w, msa, 200, comment),
        Format::Pfam => stockholm(w, msa, msa.alen, comment),
        Format::A2m => a2m(w, msa),
        Format::Psiblast => psiblast(w, msa),
        Format::Selex => selex(w, msa),
        Format::Afa => afa(w, msa),
        Format::Clustal => clustal(w, msa, b"CLUSTAL 2.1 multiple sequence alignment\n"),
        Format::ClustalLike => clustal(w, msa, b"EASEL (0.49) multiple sequence alignment\n"),
        Format::Phylip => phylip_interleaved(w, msa),
        Format::Phylips => phylip_sequential(w, msa),
    }
}

/// `printf("%-*s", width, s)`.
fn pad(w: &mut dyn Write, s: &[u8], width: usize) -> io::Result<()> {
    w.write_all(s)?;
    for _ in s.len()..width {
        w.write_all(b" ")?;
    }
    Ok(())
}

/// `row[pos..pos+n]`, cut at the end of the row (as `strncpy` of a shorter tail).
fn chunk(row: &[u8], pos: usize, n: usize) -> &[u8] {
    &row[pos.min(row.len())..(pos + n).min(row.len())]
}

fn max_name(msa: &TextMsa) -> usize {
    msa.names.iter().map(|n| n.len()).max().unwrap_or(0)
}

/// `stockholm_write`, with `cpl` columns per block.
fn stockholm(
    w: &mut dyn Write,
    msa: &TextMsa,
    cpl: usize,
    comment: Option<&str>,
) -> io::Result<()> {
    let nseq = msa.names.len();
    // esl_msa_CheckUniqueNames
    let mut seen = HashSet::with_capacity(nseq);
    let unique = msa.names.iter().all(|n| seen.insert(n.as_str()));
    let uniqwidth = if unique {
        0
    } else {
        let mut d = 0;
        let mut t = nseq;
        while t > 0 {
            d += 1;
            t /= 10;
        }
        d + 1
    };
    let maxname = max_name(msa);
    let maxgc = 7; // RF (2) and PP_cons (7)
    let maxgr = 2; // PP
    let mut margin = uniqwidth + maxname + 1;
    if maxgc + 6 > margin {
        margin = maxgc + 6;
    }
    if uniqwidth + maxname + maxgr + 7 > margin {
        margin = uniqwidth + maxname + maxgr + 7;
    }
    // the sequence's name as printed: "%0*d|%-*s" with a uniqueness prefix, else "%-*s"
    let name = |w: &mut dyn Write, i: usize, width: usize| -> io::Result<()> {
        if uniqwidth > 0 {
            write!(w, "{:0width$}|", i, width = uniqwidth - 1)?;
        }
        pad(w, msa.names[i].as_bytes(), width)
    };

    w.write_all(b"# STOCKHOLM 1.0\n")?;
    if let Some(c) = comment {
        w.write_all(c.as_bytes())?;
    }
    if uniqwidth > 0 {
        w.write_all(
            b"# WARNING: seq names have been made unique by adding a prefix of \"<seq#>|\"\n",
        )?;
    }
    w.write_all(b"\n")?;
    if msa.descs.iter().any(|d| d.is_some()) {
        for (i, d) in msa.descs.iter().enumerate() {
            if let Some(d) = d {
                w.write_all(b"#=GS ")?;
                name(w, i, maxname)?;
                w.write_all(b" DE ")?;
                w.write_all(d.as_bytes())?;
                w.write_all(b"\n")?;
            }
        }
        w.write_all(b"\n")?;
    }
    let mut pos = 0;
    while pos < msa.alen {
        if pos > 0 {
            w.write_all(b"\n")?;
        }
        for i in 0..nseq {
            name(w, i, margin - uniqwidth - 1)?;
            w.write_all(b" ")?;
            w.write_all(chunk(&msa.aseq[i], pos, cpl))?;
            w.write_all(b"\n#=GR ")?;
            name(w, i, maxname)?;
            w.write_all(b" ")?;
            pad(w, b"PP", margin - maxname - uniqwidth - 7)?;
            w.write_all(b" ")?;
            w.write_all(chunk(&msa.pp[i], pos, cpl))?;
            w.write_all(b"\n")?;
        }
        let gc = |w: &mut dyn Write, tag: &[u8], row: &[u8]| -> io::Result<()> {
            w.write_all(b"#=GC ")?;
            pad(w, tag, margin - 6)?;
            w.write_all(b" ")?;
            w.write_all(chunk(row, pos, cpl))?;
            w.write_all(b"\n")
        };
        gc(w, b"PP_cons", &msa.pp_cons)?;
        gc(w, b"RF", &msa.rf)?;
        if let Some(mm) = &msa.mm {
            gc(w, b"MM", mm)?;
        }
        pos += cpl;
    }
    w.write_all(b"//\n")
}

/// `>name[ desc]` (FASTA-like headers of A2M and aligned FASTA; FASTA input has no accession).
fn fasta_header(w: &mut dyn Write, msa: &TextMsa, i: usize) -> io::Result<()> {
    w.write_all(b">")?;
    w.write_all(msa.names[i].as_bytes())?;
    if let Some(d) = &msa.descs[i] {
        w.write_all(b" ")?;
        w.write_all(d.as_bytes())?;
    }
    w.write_all(b"\n")
}

/// `esl_msafile_a2m_Write`, text mode: dotless, consensus columns from the RF line.
fn a2m(w: &mut dyn Write, msa: &TextMsa) -> io::Result<()> {
    let cpl = 60;
    let mut buf = Vec::with_capacity(cpl);
    for i in 0..msa.names.len() {
        fasta_header(w, msa, i)?;
        let row = &msa.aseq[i];
        let mut pos = 0;
        while pos < msa.alen {
            buf.clear();
            while pos < msa.alen && buf.len() < cpl {
                let mut sym = row[pos];
                let is_residue = sym.is_ascii_alphabetic();
                let is_consensus = msa.rf[pos].is_ascii_alphanumeric();
                if sym == b'O' {
                    sym = b'X';
                }
                if is_consensus {
                    buf.push(if is_residue {
                        sym.to_ascii_uppercase()
                    } else {
                        b'-'
                    });
                } else if is_residue {
                    buf.push(sym.to_ascii_lowercase());
                }
                pos += 1;
            }
            if !buf.is_empty() {
                w.write_all(&buf)?;
                w.write_all(b"\n")?;
            }
        }
    }
    Ok(())
}

/// `esl_msafile_psiblast_Write`, text mode.
fn psiblast(w: &mut dyn Write, msa: &TextMsa) -> io::Result<()> {
    let cpl = 60;
    let maxname = max_name(msa);
    let mut pos = 0;
    while pos < msa.alen {
        let acpl = cpl.min(msa.alen - pos);
        for i in 0..msa.names.len() {
            pad(w, msa.names[i].as_bytes(), maxname)?;
            w.write_all(b"  ")?;
            let buf: Vec<u8> = (pos..pos + acpl)
                .map(|p| {
                    let sym = msa.aseq[i][p];
                    let is_residue = sym.is_ascii_alphanumeric();
                    match (msa.rf[p].is_ascii_alphanumeric(), is_residue) {
                        (true, true) => sym.to_ascii_uppercase(),
                        (false, true) => sym.to_ascii_lowercase(),
                        (_, false) => b'-',
                    }
                })
                .collect();
            w.write_all(&buf)?;
            w.write_all(b"\n")?;
        }
        if pos + cpl < msa.alen {
            w.write_all(b"\n")?;
        }
        pos += cpl;
    }
    Ok(())
}

/// `esl_msafile_selex_Write`, text mode (no posterior probabilities in SELEX).
fn selex(w: &mut dyn Write, msa: &TextMsa) -> io::Result<()> {
    let cpl = 60;
    let maxnamelen = max_name(msa).max(4);
    let mut apos = 0;
    while apos < msa.alen {
        if apos > 0 {
            w.write_all(b"\n")?;
        }
        let line = |w: &mut dyn Write, name: &[u8], row: &[u8]| -> io::Result<()> {
            pad(w, name, maxnamelen)?;
            w.write_all(b" ")?;
            w.write_all(chunk(row, apos, cpl))?;
            w.write_all(b"\n")
        };
        line(w, b"#=RF", &msa.rf)?;
        if let Some(mm) = &msa.mm {
            line(w, b"#=MM", mm)?;
        }
        for i in 0..msa.names.len() {
            line(w, msa.names[i].as_bytes(), &msa.aseq[i])?;
        }
        apos += cpl;
    }
    Ok(())
}

/// `esl_msafile_afa_Write`, text mode.
fn afa(w: &mut dyn Write, msa: &TextMsa) -> io::Result<()> {
    for i in 0..msa.names.len() {
        fasta_header(w, msa, i)?;
        let mut pos = 0;
        while pos < msa.alen {
            w.write_all(chunk(&msa.aseq[i], pos, 60))?;
            w.write_all(b"\n")?;
            pos += 60;
        }
    }
    Ok(())
}

/// `make_text_consensus_line`: `*` where every sequence has the same letter (either case).
fn clustal_consensus(msa: &TextMsa) -> Vec<u8> {
    let mut v = vec![0u32; msa.alen];
    for row in &msa.aseq {
        for (vp, &c) in v.iter_mut().zip(row) {
            let x = c.to_ascii_uppercase() as i32 - b'A' as i32;
            *vp |= if (0..26).contains(&x) {
                1 << x
            } else {
                1 << 26
            };
        }
    }
    let maxv = (1u32 << 26) - 1;
    v.iter()
        .map(|&x| {
            if x.count_ones() == 1 && x < maxv {
                b'*'
            } else {
                b' '
            }
        })
        .collect()
}

/// `esl_msafile_clustal_Write`, text mode, with the format's first line.
fn clustal(w: &mut dyn Write, msa: &TextMsa, header: &[u8]) -> io::Result<()> {
    let cpl = 60;
    let maxnamelen = max_name(msa);
    let cons = clustal_consensus(msa);
    w.write_all(header)?;
    let mut apos = 0;
    while apos < msa.alen {
        w.write_all(b"\n")?;
        for i in 0..msa.names.len() {
            pad(w, msa.names[i].as_bytes(), maxnamelen)?;
            w.write_all(b" ")?;
            w.write_all(chunk(&msa.aseq[i], apos, cpl))?;
            w.write_all(b"\n")?;
        }
        pad(w, b"", maxnamelen)?;
        w.write_all(b" ")?;
        w.write_all(chunk(&cons, apos, cpl))?;
        w.write_all(b"\n")?;
        apos += cpl;
    }
    Ok(())
}

/// `phylip_rectify_output_seq_text`: upper case, `._ ` to `-`, `~` to `?`.
fn phylip_rectify(s: &[u8]) -> Vec<u8> {
    s.iter()
        .map(|&c| match c.to_ascii_uppercase() {
            b'.' | b'_' | b' ' => b'-',
            b'~' => b'?',
            u => u,
        })
        .collect()
}

/// `%-10.10s `: the name cut or padded to 10 characters.
fn phylip_name(w: &mut dyn Write, name: &str) -> io::Result<()> {
    let b = name.as_bytes();
    pad(w, &b[..b.len().min(10)], 10)?;
    w.write_all(b" ")
}

/// `phylip_interleaved_Write`, 60 residues per line.
fn phylip_interleaved(w: &mut dyn Write, msa: &TextMsa) -> io::Result<()> {
    write!(w, " {} {}", msa.names.len(), msa.alen)?;
    let mut apos = 0;
    while apos < msa.alen {
        w.write_all(b"\n")?;
        for i in 0..msa.names.len() {
            if apos == 0 {
                phylip_name(w, &msa.names[i])?;
            }
            w.write_all(&phylip_rectify(chunk(&msa.aseq[i], apos, 60)))?;
            w.write_all(b"\n")?;
        }
        apos += 60;
    }
    Ok(())
}

/// `phylip_sequential_Write`, 60 residues per line.
fn phylip_sequential(w: &mut dyn Write, msa: &TextMsa) -> io::Result<()> {
    writeln!(w, " {} {}", msa.names.len(), msa.alen)?;
    for i in 0..msa.names.len() {
        let mut apos = 0;
        while apos < msa.alen {
            if apos == 0 {
                phylip_name(w, &msa.names[i])?;
            }
            w.write_all(&phylip_rectify(chunk(&msa.aseq[i], apos, 60)))?;
            w.write_all(b"\n")?;
            apos += 60;
        }
    }
    Ok(())
}
