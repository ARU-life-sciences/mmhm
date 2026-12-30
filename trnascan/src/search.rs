//! The Infernal searches tRNAscan-SE runs, in this process on mmhm: cmsearch and cmscan with
//! the options of its scan flags, producing the parts of their reports it reads (cmsearch's hit
//! alignments, cmscan's `--tblout --fmt 2` lines). Each model file is read and configured once
//! per run.

use std::collections::HashMap;
use std::sync::Arc;

use mmhm::Alphabet;
use mmhm::cm::cmscan::{self, Target};
use mmhm::cm::report::{self, Layout};
use mmhm::cm::search::{SearchCache, SearchOpts, Strategy, cmsearch_cached};
use mmhm::cm::{Cm, Configured, Mode, config::configure, read_cms};
use mmhm::seqfile::{Seq, parse_fasta};

use mmhm::alphabet::ILLEGAL;
use rayon::prelude::*;

use crate::perl::num;
use crate::trna::B;

fn cat(parts: &[&[u8]]) -> B {
    parts.concat()
}

fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c)
}

/// The message Infernal's FASTA reader (Easel's `header_fasta()` and `seebuf()`) gives for the
/// first format error in `text`, a file tRNAscan-SE wrote: a header line per record, no blank
/// lines. Line numbers count the newlines before the error.
pub fn easel_fasta_error(text: &[u8]) -> Option<B> {
    let map = Alphabet::Rna.fasta_inmap();
    let n = text.len();
    let mut line: i64 = 1;
    let mut p = 0;
    loop {
        // header_fasta: leading space skipped without counting lines
        while p < n && is_space(text[p]) {
            p += 1;
        }
        if p >= n {
            return None;
        }
        if text[p] != b'>' {
            let mut m = format!("Line {line}: unexpected char ").into_bytes();
            m.push(text[p]);
            m.extend_from_slice(b"; expected FASTA to start with >");
            return Some(m);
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
            return Some(format!("Line {line}: no FASTA name found").into_bytes());
        }
        while p < n && text[p] != b'\n' && text[p] != b'\r' {
            p += 1;
        }
        while p < n && matches!(text[p], b'\n' | b'\r') {
            p += 1;
        }
        line += 1;
        // seebuf: residues to the next '>'
        while p < n {
            let c = text[p];
            if c >= 0x80 {
                let mut m = format!("Line {line}: non-ASCII character ").into_bytes();
                m.push(c);
                m.extend_from_slice(b" in sequence");
                return Some(m);
            }
            match c {
                b'\n' => line += 1,
                b'>' => break,
                _ if map[c as usize] == ILLEGAL => {
                    let mut m = format!("Line {line}: illegal character ").into_bytes();
                    m.push(c);
                    return Some(m);
                }
                _ => {}
            }
            p += 1;
        }
    }
}

/// One model of a file, configured, with what its searches set up.
pub struct Model {
    pub raw: Cm,
    pub c: Configured,
    pub cache: SearchCache,
}

/// The options of a cmsearch or cmscan command line of tRNAscan-SE.
#[derive(Clone, Debug)]
pub struct Cmd {
    pub opts: SearchOpts,
    /// `--notextw`
    pub notextw: bool,
    /// the option text, as tRNAscan-SE writes it in the command line it logs
    pub text: String,
}

/// `exec_cmsearch`'s options for `scan_flag` (cmscan's for flags 0-4, `exec_cmscan`).
/// `score_cutoff` is added as `-T` (when at most 10) for the flags other than 3, 5 and 7, and
/// only by cmsearch.
pub fn cmd(
    scan_flag: i32,
    fp_cutoff: &[u8],
    bhb_cutoff: &[u8],
    score_cutoff: Option<&[u8]>,
    threads: i64,
) -> Cmd {
    let s = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
    let (mut text, strategy, toponly, notrunc, mut t, notextw) = match scan_flag {
        1 => (
            "-g --mid --notrunc".to_string(),
            Strategy::Mid(0.02),
            false,
            true,
            None,
            false,
        ),
        2 => (
            "-g --mid --toponly --notrunc".to_string(),
            Strategy::Mid(0.02),
            true,
            true,
            None,
            false,
        ),
        3 => (
            format!("-g --mid --notrunc -T {}", s(fp_cutoff)),
            Strategy::Mid(0.02),
            false,
            true,
            Some(num(fp_cutoff)),
            false,
        ),
        4 => (
            "-g --nohmm --notrunc".to_string(),
            Strategy::NoHmm,
            false,
            true,
            None,
            false,
        ),
        5 => (
            format!(
                "-g --max --toponly --notrunc --notextw -T {}",
                s(bhb_cutoff)
            ),
            Strategy::Max,
            true,
            true,
            Some(num(bhb_cutoff)),
            true,
        ),
        6 => (
            "-g --toponly --notextw".to_string(),
            Strategy::Default,
            true,
            false,
            None,
            true,
        ),
        7 => (
            "-g --max --toponly --notrunc --notextw -T 0".to_string(),
            Strategy::Max,
            true,
            true,
            Some(0.0),
            true,
        ),
        _ => (
            "-g --nohmm --toponly --notrunc".to_string(),
            Strategy::NoHmm,
            true,
            true,
            None,
            false,
        ),
    };
    if let Some(sc) = score_cutoff
        && scan_flag != 3
        && scan_flag != 5
        && scan_flag != 7
        && num(sc) <= 10.0
    {
        text.push_str(&format!(" -T {}", s(sc)));
        t = Some(num(sc));
    }
    if threads != -1 {
        text.push_str(&format!(" --cpu {threads}"));
    }
    let d = SearchOpts::default();
    let opts = SearchOpts {
        strategy,
        mode: Mode::Glocal,
        by_e: t.is_none(),
        t: t.unwrap_or(d.t),
        top: true,
        bottom: !toponly,
        trunc: strategy.hmm() && !notrunc,
        ..d
    };
    Cmd {
        opts,
        notextw,
        text,
    }
}

#[derive(Default)]
pub struct Engine {
    models: HashMap<(B, bool), Arc<Vec<Model>>>,
}

fn betas(s: Strategy) -> Option<(f64, f64)> {
    match s {
        Strategy::NoHmm => Some((1e-7, 1e-15)),
        _ => None,
    }
}

impl Engine {
    /// The models of `path`, configured for `strategy`.
    pub fn models(&mut self, path: &[u8], strategy: Strategy) -> Result<Arc<Vec<Model>>, String> {
        let b = betas(strategy);
        let key = (path.to_vec(), b.is_some());
        if let Some(m) = self.models.get(&key) {
            return Ok(m.clone());
        }
        let p = crate::io::path(path);
        let raws = read_cms(p).map_err(|e| e.to_string())?;
        let mut v = Vec::new();
        for raw in raws {
            let c = configure(&raw, Mode::Glocal, b).map_err(|e| e.to_string())?;
            v.push(Model {
                raw,
                c,
                cache: SearchCache::default(),
            });
        }
        let m = Arc::new(v);
        self.models.insert(key, m.clone());
        Ok(m)
    }

    /// cmsearch of the models of `cm_path` against the FASTA text `fasta`: from "Hit
    /// alignments:" to the start of the pipeline statistics, for each model.
    /// On failure, what Infernal's cmsearch would print on stderr.
    pub fn cmsearch(
        &mut self,
        cm_path: &[u8],
        c: &Cmd,
        fasta: &[u8],
        seq_path: &[u8],
    ) -> Result<B, B> {
        if let Some(m) = easel_fasta_error(fasta) {
            // cm_Fail("Parse failed (sequence file %s):\n%s\n", ...)
            return Err(cat(&[
                b"\nError: Parse failed (sequence file ",
                seq_path,
                b"):\n",
                &m,
                b"\n\n",
            ]));
        }
        let fail = |e: String| cat(&[b"\nError: ", e.as_bytes(), b"\n\n"]);
        let seqs = parse_fasta(fasta, Alphabet::Rna).map_err(fail)?;
        if seqs.is_empty() {
            return Err(cat(&[
                b"\nError: Sequence file ",
                seq_path,
                b" is empty or misformatted\n\n",
            ]));
        }
        let models = self.models(cm_path, c.opts.strategy).map_err(fail)?;
        let lens: Vec<usize> = seqs.iter().map(|s| s.dsq.len()).collect();
        let lay = Layout {
            textw: if c.notextw { 0 } else { 120 },
            show_acc: false,
        };
        let mut text = String::new();
        for m in models.iter() {
            let res = cmsearch_cached(&m.cache, &m.raw, &m.c, &seqs, &c.opts)
                .map_err(|e| fail(e.to_string()))?;
            report::hit_alignments(&mut text, &res, &res.ali, &seqs, &lens, lay);
            text.push_str("\n\nInternal CM pipeline statistics summary:\n");
        }
        Ok(text.into_bytes())
    }

    /// cmscan of the FASTA text `fasta` against the models of `db_path`: its `--tblout
    /// --fmt 2` data lines.
    /// On failure, what Infernal's cmscan would print on stderr.
    pub fn cmscan_tblout(
        &mut self,
        db_path: &[u8],
        c: &Cmd,
        fasta: &[u8],
        seq_path: &[u8],
    ) -> Result<B, B> {
        if let Some(m) = easel_fasta_error(fasta) {
            // esl_fatal("Parse failed (sequence file %s):\n%s\n", ...)
            return Err(cat(&[
                b"Parse failed (sequence file ",
                seq_path,
                b"):\n",
                &m,
                b"\n\n",
            ]));
        }
        let fail = |e: String| cat(&[b"\nError: ", e.as_bytes(), b"\n\n"]);
        let seqs = parse_fasta(fasta, Alphabet::Rna).map_err(fail)?;
        if seqs.is_empty() {
            return Err(cat(&[
                b"\nError: Sequence file ",
                seq_path,
                b" is empty or misformatted\n\n",
            ]));
        }
        let models = self.models(db_path, c.opts.strategy).map_err(fail)?;
        let targets: Vec<Target> = models
            .iter()
            .map(|m| Target {
                name: m.raw.name.clone(),
                acc: m.raw.acc.clone(),
                desc: m.raw.desc.clone(),
                clen: m.raw.clen,
                clan: None,
            })
            .collect();
        let nmodels = models.len() as i64;
        let glocal = c.opts.mode == Mode::Glocal;
        let opts_for = |sq: &Seq| {
            let n = sq.dsq.len() as i64;
            let mut o = c.opts.clone();
            o.z = Some(
                nmodels
                    * if !c.opts.bottom || !c.opts.top {
                        n
                    } else {
                        2 * n
                    },
            );
            o
        };
        // every sequence against every model, on the thread pool; then each sequence's hits in
        // order, as cmscan reports them
        let pairs: Vec<(usize, usize)> = (0..seqs.len())
            .flat_map(|q| (0..models.len()).map(move |m| (q, m)))
            .collect();
        let mut found = pairs
            .par_iter()
            .map(|&(q, mi)| {
                let m = &models[mi];
                cmsearch_cached(
                    &m.cache,
                    &m.raw,
                    &m.c,
                    std::slice::from_ref(&seqs[q]),
                    &opts_for(&seqs[q]),
                )
            })
            .collect::<Vec<_>>()
            .into_iter();
        let mut out = String::new();
        for (qi, sq) in seqs.iter().enumerate() {
            let o = opts_for(sq);
            let mut results = Vec::with_capacity(models.len());
            for _ in 0..models.len() {
                results.push(
                    found
                        .next()
                        .expect("one result a pair")
                        .map_err(|e| fail(e.to_string()))?,
                );
            }
            let n = sq.dsq.len() as i64;
            let (qh, _tot) = cmscan::collect(
                results,
                &targets,
                n,
                false,
                glocal,
                o.trunc || o.anytrunc,
                false,
            );
            cmscan::tabular2(&mut out, &sq.name, &qh, &targets, &[], qi == 0, false)
                .map_err(|e| fail(e.to_string()))?;
        }
        Ok(out.into_bytes())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Messages as Infernal 1.1.5 printed them in tRNAscan-SE runs (gaps and empty-name inputs).
    #[test]
    fn easel_fasta_errors() {
        assert_eq!(easel_fasta_error(b">a d\nACGU\nAC\n"), None);
        assert_eq!(
            easel_fasta_error(b">a\nACGT\nAC-G\n").unwrap(),
            b"Line 3: illegal character -"
        );
        assert_eq!(
            easel_fasta_error(b">a\nACGT\n>b x\nAC\n-G\n").unwrap(),
            b"Line 5: illegal character -"
        );
        assert_eq!(
            easel_fasta_error(b"> \nACGT\n").unwrap(),
            b"Line 1: no FASTA name found"
        );
        assert_eq!(
            easel_fasta_error(b">a\nAC\n>\nAC\n").unwrap(),
            b"Line 3: no FASTA name found"
        );
        assert_eq!(easel_fasta_error(b">a\nAC.GT*NRY\n"), None);
        assert_eq!(
            easel_fasta_error(b">a\nAC\xc3G\n").unwrap(),
            b"Line 2: non-ASCII character \xc3 in sequence"
        );
    }
}
