//! Traces to a text alignment, as `p7_tracealign_Seqs` (`tracealign.c`) builds it for
//! `hmmalign`: every consensus column kept (`p7_ALL_CONSENSUS_COLS`), optionally without the
//! unaligned tails (`--trim`), with `#=GC RF`, `#=GC MM` (when the model has an MM line),
//! `#=GR PP` and `#=GC PP_cons`, and the inserts between two match columns split half left,
//! half right (the N-terminal ones right-justified).

use crate::alphabet::Alphabet;
use crate::trace::{St, Trace};

/// An alignment in text mode (`ESL_MSA` without an alphabet), as Easel's writers see it.
#[derive(Clone, Debug, Default)]
pub struct TextMsa {
    pub names: Vec<String>,
    /// Descriptions (`#=GS name DE`); `None` where the sequence has none.
    pub descs: Vec<Option<String>>,
    /// Aligned rows, each `alen` bytes.
    pub aseq: Vec<Vec<u8>>,
    /// Posterior probability rows (`#=GR PP`).
    pub pp: Vec<Vec<u8>>,
    pub pp_cons: Vec<u8>,
    pub rf: Vec<u8>,
    pub mm: Option<Vec<u8>>,
    pub alen: usize,
}

/// One sequence to align: its name, description (empty if none) and digital residues.
pub struct Row<'a> {
    pub name: &'a str,
    pub desc: &'a str,
    pub dsq: &'a [u8],
}

/// `p7_alidisplay_EncodePostProb`: one character for a posterior probability.
pub fn encode_pp(p: f32) -> u8 {
    let x = p as f64 + 0.05;
    if x >= 1.0 {
        b'*'
    } else {
        // C's (char) conversion truncates toward zero; x * 10 is in [0.5, 10)
        (x * 10.0) as u8 + b'0'
    }
}

/// `map_new_msa`: the widest insert of each node (`inscount[0..=M]`) and each node's column
/// (`matmap[1..=M]`, 1-based), and the alignment length. Every node has a column.
fn map_new_msa(trs: &[Trace], m: usize, trim: bool) -> (Vec<usize>, Vec<usize>, usize) {
    let mut inscount = vec![0usize; m + 1];
    let mut insnum = vec![0usize; m + 1];
    for tr in trs {
        insnum.fill(0);
        for z in 1..tr.len() {
            match tr.st[z] {
                St::I => insnum[tr.k[z] as usize] += 1,
                St::N if tr.st[z - 1] == St::N => insnum[0] += 1,
                St::C if tr.st[z - 1] == St::C => insnum[m] += 1,
                St::J => panic!("J state unsupported"),
                _ => {}
            }
        }
        for k in 0..=m {
            inscount[k] = inscount[k].max(insnum[k]);
        }
    }
    if trim {
        inscount[0] = 0;
        inscount[m] = 0;
    }
    let mut matmap = vec![0usize; m + 1];
    let mut alen = inscount[0];
    for k in 1..=m {
        matmap[k] = alen + 1;
        alen += 1 + inscount[k];
    }
    (inscount, matmap, alen)
}

/// The alignment of `rows` by their traces `trs` (one each, from the same model of `m` nodes;
/// an empty trace for an empty sequence), in `abc`. `mm` is the model's MM line (1..=M), if
/// it has one.
pub fn build(
    rows: &[Row],
    trs: &[Trace],
    m: usize,
    abc: Alphabet,
    mm: Option<&[u8]>,
    trim: bool,
) -> TextMsa {
    assert_eq!(rows.len(), trs.len());
    let (inscount, matmap, alen) = map_new_msa(trs, m, trim);
    let sym = abc.symbols();
    let mut msa = TextMsa {
        alen,
        ..Default::default()
    };

    // make_text_msa
    for (row, tr) in rows.iter().zip(trs) {
        let mut a = vec![b'.'; alen];
        for k in 1..=m {
            a[matmap[k] - 1] = b'-';
        }
        let res = |z: usize| sym[row.dsq[tr.i[z] as usize - 1] as usize];
        let mut apos = 0usize;
        for z in 0..tr.len() {
            let k = tr.k[z] as usize;
            match tr.st[z] {
                St::M => {
                    a[matmap[k] - 1] = res(z).to_ascii_uppercase();
                    apos = matmap[k];
                }
                St::D => {
                    a[matmap[k] - 1] = b'-';
                    apos = matmap[k];
                }
                St::I => {
                    if !trim || (k != 0 && k != m) {
                        a[apos] = res(z).to_ascii_lowercase();
                        apos += 1;
                    }
                }
                St::N | St::C => {
                    if !trim && tr.i[z] > 0 {
                        a[apos] = res(z).to_ascii_lowercase();
                        apos += 1;
                    }
                }
                St::E => apos = matmap[m],
                _ => {}
            }
        }
        msa.aseq.push(a);
    }

    // annotate_rf: every node has a column
    msa.rf = vec![b'.'; alen];
    for k in 1..=m {
        msa.rf[matmap[k] - 1] = b'x';
    }

    // annotate_mm: nodes 1..M-1 only (HMMER's loop runs k = 0..M-1, and node 0 has no column)
    if let Some(mmline) = mm {
        let mut v = vec![b'.'; alen];
        for k in 1..m {
            v[matmap[k] - 1] = mmline[k];
        }
        msa.mm = Some(v);
    }

    // annotate_posterior_probability
    let mut totp = vec![0f64; alen];
    let mut nuse = vec![0u32; alen];
    for tr in trs {
        let mut p = vec![b'.'; alen];
        let mut apos = 0usize;
        for z in 0..tr.len() {
            let k = tr.k[z] as usize;
            match tr.st[z] {
                St::M => {
                    let c = matmap[k] - 1;
                    p[c] = encode_pp(tr.pp[z]);
                    totp[c] += tr.pp[z] as f64;
                    nuse[c] += 1;
                    apos = matmap[k];
                }
                St::D => apos = matmap[k],
                St::I => {
                    if !trim || (k != 0 && k != m) {
                        p[apos] = encode_pp(tr.pp[z]);
                        apos += 1;
                    }
                }
                St::N | St::C => {
                    if !trim && tr.i[z] > 0 {
                        p[apos] = encode_pp(tr.pp[z]);
                        apos += 1;
                    }
                }
                St::E => apos = matmap[m],
                _ => {}
            }
        }
        msa.pp.push(p);
    }
    msa.pp_cons = (0..alen)
        .map(|c| {
            if nuse[c] > 0 {
                encode_pp((totp[c] / nuse[c] as f64) as f32)
            } else {
                b'.'
            }
        })
        .collect();

    // rejustify_insertions_text
    let inmap = abc.inmap();
    let is_residue = |c: u8| abc.is_residue(inmap[c as usize]);
    let is_gap = |c: u8| inmap[c as usize] as usize == abc.k();
    for (a, p) in msa.aseq.iter_mut().zip(msa.pp.iter_mut()) {
        for k in 0..m {
            if inscount[k] <= 1 {
                continue;
            }
            // every node has a column, so the insert region of node k is
            // matmap[k] .. matmap[k+1]-1 (0-based, exclusive end)
            let (lo, hi) = (matmap[k], matmap[k + 1] - 1);
            let mut nins = a[lo..hi].iter().filter(|&&c| is_residue(c)).count();
            if k == 0 {
                nins = 0; // N-terminal inserts right-justified
            } else {
                nins /= 2; // half left-justified
            }
            let stop = lo + nins;
            let (mut opos, mut npos) = (hi as isize - 1, hi as isize - 1);
            while opos >= stop as isize {
                let o = opos as usize;
                if is_gap(a[o]) {
                    opos -= 1;
                } else {
                    a[npos as usize] = a[o];
                    p[npos as usize] = p[o];
                    npos -= 1;
                    opos -= 1;
                }
            }
            while npos >= stop as isize {
                a[npos as usize] = b'.';
                p[npos as usize] = b'.';
                npos -= 1;
            }
        }
    }

    for row in rows {
        msa.names.push(row.name.to_string());
        msa.descs
            .push((!row.desc.is_empty()).then(|| row.desc.to_string()));
    }
    msa
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pp_encoding_as_hmmer() {
        assert_eq!(encode_pp(0.0), b'0');
        assert_eq!(encode_pp(0.049), b'0');
        assert_eq!(encode_pp(0.05), b'1');
        assert_eq!(encode_pp(0.94), b'9');
        // 0.95f32 is just below 0.95: '9', as HMMER gives
        assert_eq!(encode_pp(0.95), b'9');
        assert_eq!(encode_pp(0.951), b'*');
        assert_eq!(encode_pp(1.0), b'*');
    }
}
