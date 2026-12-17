//! Dump format shared by `examples/cmdump_hb.rs` and `tests/cm_hb_ref.rs`; the C side is
//! `dev/ref/cmref_hb.c`, whose header describes the commands.

#![allow(
    dead_code,
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::explicit_counter_loop
)]

use std::fmt::Write;

use mmhm::Alphabet;
use mmhm::cm::Configured;
use mmhm::cm::cp9::Cp9;
use mmhm::cm::hmmband::{BandWork, Bands, iterate_seq2bands_pass, mxsize_limit_from_w};
use mmhm::cm::trunc::{TrPenalties, cp9_for_pass, pass};

fn ws(it: impl Iterator<Item = u64>) -> u64 {
    let mut n = 0u64;
    let mut h = 0u64;
    for b in it {
        h = h.wrapping_add(b.wrapping_mul(2 * n + 1));
        n += 1;
    }
    h
}

fn join<T: std::fmt::Display>(it: impl Iterator<Item = T>, sep: &str) -> String {
    it.map(|x| x.to_string()).collect::<Vec<_>>().join(sep)
}

fn hex(it: impl Iterator<Item = f32>) -> String {
    it.map(|x| format!("{:08x}", x.to_bits()))
        .collect::<Vec<_>>()
        .join(",")
}

/// `cmref_hb cp9`.
pub fn cp9(c: &Configured, h: &Cp9) -> String {
    let mut out = String::new();
    let flags = (h.local_begin as u32) << 2 | (h.local_end as u32) << 3 | (h.el as u32) << 4;
    writeln!(
        out,
        "cp9\t{}\tM={}\tflags={flags:x}\tel_self={:08x}\tel_selfsc={}\tnull={}",
        c.cm.name,
        h.m,
        h.el_self.to_bits(),
        h.el_selfsc,
        hex(h.null.iter().copied())
    )
    .unwrap();
    for k in 0..=h.m {
        let z = |x: f32| if k == 0 { 0.0 } else { x };
        write!(out, "k\t{k}\tt={}", hex(h.t[k].iter().copied())).unwrap();
        write!(out, "\tmat={}", hex(h.mat[k].iter().map(|&x| z(x)))).unwrap();
        write!(out, "\tins={}", hex(h.ins[k].iter().copied())).unwrap();
        write!(
            out,
            "\tbegin={:08x}\tend={:08x}",
            z(h.begin[k]).to_bits(),
            z(h.end[k]).to_bits()
        )
        .unwrap();
        write!(
            out,
            "\thas_el={}\tel_from={}",
            h.has_el[k] as i32,
            join(h.el_from_idx[k].iter(), ",")
        )
        .unwrap();
        let msc: Vec<i32> = if k == 0 {
            vec![0; h.msc[0].len()]
        } else {
            h.msc[k].to_vec()
        };
        write!(out, "\tmsc={}", join(msc.iter(), ",")).unwrap();
        write!(out, "\tisc={}", join(h.isc[k].iter(), ",")).unwrap();
        write!(out, "\totsc={}", join(h.otsc[k].iter(), ",")).unwrap();
        let mp = &h.map.hns2cs[k];
        writeln!(
            out,
            "\tmap={},{};{},{};{},{}",
            mp[0][0], mp[0][1], mp[1][0], mp[1][1], mp[2][0], mp[2][1]
        )
        .unwrap();
    }
    writeln!(
        out,
        "k\t{}\tel_from={}",
        h.m + 1,
        join(h.el_from_idx[h.m + 1].iter(), ",")
    )
    .unwrap();
    out
}

fn dump_bands(out: &mut String, tag: &str, b: &Bands, p: usize) {
    for k in 0..=b.hmm_m {
        writeln!(
            out,
            "{tag}\tpn\t{k}\t{},{}\t{},{}\t{},{}",
            b.pn_min_m[k],
            b.pn_max_m[k],
            b.pn_min_i[k],
            b.pn_max_i[k],
            b.pn_min_d[k],
            b.pn_max_d[k]
        )
        .unwrap();
    }
    for v in 0..b.cm_m {
        let h = ws(b.hdmin[v]
            .iter()
            .zip(&b.hdmax[v])
            .flat_map(|(&n, &x)| [n as u32 as u64, x as u32 as u64]));
        writeln!(
            out,
            "{tag}\tst\t{v}\t{},{}\t{},{}\t{h:016x}",
            b.imin[v], b.imax[v], b.jmin[v], b.jmax[v]
        )
        .unwrap();
    }
    if p != pass::STD_ANY {
        let flags: String = (0..=b.cm_m)
            .map(|v| {
                let f = b.jvalid[v] as u8
                    | (b.lvalid[v] as u8) << 1
                    | (b.rvalid[v] as u8) << 2
                    | (b.tvalid[v] as u8) << 3;
                char::from_digit(f as u32, 16).unwrap()
            })
            .collect();
        writeln!(
            out,
            "{tag}\ttr\t{:08x},{:08x}\t{},{},{},{}\t{},{}\t{},{}\t{flags}",
            b.thresh1.to_bits(),
            b.thresh2.to_bits(),
            b.sp1,
            b.sp2,
            b.ep1,
            b.ep2,
            b.rmarg_imin,
            b.rmarg_imax,
            b.lmarg_jmin,
            b.lmarg_jmax
        )
        .unwrap();
    }
}

/// Options of `cmref_hb bands|scan|align`.
#[derive(Clone, Copy, Debug)]
pub struct Opts {
    pub tau: f64,
    pub win: usize,
    pub inside: bool,
    pub null3: bool,
    pub cutoff: f32,
    /// Alignment size limit in Mb (`--amx`; 0: the limit from W).
    pub amx: f32,
    /// Pipeline pass (`--pass`; 1 the standard pass, 2-5 truncated).
    pub pass: usize,
}

/// The envelopes of a strand of length `n`: the whole strand, or windows of `win` every
/// `(win+1)/2`.
fn envelopes(n: usize, win: usize) -> Vec<(usize, usize)> {
    if win == 0 {
        return vec![(1, n)];
    }
    let mut v = Vec::new();
    let mut st = 1;
    while st <= n {
        let en = (st + win - 1).min(n);
        v.push((st, en));
        if en == n {
            break;
        }
        st += win.div_ceil(2);
    }
    v
}

/// The model's truncated pass data: its penalties and CP9s (`[Lcp9, Rcp9, Tcp9]`).
pub struct Trunc {
    pub trp: TrPenalties,
    pub cp9s: [Cp9; 3],
}

/// `cmref_hb bands`, `scan` or `align` (`cmd` 'b', 's' or 'a').
pub fn run(
    c: &Configured,
    h: &Cp9,
    tr: &Trunc,
    seqs: &[mmhm::seqfile::Seq],
    cmd: char,
    o: &Opts,
    out: &mut String,
) {
    let mut work = BandWork::default();
    let mut b = Bands::new(h.m, c.cm.m);
    let mxsize = mxsize_limit_from_w(c.w);
    for sq in seqs {
        let rc: Vec<u8> = sq
            .dsq
            .iter()
            .rev()
            .map(|&x| Alphabet::Rna.complement(x).unwrap())
            .collect();
        for (strand, dsq) in [('+', &sq.dsq), ('-', &rc)] {
            if dsq.is_empty() {
                continue;
            }
            for (st, en) in envelopes(dsq.len(), o.win) {
                let tag = format!("{}\t{}\t{strand}\t{st}\t{en}", c.cm.name, sq.name);
                let hp = cp9_for_pass(h, &tr.cp9s, o.pass);
                let r = iterate_seq2bands_pass(
                    c, hp, dsq, st, en, o.pass, o.tau, 0.05, mxsize, true, &mut b, &mut work,
                );
                let (status, mb) = match r {
                    Ok(mb) => (0, mb),
                    Err(e) => (16, e.mb),
                };
                writeln!(
                    out,
                    "env\t{tag}\t{status}\t{:08x}\t{:08x}\t{:016x}",
                    mb.to_bits(),
                    mxsize.to_bits(),
                    b.tau.to_bits()
                )
                .unwrap();
                if status != 0 {
                    continue;
                }
                if cmd == 'b' {
                    dump_bands(out, &tag, &b, o.pass);
                    continue;
                }
                if o.pass != pass::STD_ANY {
                    tr_scan_env(c, tr, dsq, st, en, &b, cmd, o, mxsize, &tag, out);
                } else {
                    scan_env(c, dsq, st, en, &b, cmd, o, mxsize, &tag, out);
                }
            }
        }
    }
}

/// The scan of one envelope (and, for `align`, its hits' alignments).
fn scan_env(
    c: &Configured,
    dsq: &[u8],
    st: usize,
    en: usize,
    b: &Bands,
    cmd: char,
    o: &Opts,
    mxsize: f32,
    tag: &str,
    out: &mut String,
) {
    use mmhm::cm::scan_hb::{HbMx, cyk_scan_hb, inside_scan_hb};
    let mut mx = HbMx::default();
    let (i0, j0) = (st as i64, en as i64);
    let r = if cmd == 'a' || o.inside {
        inside_scan_hb(c, b, &mut mx, dsq, i0, j0, o.cutoff, o.null3, 0.0)
    } else {
        cyk_scan_hb(c, b, &mut mx, dsq, i0, j0, o.cutoff, o.null3, 0.0)
    };
    let (ei, ej) = r.env.unwrap_or((-1, -1));
    writeln!(
        out,
        "scan\t{tag}\t{:08x}\t{ei}\t{ej}",
        r.scan.best.to_bits()
    )
    .unwrap();
    for h in &r.scan.hits {
        writeln!(
            out,
            "hit\t{tag}\t{}\t{}\t{}\t{:08x}\t{:.4}",
            h.start,
            h.stop,
            h.root,
            h.score.to_bits(),
            h.score
        )
        .unwrap();
    }
    if cmd == 'a' {
        let amx = if o.amx > 0.0 { o.amx } else { mxsize };
        align_hits(c, dsq, b, &r.scan.hits, amx, tag, out);
    }
}

/// The truncated scan of one envelope (and, for `align`, its hits' alignments).
fn tr_scan_env(
    c: &Configured,
    tr: &Trunc,
    dsq: &[u8],
    st: usize,
    en: usize,
    b: &Bands,
    cmd: char,
    o: &Opts,
    mxsize: f32,
    tag: &str,
    out: &mut String,
) {
    use mmhm::cm::scan_trhb::{TrHbMx, ftr_inside_scan_hb, tr_cyk_scan_hb};
    // DEV OPTION: MMHM_TR_HITS=FILE takes this envelope's `scan` and `hit` lines from FILE (a
    // `cmref_hb align` output for the same arguments) instead of scanning, prints them as
    // they are and aligns those hits: the truncated alignment tested on Infernal's hits.
    if let Some(lines) = tr_hits_from_env(tag) {
        let mut hits = Vec::new();
        for line in lines {
            writeln!(out, "{line}").unwrap();
            if line.starts_with("hit\t") {
                let f: Vec<&str> = line.split('\t').collect();
                let n = f.len();
                hits.push(mmhm::cm::scan::ScanHit {
                    start: f[n - 6].parse().unwrap(),
                    stop: f[n - 5].parse().unwrap(),
                    root: f[n - 4].parse().unwrap(),
                    score: f32::from_bits(u32::from_str_radix(f[n - 3], 16).unwrap()),
                    mode: f[n - 1].parse().unwrap(),
                });
            }
        }
        if cmd == 'a' {
            let amx = if o.amx > 0.0 { o.amx } else { mxsize };
            tr_align_hits(c, tr, dsq, b, &hits, amx, o.pass, tag, out);
        }
        return;
    }
    let mut mx = TrHbMx::default();
    let (i0, j0) = (st as i64, en as i64);
    let r = if cmd == 'a' || o.inside {
        ftr_inside_scan_hb(
            c, &tr.trp, b, &mut mx, o.pass, dsq, i0, j0, o.cutoff, o.null3, 0.0,
        )
    } else {
        tr_cyk_scan_hb(
            c, &tr.trp, b, &mut mx, o.pass, dsq, i0, j0, o.cutoff, o.null3, 0.0,
        )
    };
    let (ei, ej) = r.env.unwrap_or((-1, -1));
    writeln!(
        out,
        "scan\t{tag}\t{:08x}\t{ei}\t{ej}\t{}",
        r.scan.best.to_bits(),
        r.mode
    )
    .unwrap();
    for h in &r.scan.hits {
        writeln!(
            out,
            "hit\t{tag}\t{}\t{}\t{}\t{:08x}\t{:.4}\t{}",
            h.start,
            h.stop,
            h.root,
            h.score.to_bits(),
            h.score,
            h.mode
        )
        .unwrap();
    }
    if cmd == 'a' {
        let amx = if o.amx > 0.0 { o.amx } else { mxsize };
        tr_align_hits(c, tr, dsq, b, &r.scan.hits, amx, o.pass, tag, out);
    }
}

/// The `scan` and `hit` lines of envelope `tag` in the file named by `MMHM_TR_HITS`, if set
/// (read once).
fn tr_hits_from_env(tag: &str) -> Option<&'static [String]> {
    use std::collections::HashMap;
    use std::sync::OnceLock;
    static LINES: OnceLock<Option<HashMap<String, Vec<String>>>> = OnceLock::new();
    let map = LINES.get_or_init(|| {
        let path = std::env::var("MMHM_TR_HITS").ok()?;
        let text = std::fs::read_to_string(&path).expect("MMHM_TR_HITS: cannot read the file");
        let mut map: HashMap<String, Vec<String>> = HashMap::new();
        for line in text.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            if (f[0] == "scan" || f[0] == "hit") && f.len() > 6 {
                map.entry(f[1..6].join("\t"))
                    .or_default()
                    .push(line.to_string());
            }
        }
        Some(map)
    });
    let map = map.as_ref()?;
    Some(map.get(tag).map_or(&[][..], |v| v.as_slice()))
}

/// [`align_hits`] for truncated hits: `pli_align_hit()` with `cm_TrAlignHB()`; the line ends
/// with the alignment's mode.
fn tr_align_hits(
    c: &Configured,
    tr: &Trunc,
    dsq: &[u8],
    b: &Bands,
    hits: &[mmhm::cm::scan::ScanHit],
    mxsize: f32,
    p: usize,
    tag: &str,
    out: &mut String,
) {
    use mmhm::cm::align_trhb::{TrAlignWork, tr_align_hit};
    let mut work = TrAlignWork::default();
    for h in hits {
        let (a, mode) = match tr_align_hit(
            c, &tr.trp, b, dsq, h.start, h.stop, h.mode, p, mxsize, &mut work,
        ) {
            Ok(a) => a,
            Err(e) => {
                writeln!(
                    out,
                    "toobig\t{tag}\t{}\t{}\t{:08x}",
                    h.start,
                    h.stop,
                    e.mb.to_bits()
                )
                .unwrap();
                continue;
            }
        };
        let pp = a
            .ppstr
            .as_ref()
            .map_or("-".to_string(), |p| String::from_utf8_lossy(p).into_owned());
        writeln!(
            out,
            "aln\t{tag}\t{}\t{}\t{}\t{:08x}\t{:08x}\t{:08x}\t{pp}\t{mode}",
            h.start,
            h.stop,
            a.optacc as i32,
            a.sc.to_bits(),
            a.avgpp.to_bits(),
            a.mb.to_bits()
        )
        .unwrap();
        print_tree(&a.tr, out);
    }
}

fn print_tree(t: &mmhm::cm::parsetree::Parsetree, out: &mut String) {
    write!(out, "tr\t{}", t.n()).unwrap();
    for x in 0..t.n() {
        write!(
            out,
            "\t{},{},{},{},{},{},{}",
            t.emitl[x], t.emitr[x], t.state[x], t.nxtl[x], t.nxtr[x], t.prv[x], t.mode[x]
        )
        .unwrap();
    }
    out.push('\n');
}

/// Each hit aligned as `pli_align_hit()` does: its score, average PP, matrix size, PP string
/// and parse tree.
fn align_hits(
    c: &Configured,
    dsq: &[u8],
    b: &Bands,
    hits: &[mmhm::cm::scan::ScanHit],
    mxsize: f32,
    tag: &str,
    out: &mut String,
) {
    use mmhm::cm::align_hb::{AlignWork, align_hit};
    let mut work = AlignWork::default();
    for h in hits {
        let a = match align_hit(c, b, dsq, h.start, h.stop, mxsize, &mut work) {
            Ok(a) => a,
            Err(e) => {
                writeln!(
                    out,
                    "toobig\t{tag}\t{}\t{}\t{:08x}",
                    h.start,
                    h.stop,
                    e.mb.to_bits()
                )
                .unwrap();
                continue;
            }
        };
        let pp = a
            .ppstr
            .as_ref()
            .map_or("-".to_string(), |p| String::from_utf8_lossy(p).into_owned());
        writeln!(
            out,
            "aln\t{tag}\t{}\t{}\t{}\t{:08x}\t{:08x}\t{:08x}\t{pp}",
            h.start,
            h.stop,
            a.optacc as i32,
            a.sc.to_bits(),
            a.avgpp.to_bits(),
            a.mb.to_bits()
        )
        .unwrap();
        print_tree(&a.tr, out);
    }
}

/// Parses `cmref_hb`'s options (those before the files): -g, --tau, --win, --inside,
/// --null3, -T, --amx. Returns (glocal, options).
pub fn parse_opts(opts: &[String]) -> Result<(bool, Opts), String> {
    let mut glocal = false;
    let mut o = Opts {
        tau: 5e-6,
        win: 0,
        inside: false,
        null3: false,
        cutoff: 0.0,
        amx: 0.0,
        pass: 1,
    };
    let mut i = 0;
    let num = |i: usize| -> Result<&str, String> {
        opts.get(i + 1)
            .map(|s| s.as_str())
            .ok_or(format!("{} needs a value", opts[i]))
    };
    while i < opts.len() {
        match opts[i].as_str() {
            "-g" => glocal = true,
            "--inside" => o.inside = true,
            "--null3" => o.null3 = true,
            "--tau" => o.tau = num(i)?.parse().map_err(|e| format!("--tau: {e}"))?,
            "--win" => o.win = num(i)?.parse().map_err(|e| format!("--win: {e}"))?,
            "-T" => o.cutoff = num(i)?.parse().map_err(|e| format!("-T: {e}"))?,
            "--amx" => o.amx = num(i)?.parse().map_err(|e| format!("--amx: {e}"))?,
            "--pass" => {
                o.pass = num(i)?.parse().map_err(|e| format!("--pass: {e}"))?;
                if !(1..=5).contains(&o.pass) {
                    return Err("--pass must be 1-5".into());
                }
            }
            a => return Err(format!("unknown option {a}")),
        }
        if matches!(
            opts[i].as_str(),
            "--tau" | "--win" | "-T" | "--amx" | "--pass"
        ) {
            i += 1;
        }
        i += 1;
    }
    Ok((glocal, o))
}

/// The whole `cmref_hb` dump: `cmd` 'c' (cp9; `seqfile` unused), 'b', 's' or 'a' for every
/// model in `cmfile`, configured as cmsearch does (local unless `glocal`).
pub fn dump(
    cmd: char,
    glocal: bool,
    o: &Opts,
    cmfile: &std::path::Path,
    seqfile: Option<&std::path::Path>,
) -> Result<String, Box<dyn std::error::Error>> {
    use mmhm::cm::{CmReader, Mode, config::configure};
    let mode = if glocal { Mode::Glocal } else { Mode::Local };
    let mut r = CmReader::open(cmfile)?;
    let seqs = match seqfile {
        Some(p) if cmd != 'c' => {
            mmhm::seqfile::read_fasta(p.to_str().ok_or("path")?, Alphabet::Rna)?
        }
        _ => Vec::new(),
    };
    let mut out = String::new();
    while let Some(cm) = r.read()? {
        let c = configure(&cm, mode, Some((1e-7, 1e-15)))?;
        let h = Cp9::for_model(&cm, &c);
        if cmd == 'c' {
            out.push_str(&cp9(&c, &h));
            if o.pass != pass::STD_ANY {
                for t in &Cp9::truncated(&cm, &c) {
                    out.push_str(&cp9(&c, t));
                }
                let trp = TrPenalties::new(&cm);
                for idx in 0..3 {
                    for v in 0..c.cm.m {
                        writeln!(
                            out,
                            "trp\t{idx}\t{v}\t{:08x}\t{:08x}",
                            trp.g[idx][v].to_bits(),
                            trp.l[idx][v].to_bits()
                        )
                        .unwrap();
                    }
                }
            }
        } else {
            let tr = Trunc {
                trp: TrPenalties::new(&cm),
                cp9s: Cp9::truncated(&cm, &c),
            };
            run(&c, &h, &tr, &seqs, cmd, o, &mut out);
        }
    }
    Ok(out)
}
