//! Dump of cmsearch's HMM filter stages, shared by `examples/cmp7dump.rs` and
//! `tests/cm_p7_ref.rs`. The C side is Infernal 1.1.5 patched by `dev/ref/infernal_dump.patch`
//! (built by `dev/ref/build_p7ref.sh`), run as `MM_P7DUMP=FILE cmsearch_dump --cpu 0 --notrunc`;
//! both print the same lines, floats as C's `%a`, so the files compare with `cmp`.
//!
//! Per model `TH` (search space, maxW, W, the filter switches and thresholds); per strand of
//! each sequence window `SQ`, then `W` for each window after SSV (stages passed, null, Viterbi,
//! Forward and bias filter scores), `AF` (counters after the local stages), `MW` for each
//! merged window; if there are any, per merged window `GF` (glocal Forward), `GB` (its bias
//! filter), `DD` (Backward score and the envelope definition's counters), `DM` per envelope,
//! `EN` per envelope kept, and `AE` (counters after envelope definition).

#![allow(dead_code)]

use std::fmt::Write;

use mmhm::alphabet::Alphabet;
use mmhm::cm::p7filter::{Counts, Detail, Overrides, P7Filter, Pipeline, Thresholds};
use mmhm::cm::{CmReader, Mode, config::configure};
use mmhm::seqfile::read_fasta;

/// C's `printf("%a")` of a double (glibc: shortest hex digits, `nan`, `inf`).
pub fn hexa(x: f64) -> String {
    if x.is_nan() {
        return if x.is_sign_negative() { "-nan" } else { "nan" }.into();
    }
    let sign = if x.is_sign_negative() { "-" } else { "" };
    if x.is_infinite() {
        return format!("{sign}inf");
    }
    if x == 0.0 {
        return format!("{sign}0x0p+0");
    }
    let b = x.to_bits();
    let e = ((b >> 52) & 0x7ff) as i64;
    let m = b & ((1u64 << 52) - 1);
    let (lead, exp) = if e == 0 { (0, -1022) } else { (1, e - 1023) };
    let mut digits = format!("{m:013x}");
    while digits.ends_with('0') {
        digits.pop();
    }
    let frac = if digits.is_empty() {
        String::new()
    } else {
        format!(".{digits}")
    };
    let es = if exp >= 0 { "+" } else { "-" };
    format!("{sign}0x{lead}{frac}p{es}{}", exp.abs())
}

fn hf(x: f32) -> String {
    hexa(x as f64)
}

fn ho(x: Option<f32>) -> String {
    x.map_or_else(|| "nan".into(), hf)
}

fn acct(out: &mut String, tag: &str, c: &Counts) {
    out.push_str(tag);
    for v in c.as_array() {
        write!(out, "\t{v}").unwrap();
    }
    out.push('\n');
}

/// Options of the dump, as cmsearch's.
#[derive(Clone, Debug, Default)]
pub struct DumpOpts {
    /// `-Z`, in Mb.
    pub z: Option<f64>,
    /// `--FZ`, in Mb.
    pub fz: Option<f64>,
    pub mid: bool,
    /// `--Fmid` (default 0.02).
    pub fmid: Option<f64>,
    pub rfam: bool,
    pub max: bool,
    pub nohmm: bool,
    pub ov: Overrides,
}

impl DumpOpts {
    /// Parses cmsearch's options for the thresholds: `-Z X`, `--FZ X`, `--mid`, `--Fmid X`,
    /// `--rfam`, `--max`, `--nohmm`, `--F1 X` ... `--F6 X`, `--noF1` ... `--noF6`, `--doF1b`,
    /// `--noF2b`, `--noF3b`, `--noF4b`, `--doF5b`.
    pub fn parse(args: &[String]) -> Result<DumpOpts, String> {
        let mut o = DumpOpts::default();
        let mut i = 0;
        while i < args.len() {
            let a = args[i].as_str();
            let flag = match a {
                "--mid" => &mut o.mid,
                "--rfam" => &mut o.rfam,
                "--max" => &mut o.max,
                "--nohmm" => &mut o.nohmm,
                "--noF1" => &mut o.ov.no_f1,
                "--noF2" => &mut o.ov.no_f2,
                "--noF3" => &mut o.ov.no_f3,
                "--noF4" => &mut o.ov.no_f4,
                "--noF6" => &mut o.ov.no_f6,
                "--doF1b" => &mut o.ov.do_f1b,
                "--noF2b" => &mut o.ov.no_f2b,
                "--noF3b" => &mut o.ov.no_f3b,
                "--noF4b" => &mut o.ov.no_f4b,
                "--doF5b" => &mut o.ov.do_f5b,
                _ => {
                    let v = args
                        .get(i + 1)
                        .ok_or(format!("{a} needs a value"))?
                        .parse::<f64>()
                        .map_err(|e| format!("{a}: {e}"))?;
                    let slot = match a {
                        "-Z" => &mut o.z,
                        "--FZ" => &mut o.fz,
                        "--Fmid" => &mut o.fmid,
                        "--F1" => &mut o.ov.f1,
                        "--F1b" => &mut o.ov.f1b,
                        "--F2" => &mut o.ov.f2,
                        "--F2b" => &mut o.ov.f2b,
                        "--F3" => &mut o.ov.f3,
                        "--F3b" => &mut o.ov.f3b,
                        "--F4" => &mut o.ov.f4,
                        "--F4b" => &mut o.ov.f4b,
                        "--F5" => &mut o.ov.f5,
                        "--F5b" => &mut o.ov.f5b,
                        "--F6" => &mut o.ov.f6,
                        _ => return Err(format!("unknown option {a}")),
                    };
                    *slot = Some(v);
                    i += 2;
                    continue;
                }
            };
            *flag = true;
            i += 1;
        }
        Ok(o)
    }
}

/// cmsearch's sequence windows (`esl_sqio_ReadWindow(dbfp, maxW, 100000, sq)`): 1-based start
/// and end of each window of a sequence of length `l`.
fn read_windows(l: usize, max_w: usize) -> Vec<(usize, usize)> {
    const WINDOW: usize = 100_000;
    let mut v = Vec::new();
    let (mut end, mut prev_n) = (0usize, 0usize);
    while end < l {
        let ctx = if end == 0 { 0 } else { max_w.min(prev_n) };
        let read = WINDOW.min(l - end);
        let start = end - ctx + 1;
        end += read;
        prev_n = ctx + read;
        v.push((start, end));
    }
    v
}

/// The dump of every model of `cm_path` against every sequence of `seq_path`.
pub fn dump(
    cm_path: &str,
    seq_path: &str,
    o: &DumpOpts,
) -> Result<String, Box<dyn std::error::Error>> {
    let seqs = read_fasta(seq_path, Alphabet::Rna)?;
    let nres: i64 = seqs.iter().map(|s| s.dsq.len() as i64).sum();
    let z = match o.z {
        Some(x) => (x * 1_000_000.0) as i64,
        None => nres * 2,
    };
    let pipeline = if o.max {
        Pipeline::Max
    } else if o.nohmm {
        Pipeline::NoHmm
    } else if o.rfam {
        Pipeline::Rfam
    } else if o.mid {
        Pipeline::Mid(o.fmid.unwrap_or(0.02))
    } else {
        Pipeline::Default
    };
    let th = Thresholds::new(pipeline, z, o.fz, &o.ov);
    let mut out = String::new();
    let mut r = CmReader::open(cm_path)?;
    while let Some(cm) = r.read()? {
        let c = configure(&cm, Mode::Local, Some((1e-7, 1e-15)))?;
        let f = P7Filter::new(&c.cm, c.w, th)?;
        let t = &f.th;
        let b = |x: bool| if x { '1' } else { '0' };
        writeln!(
            out,
            "TH\t{z}.0\t{}\t{}\t{}{}{}{}{}{}{}{}{}{}{}\t{}",
            f.max_w,
            f.cm_w,
            b(t.do_msv),
            b(t.do_msvbias),
            b(t.do_vit),
            b(t.do_vitbias),
            b(t.do_fwd),
            b(t.do_fwdbias),
            b(t.do_gfwd),
            b(t.do_gfwdbias),
            b(t.do_edef),
            b(t.do_edefbias),
            b(t.do_fcyk),
            [
                t.f1, t.f1b, t.f2, t.f2b, t.f3, t.f3b, t.f4, t.f4b, t.f5, t.f5b, t.f6
            ]
            .map(hexa)
            .join("\t")
        )?;
        let mut ws = f.work();
        let mut counts = Counts::default();
        let abc = Alphabet::Rna;
        for s in &seqs {
            for (start, end) in read_windows(s.dsq.len(), f.max_w) {
                let top = &s.dsq[start - 1..end];
                let rc: Vec<u8> = top
                    .iter()
                    .rev()
                    .map(|&x| abc.complement(x).unwrap())
                    .collect();
                for (in_rc, w) in [(false, top), (true, &rc[..])] {
                    let (a, z) = if in_rc { (end, start) } else { (start, end) };
                    writeln!(
                        out,
                        "SQ\t{}\t{a}\t{z}\t{}\t{}",
                        s.name,
                        w.len(),
                        in_rc as u8
                    )?;
                    if !t.do_edef {
                        continue;
                    }
                    let mut d = Detail::default();
                    f.envelopes(&mut ws, w, &mut counts, Some(&mut d))?;
                    for (i, x) in d.wins.iter().enumerate() {
                        let sv: String = x.surv.iter().map(|&v| b(v)).collect();
                        writeln!(
                            out,
                            "W\t{i}\t{}\t{}\t{sv}\t{}\t{}\t{}\t{}",
                            x.ws,
                            x.we,
                            hf(x.nullsc),
                            ho(x.vfsc),
                            ho(x.fwdsc),
                            ho(x.filtersc)
                        )?;
                    }
                    acct(&mut out, "AF", &d.after_local);
                    for (i, m) in d.merged.iter().enumerate() {
                        writeln!(out, "MW\t{i}\t{}\t{}\t{}", m.0, m.1, hf(m.2))?;
                    }
                    if d.merged.is_empty() {
                        continue;
                    }
                    for g in &d.glocal {
                        writeln!(
                            out,
                            "GF\t{}\t{}\t{}\t{}\t{}\t{}",
                            g.i,
                            g.ws,
                            g.we,
                            hf(g.nullsc),
                            hf(g.fwdsc),
                            hexa(g.p)
                        )?;
                        if let Some((fs, p)) = g.bias {
                            writeln!(out, "GB\t{}\t{}\t{}", g.i, hf(fs), hexa(p))?;
                        }
                        let Some((bck, n)) = g.edef else { continue };
                        writeln!(
                            out,
                            "DD\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                            g.i,
                            hf(bck),
                            n[0],
                            n[1],
                            n[2],
                            n[3],
                            n[4]
                        )?;
                        for (dn, m) in g.doms.iter().enumerate() {
                            writeln!(
                                out,
                                "DM\t{dn}\t{}\t{}\t{}\t{}\t{}",
                                m.ienv,
                                m.jenv,
                                hf(m.envsc),
                                hf(m.score),
                                hexa(m.p)
                            )?;
                            if let Some(e) = m.kept {
                                writeln!(out, "EN\t{}\t{}\t{}", e.start, e.end, hf(e.score))?;
                            }
                        }
                    }
                    acct(&mut out, "AE", &counts);
                }
            }
        }
    }
    Ok(out)
}
