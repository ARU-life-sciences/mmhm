//! Dump format shared by `examples/p7dump.rs` and `tests/profile_ref.rs`; the C side is
//! `dev/ref/p7ref.c`. Arrays are summarised as count and wsum (sum of bits[i] * (2i+1) mod
//! 2^64); scalars are printed as raw bits.

#![allow(dead_code, clippy::needless_range_loop)]

use std::hint::black_box;
use std::io::{self, Write};

use mmhm::bg::Bg;
use mmhm::dp::decoding::{decoding, domain_decoding};
use mmhm::dp::fwdback::{FMatrix, backward, forward};
use mmhm::dp::{FilterScore, msv, vit};
use mmhm::oprofile::{EXTRA_SB, OProfile, nqb, nqf, nqw};
use mmhm::profile::{Mode, Profile};
use mmhm::{Alphabet, Hmm};

struct Ws {
    n: u64,
    h: u64,
}

impl Ws {
    fn new() -> Ws {
        Ws { n: 0, h: 0 }
    }
    fn add(&mut self, bits: u64) {
        self.h = self.h.wrapping_add(bits.wrapping_mul(2 * self.n + 1));
        self.n += 1;
    }
    fn f(mut self, v: &[f32]) -> Ws {
        v.iter().for_each(|x| self.add(x.to_bits() as u64));
        self
    }
    fn u8(mut self, v: &[u8]) -> Ws {
        v.iter().for_each(|&x| self.add(x as u64));
        self
    }
    fn i16(mut self, v: &[i16]) -> Ws {
        v.iter().for_each(|&x| self.add(x as u16 as u64));
        self
    }
    fn print(&self, o: &mut impl Write, name: &str, sec: &str) -> io::Result<()> {
        writeln!(o, "{name}\t{sec}\t{}\t{:016x}", self.n, self.h)
    }
}

pub fn hex(f: f32) -> String {
    format!("{:08x}", f.to_bits())
}

pub fn compo(hmm: &Hmm) -> Vec<f32> {
    hmm.compo.clone().unwrap_or_else(|| vec![-1.0; hmm.k()])
}

pub fn dump_profile(o: &mut impl Write, hmm: &Hmm) -> io::Result<()> {
    let nm = hmm.name.as_str();
    let mut bg = Bg::new(hmm.alphabet);
    let mut gm = Profile::config(hmm, &bg, 100, Mode::Local);
    let mut om = OProfile::convert(&gm);
    let m = hmm.m;
    let kp = hmm.alphabet.kp();

    Ws::new().f(gm.tsc.as_flattened()).print(o, nm, "gm.tsc")?;
    Ws::new().f(&gm.rsc).print(o, nm, "gm.rsc")?;
    write!(o, "{nm}\tgm.xsc")?;
    for v in gm.xsc.as_flattened() {
        write!(o, "\t{}", hex(*v))?;
    }
    writeln!(o, "\t{}", hex(gm.nj))?;

    writeln!(
        o,
        "{nm}\tom.mf\t{}\t{}\t{}\t{}\t{}\t{}",
        hex(om.scale_b),
        om.base_b,
        om.bias_b,
        om.tbm_b,
        om.tec_b,
        om.tjb_b
    )?;
    assert_eq!(om.rbv.len(), kp * nqb(m) * 16);
    assert_eq!(om.sbv.len(), kp * (nqb(m) + EXTRA_SB) * 16);
    Ws::new().u8(&om.rbv).print(o, nm, "om.rbv")?;
    Ws::new().u8(&om.sbv).print(o, nm, "om.sbv")?;

    write!(
        o,
        "{nm}\tom.vf\t{}\t{}\t{}\t{}",
        hex(om.scale_w),
        om.base_w,
        om.ddbound_w,
        hex(om.ncj_roundoff)
    )?;
    for v in om.xw.as_flattened() {
        write!(o, "\t{v}")?;
    }
    writeln!(o)?;
    assert_eq!(om.rwv.len(), kp * nqw(m) * 8);
    Ws::new().i16(&om.rwv).print(o, nm, "om.rwv")?;
    Ws::new().i16(&om.twv).print(o, nm, "om.twv")?;

    assert_eq!(om.rfv.len(), kp * nqf(m) * 4);
    Ws::new().f(&om.rfv).print(o, nm, "om.rfv")?;
    Ws::new().f(&om.tfv).print(o, nm, "om.tfv")?;
    write!(o, "{nm}\tom.xf")?;
    for v in om.xf.as_flattened() {
        write!(o, "\t{}", hex(*v))?;
    }
    writeln!(o)?;

    bg.set_filter(m, &compo(hmm));
    write!(o, "{nm}\tbg.fhmm")?;
    for v in bg.fhmm.t.as_flattened() {
        write!(o, "\t{}", hex(*v))?;
    }
    writeln!(o, "\t{}\t{}", hex(bg.fhmm.pi[0]), hex(bg.fhmm.pi[1]))?;
    Ws::new()
        .f(bg.fhmm.eo.as_flattened())
        .print(o, nm, "bg.eo")?;

    for l in [0usize, 1, 7, 100, 400, 1000, 33333, 100000] {
        let l = black_box(l);
        gm.reconfig_length(l);
        om.reconfig_length(l);
        bg.set_length(l);
        let nullsc = bg.null_one(l);
        write!(o, "{nm}\tlen={l}")?;
        for s in 1..4 {
            write!(o, "\t{}\t{}", hex(gm.xsc[s][0]), hex(gm.xsc[s][1]))?;
        }
        for s in 1..4 {
            write!(o, "\t{}\t{}", hex(om.xf[s][0]), hex(om.xf[s][1]))?;
        }
        for s in 1..4 {
            write!(o, "\t{}", om.xw[s][0])?;
        }
        writeln!(
            o,
            "\t{}\t{}\t{}\t{}\t{}",
            om.tjb_b,
            hex(bg.p1),
            hex(nullsc),
            hex(bg.fhmm.t[0][0]),
            hex(bg.fhmm.t[0][1])
        )?;
    }
    Ok(())
}

/// A FASTA file as (name, digital sequence) pairs; enough for the dump.
pub fn read_fasta(path: &str, abc: Alphabet) -> Vec<(String, Vec<u8>)> {
    let text = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut out = Vec::new();
    for rec in text.split(|&c| c == b'>').skip(1) {
        let nl = rec.iter().position(|&c| c == b'\n').unwrap_or(rec.len());
        let head = String::from_utf8_lossy(&rec[..nl]);
        let name = head.split_whitespace().next().unwrap_or("").to_string();
        let mut dsq = Vec::new();
        abc.digitize_fasta(&rec[nl..], &mut dsq)
            .unwrap_or_else(|(i, c)| panic!("{name}: illegal character {:?} at {i}", c as char));
        out.push((name, dsq));
    }
    out
}

/// One line per model x sequence: names, length, null1 and bias-filter scores (then, as they
/// are implemented, the filter scores `p7ref scores` prints after them).
pub fn dump_scores(o: &mut impl Write, hmms: &[Hmm], seqs: &[(String, Vec<u8>)]) -> io::Result<()> {
    for hmm in hmms {
        let mut bg = Bg::new(hmm.alphabet);
        let gm = Profile::config(hmm, &bg, 100, Mode::Local);
        let mut om = OProfile::convert(&gm);
        let mut fwd = FMatrix::new();
        let mut m = Mats::default();
        let mut fv = FilterVecs::new(&om);
        bg.set_filter(hmm.m, &compo(hmm));
        for (name, dsq) in seqs {
            let l = dsq.len();
            bg.set_length(l);
            om.reconfig_length(l);
            let nullsc = bg.null_one(l);
            let filtersc = bg.filter_score(dsq);
            write!(
                o,
                "{}\t{name}\t{l}\t{}\t{}",
                hmm.name,
                hex(nullsc),
                hex(filtersc)
            )?;
            let [ssv, msv, vit] = filters(&om, dsq, &mut fv);
            write!(o, "\t{}\t{}\t{}", filter(ssv), filter(msv), filter(vit))?;
            match forward(&om, dsq, &mut fwd, false) {
                Ok(sc) => {
                    write!(o, "\t0:{}", hex(sc))?;
                    if l > 0 {
                        posterior(o, &om, dsq, &fwd, &mut m)?;
                    } else {
                        write!(o, "{}", "\t-".repeat(9))?;
                    }
                }
                Err(_) => write!(o, "\t16:-{}", "\t-".repeat(9))?,
            }
            writeln!(o)?;
        }
    }
    Ok(())
}

/// The vector filters when the CPU has them (unless `MMHM_SCALAR` is set), else the node-order
/// versions; `tests/filters_avx2.rs` checks the two agree.
struct FilterVecs {
    #[cfg(target_arch = "x86_64")]
    avx2: Option<(mmhm::dp::avx2::Avx2Profile, Vec<mmhm::dp::avx2::V32>)>,
}

impl FilterVecs {
    fn new(om: &OProfile) -> FilterVecs {
        #[cfg(target_arch = "x86_64")]
        {
            use mmhm::dp::avx2;
            let on = avx2::available() && std::env::var_os("MMHM_SCALAR").is_none();
            FilterVecs {
                avx2: on.then(|| (avx2::Avx2Profile::new(om), Vec::new())),
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            let _ = om;
            FilterVecs {}
        }
    }
}

fn filters(om: &OProfile, dsq: &[u8], fv: &mut FilterVecs) -> [FilterScore; 3] {
    #[cfg(target_arch = "x86_64")]
    if let Some((p, dp)) = &mut fv.avx2 {
        use mmhm::dp::avx2;
        return [
            avx2::ssv_filter(om, p, dsq),
            avx2::msv_filter(om, p, dsq, dp),
            avx2::vit_filter(om, p, dsq, dp),
        ];
    }
    let _ = fv;
    [
        msv::ssv_filter_scalar(om, dsq),
        msv::msv_filter_scalar(om, dsq),
        vit::vit_filter_scalar(om, dsq),
    ]
}

#[derive(Default)]
struct Mats {
    bck: FMatrix,
    full_f: FMatrix,
    full_b: FMatrix,
    btot: Vec<f32>,
    etot: Vec<f32>,
    mocc: Vec<f32>,
}

fn score(r: Result<f32, mmhm::dp::fwdback::DpRange>) -> String {
    match r {
        Ok(s) => format!("0:{}", hex(s)),
        Err(_) => "16:-".into(),
    }
}

/// Weighted bit sum of a matrix's DP rows i0..=L and special rows 0..=L, as p7ref's `mx_sum`.
fn mx_sum(mx: &FMatrix, i0: usize) -> String {
    let mut w = Ws::new();
    for v in &mx.dp[i0 * mx.q * 3..(mx.l + 1) * mx.q * 3] {
        w = w.f(&v.to_array());
    }
    for x in &mx.xmx[..=mx.l] {
        w = w.f(x);
    }
    format!("{:016x}", w.h)
}

/// The columns p7ref's `pr_posterior` prints, after a successful Forward parser pass in `fwd`.
fn posterior(
    o: &mut impl Write,
    om: &OProfile,
    dsq: &[u8],
    fwd: &FMatrix,
    m: &mut Mats,
) -> io::Result<()> {
    let r = backward(om, dsq, fwd, &mut m.bck, false);
    let own = if r.is_ok() {
        m.bck.has_own_scales as i32
    } else {
        -1
    };
    write!(o, "\t{}\t{own}", score(r))?;
    if r.is_ok() {
        let d = domain_decoding(om, fwd, &m.bck, &mut m.btot, &mut m.etot, &mut m.mocc);
        let w = Ws::new().f(&m.btot).f(&m.etot).f(&m.mocc);
        match d {
            Ok(()) => write!(o, "\t{:016x}", w.h)?,
            Err(_) => write!(o, "\t16:-")?,
        }
    } else {
        write!(o, "\t-")?;
    }
    let r = forward(om, dsq, &mut m.full_f, true);
    write!(o, "\t{}", score(r))?;
    if r.is_err() {
        return write!(o, "\t-\t-\t-\t-");
    }
    let r = backward(om, dsq, &m.full_f, &mut m.full_b, true);
    write!(o, "\t{}\t{}", score(r), mx_sum(&m.full_f, 0))?;
    if r.is_err() {
        return write!(o, "\t-\t-");
    }
    write!(o, "\t{}", mx_sum(&m.full_b, 1))?;
    match decoding(om, &m.full_f, &mut m.full_b) {
        Ok(()) => write!(o, "\t{}", mx_sum(&m.full_b, 0)),
        Err(_) => write!(o, "\t16:-"),
    }
}

/// p7ref's `domains` mode: domain definition as the pipeline runs it after the Forward filter.
pub fn dump_domains(
    o: &mut impl Write,
    hmms: &[Hmm],
    seqs: &[(String, Vec<u8>)],
) -> io::Result<()> {
    for hmm in hmms {
        let bg = Bg::new(hmm.alphabet);
        let gm = Profile::config(hmm, &bg, 100, Mode::Local);
        let mut om = OProfile::convert(&gm);
        let (mut fwd, mut bck) = (FMatrix::new(), FMatrix::new());
        let mut ddef = mmhm::domaindef::DomainDef::new(42);
        for (name, dsq) in seqs {
            let l = dsq.len();
            om.reconfig_length(l);
            write!(o, "{}\t{name}\t{l}", hmm.name)?;
            if l == 0
                || forward(&om, dsq, &mut fwd, false).is_err()
                || backward(&om, dsq, &fwd, &mut bck, false).is_err()
            {
                writeln!(o, "\t-")?;
                continue;
            }
            let st = match ddef.by_posterior_heuristics(dsq, &mut om, &fwd, &bck) {
                Ok(()) => 0,
                Err(_) => 16,
            };
            let w = Ws::new().f(&ddef.n2sc[..=l]);
            write!(
                o,
                "\t{st}\t{}\t{}\t{}\t{}\t{}\t{}\t{:016x}",
                hex(ddef.nexpected),
                ddef.nregions,
                ddef.nclustered,
                ddef.noverlaps,
                ddef.nenvelopes,
                ddef.dcl.len(),
                w.h
            )?;
            for d in &ddef.dcl {
                let (z1, z2) = d.tr.first_domain_span().unwrap();
                write!(
                    o,
                    "\t{}-{},{}-{},{}-{},{},{},{},{}",
                    d.ienv,
                    d.jenv,
                    d.iali,
                    d.jali,
                    d.hmmfrom,
                    d.hmmto,
                    z2 - z1 + 1,
                    hex(d.envsc),
                    hex(d.domcorrection),
                    hex(d.oasc)
                )?;
            }
            writeln!(o)?;
            ddef.reuse();
        }
    }
    Ok(())
}

/// `status:bits`, or `19:-` when undecided (as p7ref prints them).
pub fn filter(r: FilterScore) -> String {
    match r.score() {
        Some(s) => format!("{}:{}", r.status(), hex(s)),
        None => format!("{}:-", r.status()),
    }
}

/// nhmmer's pipeline stage by stage, as `p7ref longtarget` prints it (see `dev/ref/p7ref_lt.c`):
/// every block in nhmmer's serial order, with the default options.
pub fn dump_longtarget(o: &mut impl Write, hmms: &[Hmm], path: &str) -> io::Result<()> {
    use mmhm::pipeline::longtarget::{LongCounts, LongOptions, LongQuery, Stages, calls, finish};
    let opts = LongOptions::default();
    for hmm in hmms {
        let seqs = mmhm::seqfile::read_fasta(path, hmm.alphabet).unwrap();
        let q = LongQuery::new(hmm, &opts).unwrap();
        writeln!(o, "model\t{}\t{}\t{}", hmm.name, hmm.m, q.max_length)?;
        let mut gens = q.generations();
        let mut g0 = 0;
        let mut ws = q.work();
        let mut rc = Vec::new();
        let mut all = Vec::new();
        let mut counts = LongCounts::default();
        for c in calls(&seqs, q.max_length, opts.block_length, opts.strands) {
            counts.nres += c.w() as u64;
            let dsq = q.block(&seqs, &c, &mut rc);
            let pre = format!(
                "{}\t{}\t{}\t{}",
                hmm.name,
                seqs[c.seq].name,
                if c.bottom { '-' } else { '+' },
                c.start
            );
            let mut st = Stages::default();
            let jobs = q.filter_call(&mut ws, dsq, Some(&mut st)).jobs;
            let mut hits = Vec::new();
            if !jobs.is_empty() {
                let g = gens.get(g0);
                let seqidx = c.seq;
                let s = q
                    .score_call(
                        &mut ws,
                        g,
                        &seqs,
                        &c,
                        seqidx,
                        dsq,
                        &jobs,
                        &mut hits,
                        Some(&mut st),
                    )
                    .unwrap();
                g0 += s.rescored as usize;
            }
            if !dsq.is_empty() {
                write!(o, "ssv\t{pre}\t{}\t{}", st.ssv_thresh, st.ssv.len())?;
                for w in &st.ssv {
                    write!(o, "\t{}:{}:{}", w.n, w.k, w.length)?;
                }
                writeln!(o)?;
            }
            if !st.ssv.is_empty() {
                write!(o, "mwin\t{pre}\t{}", st.merged.len())?;
                for w in &st.merged {
                    write!(o, "\t{}:{}", w.n, w.length)?;
                }
                writeln!(o)?;
            }
            let (mut fwds, mut hit) = (st.fwd.iter(), hits.iter());
            for m in &st.msv {
                writeln!(
                    o,
                    "msv\t{pre}\t{}\t{}\t{}\t{}\t{}\t{}",
                    m.w.n,
                    m.w.length,
                    hex(m.nullsc),
                    hex(m.usc),
                    hex(m.p),
                    m.pass as u8
                )?;
                if let Some((f, p, pass)) = m.bias {
                    writeln!(
                        o,
                        "bias\t{pre}\t{}\t{}\t{}\t{:016x}\t{}",
                        m.w.n,
                        m.w.length,
                        hex(f),
                        p.to_bits(),
                        pass as u8
                    )?;
                }
                let Some(v) = &m.vit else { continue };
                write!(
                    o,
                    "vit\t{pre}\t{}\t{}\t{}\t{}\t{}",
                    m.w.n,
                    m.w.length,
                    hex(v.filtersc),
                    v.thresh,
                    v.raw.len()
                )?;
                for w in &v.raw {
                    write!(o, "\t{}:{}", w.n, w.k)?;
                }
                write!(o, "\t{}", v.windows.len())?;
                for w in &v.windows {
                    write!(o, "\t{}:{}", w.n, w.length)?;
                }
                writeln!(o)?;
                for _ in &v.windows {
                    let f = fwds.next().expect("a Forward stage per Viterbi window");
                    writeln!(
                        o,
                        "fwd\t{pre}\t{}\t{}\t{}\t{:016x}\t{}",
                        f.start,
                        f.len,
                        hex(f.fwdsc),
                        f.p.to_bits(),
                        f.pass as u8
                    )?;
                    for d in &f.doms {
                        writeln!(
                            o,
                            "dom\t{pre}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                            d.ienv,
                            d.jenv,
                            d.iali,
                            d.jali,
                            d.hmmfrom,
                            d.hmmto,
                            hex(d.envsc),
                            hex(d.domcorrection),
                            hex(d.oasc)
                        )?;
                        if d.jali - d.iali + 1 < 8 {
                            continue;
                        }
                        let h = hit.next().expect("a hit per domain");
                        let d0 = &h.dcl[0];
                        writeln!(
                            o,
                            "hit\t{pre}\t{}\t{}\t{}\t{}\t{}\t{:016x}\t{}\t{}",
                            d0.ienv,
                            d0.jenv,
                            d0.iali,
                            d0.jali,
                            hex(h.score),
                            h.lnp.to_bits(),
                            hex(d0.dombias),
                            hex(h.pre_score)
                        )?;
                    }
                }
            }
            let w = Ws::new().f(&ws.om.rfv);
            writeln!(o, "rfv\t{pre}\t{:016x}", w.h)?;
            all.extend(hits);
        }
        let r = finish(&q, all, counts);
        for (h, dup) in r.hits.iter().zip(&r.dup) {
            let flags = h.included as u32 | (h.reported as u32) << 1 | (*dup as u32) << 4;
            writeln!(
                o,
                "final\t{}\t{}\t{}\t{}\t{:016x}\t{}",
                hmm.name,
                h.name,
                h.dcl[0].iali,
                h.dcl[0].jali,
                h.lnp.to_bits(),
                flags
            )?;
        }
    }
    Ok(())
}
