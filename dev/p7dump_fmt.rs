//! Dump format shared by `examples/p7dump.rs` and `tests/profile_ref.rs`; the C side is
//! `dev/ref/p7ref.c`. Arrays are summarised as count and wsum (sum of bits[i] * (2i+1) mod
//! 2^64); scalars are printed as raw bits.

#![allow(dead_code, clippy::needless_range_loop)]

use std::hint::black_box;
use std::io::{self, Write};

use mmhm::bg::Bg;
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
        bg.set_filter(hmm.m, &compo(hmm));
        for (name, dsq) in seqs {
            let l = dsq.len();
            bg.set_length(l);
            let nullsc = bg.null_one(l);
            let filtersc = bg.filter_score(dsq);
            writeln!(
                o,
                "{}\t{name}\t{l}\t{}\t{}",
                hmm.name,
                hex(nullsc),
                hex(filtersc)
            )?;
        }
    }
    Ok(())
}
