//! Dump format shared by `examples/cmdump.rs` and `tests/cm_ref.rs`; the C side is
//! `dev/ref/cmref.c`. Scalars are printed as raw bits; arrays per state as count and wsum (sum
//! of bits[i] * (2i+1) mod 2^64), or in full with `verbose`.

#![allow(dead_code, clippy::needless_range_loop)]

use std::fmt::Write;

use mmhm::cm::{Configured, MAXCONNECT, st};

fn ws(it: impl Iterator<Item = u64>) -> (usize, u64) {
    let mut n = 0u64;
    let mut h = 0u64;
    for b in it {
        h = h.wrapping_add(b.wrapping_mul(2 * n + 1));
        n += 1;
    }
    (n as usize, h)
}

fn farr(out: &mut String, tag: &str, v: &[f32], verbose: bool) {
    let (n, h) = ws(v.iter().map(|x| x.to_bits() as u64));
    write!(out, "\t{tag}={n}:{h:016x}").unwrap();
    if verbose {
        let s: Vec<String> = v.iter().map(|x| format!("{:08x}", x.to_bits())).collect();
        write!(out, "[{}]", s.join(",")).unwrap();
    }
}

fn iarr(out: &mut String, tag: &str, v: &[i32], verbose: bool) {
    let (n, h) = ws(v.iter().map(|&x| x as u32 as u64));
    write!(out, "\t{tag}={n}:{h:016x}").unwrap();
    if verbose {
        let s: Vec<String> = v.iter().map(|x| x.to_string()).collect();
        write!(out, "[{}]", s.join(",")).unwrap();
    }
}

/// The `cmref config` dump of one configured model.
pub fn config(c: &Configured, verbose: bool) -> String {
    let cm = &c.cm;
    let mut o = String::new();
    // flags are Infernal's: printed by the C side only, so mmhm prints what Infernal would
    let _ = MAXCONNECT;
    writeln!(
        o,
        "model\t{}\tM={}\tnodes={}\tclen={}\tW={}\tflags=-\tel_selfsc={:08x}\tiel_selfsc={}\tbeta1={:016x}\tbeta2={:016x}\tnull3_omega={:08x}\tpbegin={:08x}\tpend={:08x}",
        cm.name,
        cm.m,
        cm.nodes,
        cm.clen,
        c.w,
        c.el_selfsc.to_bits(),
        c.iel_selfsc,
        cm.beta1.to_bits(),
        cm.beta2.to_bits(),
        cm.null3_omega.to_bits(),
        cm.pbegin.to_bits(),
        cm.pend.to_bits()
    )
    .unwrap();
    write!(o, "null").unwrap();
    for a in 0..4 {
        write!(o, "\t{:08x}", cm.null[a].to_bits()).unwrap();
    }
    writeln!(o).unwrap();
    if let Some(exp) = &cm.exp {
        for (m, e) in exp.iter().enumerate() {
            writeln!(
                o,
                "exp\t{m}\t{:016x}\t{:016x}\t{:016x}\t{:016x}\t{}\t{:016x}",
                e.lambda.to_bits(),
                e.mu_extrap.to_bits(),
                e.mu_orig.to_bits(),
                e.dbsize.to_bits(),
                e.nrandhits,
                e.tailp.to_bits()
            )
            .unwrap();
        }
    }
    for n in 0..cm.nodes {
        writeln!(o, "node\t{n}\t{}\t{}", cm.ndtype[n], cm.nodemap[n]).unwrap();
    }
    for v in 0..cm.m {
        let t = cm.sttype[v];
        let ne = match t {
            st::MP => 16,
            st::ML | st::MR | st::IL | st::IR => 4,
            _ => 0,
        };
        let nt = if t == st::B { 0 } else { cm.cnum[v] as usize };
        let ntsc = if t == st::B || t == st::E { 0 } else { nt };
        write!(
            o,
            "state\t{v}\tst={}\tid={}\tnd={}\tcfirst={}\tcnum={}\tplast={}\tpnum={}\tqdb={},{},{},{}",
            t,
            cm.stid[v],
            cm.ndidx[v],
            cm.cfirst[v],
            cm.cnum[v],
            cm.plast[v],
            cm.pnum[v],
            cm.dmin1[v],
            cm.dmax1[v],
            cm.dmin2[v],
            cm.dmax2[v]
        )
        .unwrap();
        write!(
            o,
            "\tbegin={:08x}\tend={:08x}\tbeginsc={:08x}\tendsc={:08x}\tibeginsc={}\tiendsc={}",
            c.begin[v].to_bits(),
            c.end[v].to_bits(),
            c.beginsc[v].to_bits(),
            c.endsc[v].to_bits(),
            c.ibeginsc[v],
            c.iendsc[v]
        )
        .unwrap();
        farr(&mut o, "t", &cm.t[v][..nt], verbose);
        farr(&mut o, "tsc", &c.tsc[v][..ntsc], verbose);
        iarr(&mut o, "itsc", &c.itsc[v][..ntsc], verbose);
        farr(&mut o, "e", &cm.e[v][..ne], verbose);
        farr(&mut o, "esc", &c.esc[v][..ne], verbose);
        iarr(&mut o, "iesc", &c.iesc[v][..ne], verbose);
        farr(&mut o, "oesc", &c.oesc[v], verbose);
        iarr(&mut o, "ioesc", &c.ioesc[v], verbose);
        farr(&mut o, "lmesc", &c.lmesc[v], verbose);
        farr(&mut o, "rmesc", &c.rmesc[v], verbose);
        iarr(&mut o, "ilmesc", &c.ilmesc[v], verbose);
        iarr(&mut o, "irmesc", &c.irmesc[v], verbose);
        writeln!(o).unwrap();
    }
    o
}

/// `cmref scan`'s output for one configured model: each sequence and its reverse complement
/// scanned with CYK (or Inside), the best score and every hit with its score's bits.
pub fn scan(
    c: &Configured,
    seqs: &[mmhm::seqfile::Seq],
    inside: bool,
    o: &mmhm::cm::scan::ScanOpts,
) -> String {
    use mmhm::Alphabet;
    use mmhm::cm::scan::{ScanModel, cyk_scan, inside_scan};
    let sm = ScanModel::new(c);
    let mut out = String::new();
    for sq in seqs {
        let rc: Vec<u8> = sq
            .dsq
            .iter()
            .rev()
            .map(|&x| Alphabet::Rna.complement(x).unwrap())
            .collect();
        for (strand, dsq) in [('+', &sq.dsq), ('-', &rc)] {
            let n = dsq.len() as i64;
            let s = if inside {
                inside_scan(c, &sm, dsq, 1, n, o)
            } else {
                cyk_scan(c, &sm, dsq, 1, n, o)
            };
            writeln!(
                out,
                "best\t{}\t{}\t{strand}\t{:08x}",
                c.cm.name,
                sq.name,
                s.best.to_bits()
            )
            .unwrap();
            for h in &s.hits {
                writeln!(
                    out,
                    "hit\t{}\t{}\t{strand}\t{}\t{}\t{}\t{:08x}\t{:.4}",
                    c.cm.name,
                    sq.name,
                    h.start,
                    h.stop,
                    h.root,
                    h.score.to_bits(),
                    h.score
                )
                .unwrap();
            }
        }
    }
    out
}
