// The line format of dev/hmm_dump.py, shared by examples/hmm_dump.rs and tests/hmmfile_ref.rs.

use mmhm::Hmm;

/// Sum of bits[i] * (2i+1) mod 2^64 over the f32 bit patterns, as `wsum` in dev/hmm_dump.py.
pub fn wsum(data: impl IntoIterator<Item = f32>) -> String {
    let mut h: u64 = 0;
    for (i, v) in data.into_iter().enumerate() {
        h = h.wrapping_add((v.to_bits() as u64).wrapping_mul(2 * i as u64 + 1));
    }
    format!("{h:016x}")
}

fn bits(x: f32) -> String {
    format!("{:08x}", x.to_bits())
}

fn pair(p: Option<(f32, f32)>) -> String {
    p.map_or("-".into(), |(a, b)| format!("{},{}", bits(a), bits(b)))
}

fn annot(v: &Option<Vec<u8>>) -> String {
    v.as_ref().map_or("-".into(), |v| {
        String::from_utf8_lossy(&v[1..]).into_owned()
    })
}

pub fn dump_line(h: &Hmm) -> String {
    let ev = h.evparams.map_or("-".into(), |e| {
        [
            e.msv_mu,
            e.msv_lambda,
            e.vit_mu,
            e.vit_lambda,
            e.fwd_tau,
            e.fwd_lambda,
        ]
        .map(bits)
        .join(",")
    });
    [
        h.name.clone(),
        h.acc.clone().unwrap_or("-".into()),
        h.desc.clone().unwrap_or("-".into()),
        h.alphabet.name().into(),
        h.m.to_string(),
        h.nseq.map_or("-".into(), |n| n.to_string()),
        h.eff_nseq.map_or("-".into(), bits),
        h.checksum.map_or("-".into(), |n| n.to_string()),
        pair(h.cutoffs.ga),
        pair(h.cutoffs.tc),
        pair(h.cutoffs.nc),
        ev,
        h.compo
            .as_ref()
            .map_or("-".into(), |c| wsum(c.iter().copied())),
        wsum(h.mat.iter().copied()),
        wsum(h.ins.iter().copied()),
        wsum(h.t.iter().flatten().copied()),
        annot(&h.consensus),
        annot(&h.rf),
        annot(&h.mm),
        annot(&h.cs),
    ]
    .join("\t")
}
