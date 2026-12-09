// Field-by-field, bit-for-bit comparison of models and striped profiles, shared by
// tests/press.rs and examples/cache_roundtrip.rs. Every field is compared through the derived
// Debug output (which can't leave one out); every float again by its bits (Debug can't tell
// NaN payloads apart).

use mmhm::{Hmm, OProfile};

fn bits(v: impl IntoIterator<Item = f32>) -> Vec<u32> {
    v.into_iter().map(f32::to_bits).collect()
}

fn hmm_floats(h: &Hmm) -> Vec<u32> {
    let mut v = bits(h.mat.iter().copied());
    v.extend(bits(h.ins.iter().copied()));
    v.extend(bits(h.t.iter().flatten().copied()));
    v.extend(bits(h.compo.iter().flatten().copied()));
    if let Some(e) = h.evparams {
        v.extend(bits([
            e.msv_mu,
            e.msv_lambda,
            e.vit_mu,
            e.vit_lambda,
            e.fwd_tau,
            e.fwd_lambda,
        ]));
    }
    for (a, b) in [h.cutoffs.ga, h.cutoffs.tc, h.cutoffs.nc]
        .into_iter()
        .flatten()
    {
        v.extend(bits([a, b]));
    }
    v.extend(bits(h.eff_nseq));
    v
}

/// Where `a` and `b` differ, if they do.
pub fn model_diff(a: &Hmm, b: &Hmm) -> Option<String> {
    if format!("{a:?}") != format!("{b:?}") {
        return Some(format!("model {}: fields differ", a.name));
    }
    if hmm_floats(a) != hmm_floats(b) {
        return Some(format!("model {}: float bits differ", a.name));
    }
    None
}

fn om_floats(o: &OProfile) -> Vec<u32> {
    let mut v = bits([o.nj, o.scale_b, o.scale_w, o.ncj_roundoff]);
    v.extend(bits(o.xf.iter().flatten().copied()));
    v.extend(bits(o.rfv.iter().copied()));
    v.extend(bits(o.tfv.iter().copied()));
    v.extend(bits(o.rf4.iter().flat_map(|x| x.to_array())));
    v.extend(bits(o.tf4.iter().flat_map(|x| x.to_array())));
    v
}

/// Where `a` and `b` differ, if they do.
pub fn profile_diff(name: &str, a: &OProfile, b: &OProfile) -> Option<String> {
    if format!("{a:?}") != format!("{b:?}") {
        return Some(format!("profile of {name}: fields differ"));
    }
    if om_floats(a) != om_floats(b) {
        return Some(format!("profile of {name}: float bits differ"));
    }
    None
}

/// `db`'s models parsed from the text against those of its cache (which must be fresh), and
/// for a striped cache each profile against `scan_profile` of the parsed model (`rfv`, `tfv`
/// left out, as the cache leaves them). Returns (models, profiles) compared, or the first
/// difference.
pub fn round_trip(db: &str) -> Result<(usize, usize), String> {
    let text = mmhm::HmmReader::open(db)
        .and_then(|mut r| r.read_all())
        .map_err(|e| e.to_string())?;
    let cached = mmhm::press::load_cached(db).ok_or("the cache is not fresh")?;
    if cached.len() != text.len() {
        return Err(format!(
            "{} models cached, {} in the text",
            cached.len(),
            text.len()
        ));
    }
    let mut nprof = 0;
    for (t, (c, om)) in text.iter().zip(&cached) {
        if let Some(e) = model_diff(t, c) {
            return Err(e);
        }
        if let Some(om) = om {
            let mut want = mmhm::press::scan_profile(t);
            want.rfv.clear();
            want.tfv.clear();
            if let Some(e) = profile_diff(&t.name, &want, om) {
                return Err(e);
            }
            nprof += 1;
        }
    }
    Ok((text.len(), nprof))
}
