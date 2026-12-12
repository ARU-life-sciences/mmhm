//! nhmmer's scanning SSV filter (`p7_SSVFilter_longtarget`) on AVX2 and AVX-512BW, and in
//! portable code 16 bytes wide (NEON on Apple silicon, SSE2 on x86 without AVX2), striped as
//! HMMER's SSE code is but 16, 32 or 64 bytes wide: node `k` (1-based) sits in vector
//! `q = (k-1) % Q`, lane `z = (k-1) / Q`, with `Q = ceil(M / lanes)`. A node's diagonal
//! predecessor is then the same lane of vector `q-1`, and only vector 0 needs the previous
//! row's last vector shifted up one byte: one cross-lane shift per row instead of two per
//! vector in node order. Lanes past M are padding with cost 255, so they hold 0 and never
//! reach the threshold, nor feed a real node.
//!
//! Every DP cell is the same saturating byte arithmetic as [`super::longtarget::ssv_longtarget_scalar`],
//! so the windows are identical; the row maximum's position is picked from the stored row
//! in HMMER's order ([`super::longtarget::ssv_pick`]). Models with up to [`REG_AVX2`] (AVX2) or
//! [`REG_AVX512`] (AVX-512) vectors per row keep the whole row in registers.

use super::longtarget::{ScoreData, SsvParams, Window, ssv_pick};

/// One 64-byte block, aligned for AVX-512 loads (and so for AVX2's).
#[repr(C, align(64))]
#[derive(Clone, Copy, Debug)]
pub struct A64(pub [u8; 64]);

/// Most vectors per row kept in registers on AVX2 (16 registers) and AVX-512 (32).
pub const REG_AVX2: usize = 10;
pub const REG_AVX512: usize = 24;

/// The SSV costs striped for a vector width.
#[derive(Clone, Debug)]
pub struct SsvRows {
    /// Bytes per vector: 16 (portable), 32 (AVX2) or 64 (AVX-512).
    pub lanes: usize,
    /// Vectors per residue, `ceil(M / lanes)`.
    pub q: usize,
    buf: Vec<A64>,
}

impl SsvRows {
    /// Residue `x`'s costs are the `q` vectors at `x * q * lanes` bytes.
    pub fn new(sd: &ScoreData, lanes: usize) -> SsvRows {
        assert!(matches!(lanes, 16 | 32 | 64));
        let q = sd.m.div_ceil(lanes).max(1);
        let n = sd.kp * q * lanes;
        let mut buf = vec![A64([255; 64]); n.div_ceil(64)];
        {
            let b = bytes_mut(&mut buf);
            for x in 0..sd.kp {
                for k in 1..=sd.m {
                    let (v, z) = ((k - 1) % q, (k - 1) / q);
                    b[(x * q + v) * lanes + z] = sd.ssv[k * sd.kp + x];
                }
            }
        }
        SsvRows { lanes, q, buf }
    }

    #[cfg(x86simd)]
    fn ptr(&self) -> *const u8 {
        self.buf.as_ptr() as *const u8
    }
}

fn bytes(v: &[A64]) -> &[u8] {
    // SAFETY: A64 is 64 plain bytes
    unsafe { std::slice::from_raw_parts(v.as_ptr() as *const u8, v.len() * 64) }
}

fn bytes_mut(v: &mut [A64]) -> &mut [u8] {
    // SAFETY: A64 is 64 plain bytes
    unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr() as *mut u8, v.len() * 64) }
}

/// The best vector width this CPU runs the scan at (64: AVX-512BW, 32: AVX2, else 16: the
/// portable scan), unless `MMHM_SCALAR` (node order) or `MMHM_NO_AVX512` is set.
pub fn best_lanes() -> Option<usize> {
    if std::env::var_os("MMHM_SCALAR").is_some() {
        return None;
    }
    #[cfg(x86simd)]
    {
        if std::env::var_os("MMHM_NO_AVX512").is_none() && avx512_available() {
            return Some(64);
        }
        if is_x86_feature_detected!("avx2") {
            return Some(32);
        }
    }
    Some(16)
}

/// Is AVX-512 (F and BW) available on this CPU?
#[cfg(x86simd)]
pub fn avx512_available() -> bool {
    is_x86_feature_detected!("avx512f") && is_x86_feature_detected!("avx512bw")
}

/// The vector scan: the same windows as [`super::longtarget::ssv_longtarget_scalar`] would
/// give for these parameters. `rows` must be built for a width this CPU has; `dp` is a
/// reusable buffer.
pub fn ssv_scan(
    p: &SsvParams,
    sd: &ScoreData,
    rows: &SsvRows,
    dsq: &[u8],
    sc_thresh: u8,
    dp: &mut Vec<A64>,
    out: &mut Vec<Window>,
) {
    assert_eq!(rows.q, p.m.div_ceil(rows.lanes).max(1));
    assert_eq!(sd.m, p.m);
    if rows.lanes == 16 {
        portable::scan16(p, sd, rows, dsq, sc_thresh, dp, out);
        return;
    }
    #[cfg(x86simd)]
    {
        if rows.lanes == 64 {
            assert!(avx512_available());
            // SAFETY: AVX-512F/BW are available (checked above)
            unsafe { x86::scan512(p, sd, rows, dsq, sc_thresh, dp, out) };
            return;
        }
        assert!(is_x86_feature_detected!("avx2"));
        // SAFETY: AVX2 is available (checked above)
        unsafe { x86::scan256(p, sd, rows, dsq, sc_thresh, dp, out) };
    }
    #[cfg(not(x86simd))]
    panic!(
        "{}-lane SSV rows in a build without the x86 scans",
        rows.lanes
    );
}

/// After a row reached the threshold: the row's maximum and where HMMER finds it, from the
/// stored row (`lanes` bytes per vector, `q` vectors).
fn hit_at(row: &[u8], m: usize, q: usize, lanes: usize) -> (u8, usize) {
    let at = |k: usize| row[((k - 1) % q) * lanes + (k - 1) / q];
    let xe = (1..=m).map(at).max().unwrap();
    (xe, ssv_pick(m, at, xe))
}

/// The scan 16 bytes wide in plain Rust, as loops over whole rows that the compiler turns into
/// vector instructions (NEON's UQADD, UQSUB, UMAX; SSE2's PADDUSB, PSUBUSB, PMAXUB). The same
/// cells as the x86 scans.
mod portable {
    use super::{A64, SsvRows, bytes, bytes_mut, hit_at};
    use crate::dp::longtarget::{ScoreData, SsvParams, Window, ssv_seed};
    use crate::dp::striped16::V16;

    /// The 16-byte vectors of `v`.
    fn v16s(v: &[A64]) -> &[V16] {
        // SAFETY: A64 is 64 plain bytes aligned to 64, so four V16 (16 bytes, aligned to 16)
        unsafe { std::slice::from_raw_parts(v.as_ptr() as *const V16, v.len() * 4) }
    }

    /// One row of cells: `new[i]` from `old[i]` and `cost[i]`, where `old` is the previous row
    /// one vector later (lane j of vector q is node `j * nq + q + 1`, whose predecessor is lane
    /// j of vector q - 1). Returns the row's largest byte.
    #[inline(always)]
    fn row(old: &[u8], new: &mut [u8], cost: &[u8], xb: u8, bias: u8) -> u8 {
        let mut acc = 0u8;
        for ((d, &o), &c) in new.iter_mut().zip(old).zip(cost) {
            let v = o.max(xb).saturating_add(bias).saturating_sub(c);
            *d = v;
            acc = acc.max(v);
        }
        acc
    }

    /// Most vectors per row kept in registers: 24 of NEON's 32, 10 of SSE2's 16 (as on AVX2).
    #[cfg(target_arch = "aarch64")]
    pub(super) const REG16: usize = 24;
    #[cfg(not(target_arch = "aarch64"))]
    pub(super) const REG16: usize = 10;

    pub(super) fn scan16(
        p: &SsvParams,
        sd: &ScoreData,
        rows: &SsvRows,
        dsq: &[u8],
        t: u8,
        dp: &mut Vec<A64>,
        out: &mut Vec<Window>,
    ) {
        macro_rules! reg {
            ($($n:literal)*) => {
                match rows.q {
                    $($n if $n <= REG16 => return reg16::<$n>(p, sd, rows, dsq, t, out),)*
                    _ => {}
                }
            };
        }
        reg!(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24);
        mem16(p, sd, rows, dsq, t, dp, out);
    }

    /// The row in registers: `Q` vectors.
    #[allow(clippy::needless_range_loop)]
    fn reg16<const Q: usize>(
        p: &SsvParams,
        sd: &ScoreData,
        rows: &SsvRows,
        dsq: &[u8],
        t: u8,
        out: &mut Vec<Window>,
    ) {
        let costs = v16s(&rows.buf);
        let l = dsq.len();
        let zero = V16::splat(0);
        let xbv = V16::splat(p.xb());
        let biasv = V16::splat(p.bias);
        let mut dp = [zero; Q];
        let mut i = 1;
        while i <= l {
            let x = dsq[i - 1] as usize;
            let cost: &[V16; Q] = costs[x * Q..(x + 1) * Q].try_into().unwrap();
            let mut mpv = dp[Q - 1].shl1(0);
            let (mut acc0, mut acc1) = (zero, zero);
            for q in 0..Q {
                let sv = mpv.max(xbv).adds(biasv).subs(cost[q]);
                mpv = dp[q];
                dp[q] = sv;
                if q % 2 == 0 {
                    acc0 = acc0.max(sv);
                } else {
                    acc1 = acc1.max(sv);
                }
            }
            if acc0.max(acc1).hmax() >= t {
                let row: Vec<u8> = dp.iter().flat_map(|v| v.to_array()).collect();
                let (xe, end) = hit_at(&row, p.m, Q, 16);
                dp = [zero; Q];
                let (w, resume) = ssv_seed(p, sd, dsq, i, end, xe as i32);
                out.push(w);
                i = resume;
            }
            i += 1;
        }
    }

    /// The row in memory, for larger models.
    fn mem16(
        p: &SsvParams,
        sd: &ScoreData,
        rows: &SsvRows,
        dsq: &[u8],
        t: u8,
        dp: &mut Vec<A64>,
        out: &mut Vec<Window>,
    ) {
        let n = rows.q * 16;
        let costs = bytes(&rows.buf);
        // two rows, each after a vector of padding: before a row is computed from the
        // previous one, the padding holds the previous row's last vector moved up a lane
        // (0 into lane 0), so the row's first vector reads its predecessors from there
        let w = n + 16;
        dp.clear();
        dp.resize((2 * w).div_ceil(64), A64([0; 64]));
        let (mut a, mut b) = bytes_mut(dp)[..2 * w].split_at_mut(w);
        let (xb, bias) = (p.xb(), p.bias);
        let l = dsq.len();
        let mut i = 1;
        while i <= l {
            let x = dsq[i - 1] as usize;
            let last: [u8; 16] = a[n..n + 16].try_into().unwrap();
            a[..16].copy_from_slice(&V16::from_array(last).shl1(0).to_array());
            let acc = row(&a[..n], &mut b[16..], &costs[x * n..(x + 1) * n], xb, bias);
            std::mem::swap(&mut a, &mut b);
            if acc >= t {
                let (xe, end) = hit_at(&a[16..], p.m, rows.q, 16);
                a[16..].fill(0);
                let (w, resume) = ssv_seed(p, sd, dsq, i, end, xe as i32);
                out.push(w);
                i = resume;
            }
            i += 1;
        }
    }
}

#[cfg(x86simd)]
mod x86 {
    use std::arch::x86_64::*;

    use super::{A64, REG_AVX2, REG_AVX512, SsvRows, hit_at};
    use crate::dp::longtarget::{ScoreData, SsvParams, Window, ssv_seed};

    /// Whether any byte of `acc` is >= the threshold: `acc + (128 - t)` (or `acc - (t - 128)`),
    /// saturating, has its top bit set.
    #[derive(Clone, Copy)]
    struct Thresh {
        add: u8,
        sub: u8,
    }
    impl Thresh {
        fn new(t: u8) -> Thresh {
            if t < 128 {
                Thresh {
                    add: 128 - t,
                    sub: 0,
                }
            } else {
                Thresh {
                    add: 0,
                    sub: t - 128,
                }
            }
        }
    }

    // ---- AVX2 ----

    /// All 32 bytes up one lane, 0 into lane 0.
    #[inline(always)]
    unsafe fn shl1_256(v: __m256i) -> __m256i {
        unsafe {
            let t = _mm256_permute2x128_si256::<0x08>(v, v); // lo = 0, hi = v.lo
            _mm256_alignr_epi8::<15>(v, t)
        }
    }

    #[target_feature(enable = "avx2")]
    pub(super) unsafe fn scan256(
        p: &SsvParams,
        sd: &ScoreData,
        rows: &SsvRows,
        dsq: &[u8],
        t: u8,
        dp: &mut Vec<A64>,
        out: &mut Vec<Window>,
    ) {
        macro_rules! reg {
            ($($n:literal)*) => {
                match rows.q {
                    $($n => return unsafe { reg256::<$n>(p, sd, rows, dsq, t, out) },)*
                    _ => {}
                }
            };
        }
        const _: () = assert!(REG_AVX2 == 10);
        reg!(1 2 3 4 5 6 7 8 9 10);
        unsafe { mem256(p, sd, rows, dsq, t, dp, out) }
    }

    /// The row in registers: `Q` vectors.
    #[allow(clippy::needless_range_loop)]
    #[target_feature(enable = "avx2")]
    unsafe fn reg256<const Q: usize>(
        p: &SsvParams,
        sd: &ScoreData,
        rows: &SsvRows,
        dsq: &[u8],
        t: u8,
        out: &mut Vec<Window>,
    ) {
        // SAFETY: AVX2 is enabled; `cost` points at residue x's Q vectors in `rows` (x < kp,
        // as every digital residue is), and `i - 1 < l`
        unsafe {
            let base = rows.ptr() as *const __m256i;
            let l = dsq.len();
            let zero = _mm256_setzero_si256();
            let xbv = _mm256_set1_epi8(p.xb() as i8);
            let biasv = _mm256_set1_epi8(p.bias as i8);
            let th = Thresh::new(t);
            let (addv, subv) = (
                _mm256_set1_epi8(th.add as i8),
                _mm256_set1_epi8(th.sub as i8),
            );
            let mut dp = [zero; Q];
            let mut i = 1;
            while i <= l {
                let cost = base.add(*dsq.get_unchecked(i - 1) as usize * Q);
                let mut mpv = shl1_256(dp[Q - 1]);
                let (mut acc0, mut acc1) = (zero, zero);
                for q in 0..Q {
                    let sv = _mm256_subs_epu8(
                        _mm256_adds_epu8(_mm256_max_epu8(mpv, xbv), biasv),
                        _mm256_load_si256(cost.add(q)),
                    );
                    mpv = dp[q];
                    dp[q] = sv;
                    if q % 2 == 0 {
                        acc0 = _mm256_max_epu8(acc0, sv);
                    } else {
                        acc1 = _mm256_max_epu8(acc1, sv);
                    }
                }
                let acc = _mm256_max_epu8(acc0, acc1);
                let f = _mm256_subs_epu8(_mm256_adds_epu8(acc, addv), subv);
                if _mm256_movemask_epi8(f) != 0 {
                    let mut row = [A64([0; 64]); REG_AVX2.div_ceil(2)];
                    let rp = row.as_mut_ptr() as *mut __m256i;
                    for (q, v) in dp.iter().enumerate() {
                        _mm256_store_si256(rp.add(q), *v);
                    }
                    let bytes = std::slice::from_raw_parts(rp as *const u8, Q * 32);
                    let (xe, end) = hit_at(bytes, p.m, Q, 32);
                    dp = [zero; Q];
                    let (w, resume) = ssv_seed(p, sd, dsq, i, end, xe as i32);
                    out.push(w);
                    i = resume;
                }
                i += 1;
            }
        }
    }

    /// The row in memory (`dp`), for larger models.
    #[target_feature(enable = "avx2")]
    unsafe fn mem256(
        p: &SsvParams,
        sd: &ScoreData,
        rows: &SsvRows,
        dsq: &[u8],
        t: u8,
        dp: &mut Vec<A64>,
        out: &mut Vec<Window>,
    ) {
        // SAFETY: AVX2 is enabled; `cost` points at residue x's nq vectors in `rows`, `d` at
        // nq vectors in `dp`
        unsafe {
            let nq = rows.q;
            let base = rows.ptr() as *const __m256i;
            let l = dsq.len();
            dp.clear();
            dp.resize((nq * 32).div_ceil(64), A64([0; 64]));
            let d = dp.as_mut_ptr() as *mut __m256i;
            let zero = _mm256_setzero_si256();
            let xbv = _mm256_set1_epi8(p.xb() as i8);
            let biasv = _mm256_set1_epi8(p.bias as i8);
            let th = Thresh::new(t);
            let (addv, subv) = (
                _mm256_set1_epi8(th.add as i8),
                _mm256_set1_epi8(th.sub as i8),
            );
            let mut i = 1;
            while i <= l {
                let cost = base.add(*dsq.get_unchecked(i - 1) as usize * nq);
                let mut mpv = shl1_256(_mm256_load_si256(d.add(nq - 1)));
                let (mut acc0, mut acc1) = (zero, zero);
                let mut q = 0;
                while q + 1 < nq {
                    let sv = _mm256_subs_epu8(
                        _mm256_adds_epu8(_mm256_max_epu8(mpv, xbv), biasv),
                        _mm256_load_si256(cost.add(q)),
                    );
                    mpv = _mm256_load_si256(d.add(q));
                    _mm256_store_si256(d.add(q), sv);
                    acc0 = _mm256_max_epu8(acc0, sv);
                    let sv = _mm256_subs_epu8(
                        _mm256_adds_epu8(_mm256_max_epu8(mpv, xbv), biasv),
                        _mm256_load_si256(cost.add(q + 1)),
                    );
                    mpv = _mm256_load_si256(d.add(q + 1));
                    _mm256_store_si256(d.add(q + 1), sv);
                    acc1 = _mm256_max_epu8(acc1, sv);
                    q += 2;
                }
                if q < nq {
                    let sv = _mm256_subs_epu8(
                        _mm256_adds_epu8(_mm256_max_epu8(mpv, xbv), biasv),
                        _mm256_load_si256(cost.add(q)),
                    );
                    _mm256_store_si256(d.add(q), sv);
                    acc0 = _mm256_max_epu8(acc0, sv);
                }
                let acc = _mm256_max_epu8(acc0, acc1);
                let f = _mm256_subs_epu8(_mm256_adds_epu8(acc, addv), subv);
                if _mm256_movemask_epi8(f) != 0 {
                    let bytes = std::slice::from_raw_parts(d as *const u8, nq * 32);
                    let (xe, end) = hit_at(bytes, p.m, nq, 32);
                    for q in 0..nq {
                        _mm256_store_si256(d.add(q), zero);
                    }
                    let (w, resume) = ssv_seed(p, sd, dsq, i, end, xe as i32);
                    out.push(w);
                    i = resume;
                }
                i += 1;
            }
        }
    }

    // ---- AVX-512 ----

    /// All 64 bytes up one lane, 0 into lane 0.
    #[inline(always)]
    unsafe fn shl1_512(v: __m512i) -> __m512i {
        unsafe {
            // v up one 128-bit lane (qwords [0, 0, v0..v5]), then each lane takes the top
            // byte of the lane below
            let t = _mm512_alignr_epi64::<6>(v, _mm512_setzero_si512());
            _mm512_alignr_epi8::<15>(v, t)
        }
    }

    #[target_feature(enable = "avx512f,avx512bw")]
    pub(super) unsafe fn scan512(
        p: &SsvParams,
        sd: &ScoreData,
        rows: &SsvRows,
        dsq: &[u8],
        t: u8,
        dp: &mut Vec<A64>,
        out: &mut Vec<Window>,
    ) {
        macro_rules! reg {
            ($($n:literal)*) => {
                match rows.q {
                    $($n => return unsafe { reg512::<$n>(p, sd, rows, dsq, t, out) },)*
                    _ => {}
                }
            };
        }
        const _: () = assert!(REG_AVX512 == 24);
        reg!(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24);
        unsafe { mem512(p, sd, rows, dsq, t, dp, out) }
    }

    #[allow(clippy::needless_range_loop)]
    #[target_feature(enable = "avx512f,avx512bw")]
    unsafe fn reg512<const Q: usize>(
        p: &SsvParams,
        sd: &ScoreData,
        rows: &SsvRows,
        dsq: &[u8],
        t: u8,
        out: &mut Vec<Window>,
    ) {
        // SAFETY: AVX-512F/BW are enabled; `cost` points at residue x's Q vectors in `rows`
        unsafe {
            let base = rows.ptr() as *const __m512i;
            let l = dsq.len();
            let zero = _mm512_setzero_si512();
            let xbv = _mm512_set1_epi8(p.xb() as i8);
            let biasv = _mm512_set1_epi8(p.bias as i8);
            let tv = _mm512_set1_epi8(t as i8);
            let mut dp = [zero; Q];
            let mut i = 1;
            while i <= l {
                let cost = base.add(*dsq.get_unchecked(i - 1) as usize * Q);
                let mut mpv = shl1_512(dp[Q - 1]);
                let (mut acc0, mut acc1) = (zero, zero);
                for q in 0..Q {
                    let sv = _mm512_subs_epu8(
                        _mm512_adds_epu8(_mm512_max_epu8(mpv, xbv), biasv),
                        _mm512_load_si512(cost.add(q) as *const _),
                    );
                    mpv = dp[q];
                    dp[q] = sv;
                    if q % 2 == 0 {
                        acc0 = _mm512_max_epu8(acc0, sv);
                    } else {
                        acc1 = _mm512_max_epu8(acc1, sv);
                    }
                }
                let acc = _mm512_max_epu8(acc0, acc1);
                if _mm512_cmpge_epu8_mask(acc, tv) != 0 {
                    let mut row = [A64([0; 64]); REG_AVX512];
                    let rp = row.as_mut_ptr() as *mut __m512i;
                    for (q, v) in dp.iter().enumerate() {
                        _mm512_store_si512(rp.add(q) as *mut _, *v);
                    }
                    let bytes = std::slice::from_raw_parts(rp as *const u8, Q * 64);
                    let (xe, end) = hit_at(bytes, p.m, Q, 64);
                    dp = [zero; Q];
                    let (w, resume) = ssv_seed(p, sd, dsq, i, end, xe as i32);
                    out.push(w);
                    i = resume;
                }
                i += 1;
            }
        }
    }

    #[target_feature(enable = "avx512f,avx512bw")]
    unsafe fn mem512(
        p: &SsvParams,
        sd: &ScoreData,
        rows: &SsvRows,
        dsq: &[u8],
        t: u8,
        dp: &mut Vec<A64>,
        out: &mut Vec<Window>,
    ) {
        // SAFETY: AVX-512F/BW are enabled; `cost` points at residue x's nq vectors in `rows`,
        // `d` at nq vectors in `dp`
        unsafe {
            let nq = rows.q;
            let base = rows.ptr() as *const __m512i;
            let l = dsq.len();
            dp.clear();
            dp.resize(nq, A64([0; 64]));
            let d = dp.as_mut_ptr() as *mut __m512i;
            let zero = _mm512_setzero_si512();
            let xbv = _mm512_set1_epi8(p.xb() as i8);
            let biasv = _mm512_set1_epi8(p.bias as i8);
            let tv = _mm512_set1_epi8(t as i8);
            let mut i = 1;
            while i <= l {
                let cost = base.add(*dsq.get_unchecked(i - 1) as usize * nq);
                let mut mpv = shl1_512(_mm512_load_si512(d.add(nq - 1) as *const _));
                let (mut acc0, mut acc1) = (zero, zero);
                let mut q = 0;
                while q + 1 < nq {
                    let sv = _mm512_subs_epu8(
                        _mm512_adds_epu8(_mm512_max_epu8(mpv, xbv), biasv),
                        _mm512_load_si512(cost.add(q) as *const _),
                    );
                    mpv = _mm512_load_si512(d.add(q) as *const _);
                    _mm512_store_si512(d.add(q) as *mut _, sv);
                    acc0 = _mm512_max_epu8(acc0, sv);
                    let sv = _mm512_subs_epu8(
                        _mm512_adds_epu8(_mm512_max_epu8(mpv, xbv), biasv),
                        _mm512_load_si512(cost.add(q + 1) as *const _),
                    );
                    mpv = _mm512_load_si512(d.add(q + 1) as *const _);
                    _mm512_store_si512(d.add(q + 1) as *mut _, sv);
                    acc1 = _mm512_max_epu8(acc1, sv);
                    q += 2;
                }
                if q < nq {
                    let sv = _mm512_subs_epu8(
                        _mm512_adds_epu8(_mm512_max_epu8(mpv, xbv), biasv),
                        _mm512_load_si512(cost.add(q) as *const _),
                    );
                    _mm512_store_si512(d.add(q) as *mut _, sv);
                    acc0 = _mm512_max_epu8(acc0, sv);
                }
                let acc = _mm512_max_epu8(acc0, acc1);
                if _mm512_cmpge_epu8_mask(acc, tv) != 0 {
                    let bytes = std::slice::from_raw_parts(d as *const u8, nq * 64);
                    let (xe, end) = hit_at(bytes, p.m, nq, 64);
                    for q in 0..nq {
                        _mm512_store_si512(d.add(q) as *mut _, zero);
                    }
                    let (w, resume) = ssv_seed(p, sd, dsq, i, end, xe as i32);
                    out.push(w);
                    i = resume;
                }
                i += 1;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::longtarget::{self as lt, ScoreData, SsvParams};
    use crate::dp::testrand::{Rand, fixture_models, random_seq, resized};
    use crate::{Bg, Mode, OProfile, Profile};

    /// The 16-lane scan with the row in registers (every width up to `REG16`) and in memory,
    /// against node order: MADE1 cut or repeated to Q = 1 to `REG16` + 2 vectors, on random
    /// DNA carrying copies of the consensus, at thresholds from nhmmer's to ones that fire on
    /// most rows.
    #[test]
    fn scan16_every_row_width() {
        let made1 = fixture_models()
            .into_iter()
            .find(|h| h.name == "MADE1")
            .unwrap();
        let mut rng = Rand(0x5eed_0f00_5ca1_0016);
        let (mut windows, mut cases) = (0, 0);
        let mut dp = Vec::new();
        for q in 1..=portable::REG16 + 2 {
            let m = 16 * q - 5;
            let hmm = resized(&made1, m);
            let bg = Bg::new(hmm.alphabet);
            let gm = Profile::config(&hmm, &bg, 100, Mode::Local);
            let om0 = OProfile::convert(&gm);
            let sd = ScoreData::new(&om0);
            let rows = SsvRows::new(&sd, 16);
            assert_eq!(rows.q, q);
            let cons: Vec<u8> = (1..=m)
                .map(|k| {
                    let p = hmm.mat(k);
                    (0..p.len()).max_by(|&a, &b| p[a].total_cmp(&p[b])).unwrap() as u8
                })
                .collect();
            for len in [1, 40, 3000] {
                let mut dsq = random_seq(&mut rng, hmm.alphabet, len);
                for at in [len / 7, len / 2] {
                    let n = cons.len().min(len - at);
                    dsq[at..at + n].copy_from_slice(&cons[..n]);
                }
                let mut om = om0.clone();
                om.reconfig_msv_length(len);
                let sp = SsvParams::new(&om);
                for thresh in [255u8, 200, 160, 110, 60, 1] {
                    let (mut a, mut b) = (Vec::new(), Vec::new());
                    lt::ssv_longtarget_scalar(&om, &sd, &dsq, thresh, &mut a);
                    ssv_scan(&sp, &sd, &rows, &dsq, thresh, &mut dp, &mut b);
                    assert_eq!(a, b, "M={m} Q={q} len {len} thresh {thresh}");
                    windows += a.len();
                    cases += 1;
                }
            }
        }
        assert!(windows > 1000, "{windows} windows in {cases} scans");
    }
}
