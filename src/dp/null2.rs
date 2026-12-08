//! The null2 model (`impl_sse/null2.c`): residue odds f'(x)/f(x) of the composition a domain's
//! alignment used, for the bias correction.

use crate::dp::f4::F4;
use crate::dp::fwdback::{FMatrix, rvec, xc};
use crate::float::ftz;
use crate::oprofile::{OProfile, nqf};
use crate::trace::{St, Trace};

/// Expected state usage: M and I per segment, and N, C, J (as frequencies after `finish`).
struct Usage {
    m: Vec<F4>,
    i: Vec<F4>,
    n: f32,
    c: f32,
    j: f32,
}

impl Usage {
    /// Divide by the residue count, then the odds for every residue code.
    fn finish(mut self, om: &OProfile, ld: usize) -> Vec<f32> {
        let norm = (1.0 / ld as f32 as f64) as f32;
        let sv = F4::splat(norm);
        for v in self.m.iter_mut().chain(self.i.iter_mut()) {
            *v = v.mul_ftz(sv);
        }
        self.n = ftz(self.n * norm);
        self.c = ftz(self.c * norm);
        self.j = ftz(self.j * norm);
        let xfactor = self.n + self.c + self.j;
        let abc = om.abc;
        let (k, kp) = (abc.k(), abc.kp());
        let mut null2 = vec![0f32; kp];
        for (x, out) in null2.iter_mut().enumerate().take(k) {
            let mut sv = F4::zero();
            for q in 0..self.m.len() {
                sv = sv.plus(self.m[q].mul_ftz(rvec(om, x as u8, q)));
                sv = sv.plus(self.i[q]); // insert odds implicitly 1.0
            }
            *out = sv.hsum() + xfactor;
        }
        // esl_abc_FAvgScVec: degenerate codes get the mean over the residues they stand for
        for x in k + 1..=kp - 3 {
            let mask = abc.degeneracy(x as u8);
            let mut r = 0f32;
            for (y, &v) in null2.iter().enumerate().take(k) {
                if mask & (1 << y) != 0 {
                    r += v;
                }
            }
            null2[x] = ftz(r / abc.ndegen(x as u8) as f32);
        }
        null2[k] = 1.0;
        null2[kp - 2] = 1.0;
        null2[kp - 1] = 1.0;
        null2
    }
}

/// `p7_Null2_ByExpectation`: from a posterior matrix (as `decoding` leaves it), weighting each
/// emission vector by its expected use over the domain's residues.
pub fn null2_by_expectation(om: &OProfile, pp: &FMatrix) -> Vec<f32> {
    let (l, nq) = (pp.l, nqf(om.m));
    let row = |i: usize, s: usize| -> Vec<F4> { (0..nq).map(|q| pp.dp[pp.at(i, q) + s]).collect() };
    let mut u = Usage {
        m: row(1, 0),
        i: row(1, 2),
        n: pp.xmx[1][xc::N],
        c: pp.xmx[1][xc::C],
        j: pp.xmx[1][xc::J],
    };
    for i in 2..=l {
        for q in 0..nq {
            let a = pp.at(i, q);
            u.m[q] = pp.dp[a].plus(u.m[q]);
            u.i[q] = pp.dp[a + 2].plus(u.i[q]);
        }
        u.n += pp.xmx[i][xc::N];
        u.c += pp.xmx[i][xc::C];
        u.j += pp.xmx[i][xc::J];
    }
    u.finish(om, l)
}

/// `p7_Null2_ByTrace`: from the states one sampled trace used between trace positions
/// `zstart..=zend`. As in HMMER, residues emitted by I_k are counted with M_k.
pub fn null2_by_trace(om: &OProfile, tr: &Trace, zstart: usize, zend: usize) -> Vec<f32> {
    let nq = nqf(om.m);
    let mut m = vec![[0f32; 4]; nq];
    let (mut n, mut c, mut j) = (0f32, 0f32, 0f32);
    let mut ld = 0usize;
    for z in zstart..=zend {
        if tr.i[z] == 0 {
            continue;
        }
        ld += 1;
        if tr.k[z] > 0 {
            let k = tr.k[z] as usize;
            m[(k - 1) % nq][(k - 1) / nq] += 1.0;
        } else {
            match tr.st[z] {
                St::N => n += 1.0,
                St::C => c += 1.0,
                St::J => j += 1.0,
                _ => {}
            }
        }
    }
    let u = Usage {
        m: m.into_iter().map(F4::from_array).collect(),
        i: vec![F4::zero(); nq],
        n,
        c,
        j,
    };
    u.finish(om, ld)
}
