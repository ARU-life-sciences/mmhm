//! Clustering an ensemble of sampled domain coordinates (`p7_spensemble.c`) into domain
//! envelopes, with Easel's single-linkage clustering (`esl_cluster_SingleLinkage`).

#[derive(Clone, Copy, Debug, Default)]
pub struct SpCoord {
    /// Sample (trace) index for samples; cluster index for clusters.
    pub idx: usize,
    pub i: i32,
    pub j: i32,
    pub k: i32,
    pub m: i32,
    pub prob: f32,
}

#[derive(Clone, Debug, Default)]
pub struct SpEnsemble {
    pub nsamples: usize,
    pub sp: Vec<SpCoord>,
    assignment: Vec<usize>,
    /// Clusters kept, ordered by start.
    pub sigc: Vec<SpCoord>,
}

pub struct LinkParams {
    pub min_overlap: f32,
    pub of_smaller: bool,
    pub max_diagdiff: i32,
}

impl SpEnsemble {
    /// `p7_spensemble_Reuse`.
    pub fn reuse(&mut self) {
        self.nsamples = 0;
        self.sp.clear();
        self.sigc.clear();
    }

    /// `p7_spensemble_Add`: domain i..j (sequence), k..m (model) from sample `sampleidx`.
    pub fn add(&mut self, sampleidx: usize, i: i32, j: i32, k: i32, m: i32) {
        assert!(sampleidx <= self.nsamples, "sample index out of order");
        if sampleidx == self.nsamples {
            self.nsamples += 1;
        }
        self.sp.push(SpCoord {
            idx: sampleidx,
            i,
            j,
            k,
            m,
            prob: 0.0,
        });
    }

    /// `p7_spensemble_Cluster`: returns the number of clusters kept in `sigc`.
    pub fn cluster(&mut self, lp: &LinkParams, min_posterior: f32, min_endpointp: f32) -> usize {
        let nc = single_linkage(&self.sp, |a, b| link(a, b, lp), &mut self.assignment);
        self.sigc.clear();
        // each cluster's members, in sample order (one pass, not one per cluster)
        let mut start = vec![0usize; nc + 1];
        for &c in &self.assignment {
            start[c + 1] += 1;
        }
        for c in 0..nc {
            start[c + 1] += start[c];
        }
        let mut fill = start.clone();
        let mut order = vec![0usize; self.sp.len()];
        for (h, &c) in self.assignment.iter().enumerate() {
            order[fill[c]] = h;
            fill[c] += 1;
        }
        let mut epc: Vec<i32> = Vec::new();
        for c in 0..nc {
            let members = || order[start[c]..start[c + 1]].iter().map(|&h| &self.sp[h]);
            let mut ninc = 0usize;
            let mut idx_of_last = usize::MAX;
            for s in members() {
                if s.idx != idx_of_last {
                    ninc += 1;
                }
                idx_of_last = s.idx;
            }
            if (ninc as f32 / self.nsamples as f32) < min_posterior {
                continue;
            }
            let (mut imin, mut imax, mut jmin, mut jmax) = (0, 0, 0, 0);
            let (mut kmin, mut kmax, mut mmin, mut mmax) = (0, 0, 0, 0);
            for s in members() {
                if imin == 0 {
                    (imin, imax, jmin, jmax) = (s.i, s.i, s.j, s.j);
                    (kmin, kmax, mmin, mmax) = (s.k, s.k, s.m, s.m);
                } else {
                    imin = imin.min(s.i);
                    imax = imax.max(s.i);
                    jmin = jmin.min(s.j);
                    jmax = jmax.max(s.j);
                    kmin = kmin.min(s.k);
                    kmax = kmax.max(s.k);
                    mmin = mmin.min(s.m);
                    mmax = mmax.max(s.m);
                }
            }
            let thresh = (ninc as f32 * min_endpointp).ceil() as i32;
            // the most extreme endpoint with at least min_endpointp support, else the mode
            let mut best = |lo: i32, hi: i32, get: &dyn Fn(&SpCoord) -> i32, from_low: bool| {
                epc.clear();
                epc.resize((hi - lo + 1) as usize, 0);
                for s in members() {
                    epc[(get(s) - lo) as usize] += 1;
                }
                let order: Box<dyn Iterator<Item = i32>> = if from_low {
                    Box::new(lo..=hi)
                } else {
                    Box::new((lo..=hi).rev())
                };
                for v in order {
                    if epc[(v - lo) as usize] >= thresh {
                        return v;
                    }
                }
                let mut b = 0;
                for (z, &n) in epc.iter().enumerate().skip(1) {
                    if n > epc[b] {
                        b = z;
                    }
                }
                lo + b as i32
            };
            let best_i = best(imin, imax, &|s| s.i, true);
            let best_k = best(kmin, kmax, &|s| s.k, true);
            let best_j = best(jmin, jmax, &|s| s.j, false);
            let best_m = best(mmin, mmax, &|s| s.m, false);
            if best_i > best_j || best_k > best_m {
                continue;
            }
            self.sigc.push(SpCoord {
                idx: c,
                i: best_i,
                j: best_j,
                k: best_k,
                m: best_m,
                prob: ninc as f32 / self.nsamples as f32,
            });
        }
        // qsort by start; glibc 2.35's qsort is a merge sort, so ties keep their order
        self.sigc.sort_by_key(|s| s.i);
        self.sigc.len()
    }
}

/// `link_spsamples`. The model overlap leaves out the +1 of the sequence overlap, as HMMER does.
fn link(h1: &SpCoord, h2: &SpCoord, p: &LinkParams) -> bool {
    let pick = |a: i32, b: i32| if p.of_smaller { a.min(b) } else { a.max(b) };
    let nov = h1.j.min(h2.j) - h1.i.max(h2.i) + 1;
    // (no overlap is a ratio of 0 or less: the division can't pass a positive threshold)
    if nov <= 0 && p.min_overlap > 0.0 {
        return false;
    }
    let n = pick(h1.j - h1.i + 1, h2.j - h2.i + 1);
    if (nov as f32 / n as f32) < p.min_overlap {
        return false;
    }
    let nov = h1.m.min(h2.m) - h1.k.max(h2.k);
    let n = pick(h1.m - h1.k + 1, h2.m - h2.k + 1);
    if (nov as f32 / n as f32) < p.min_overlap {
        return false;
    }
    ((h1.i - h1.k) - (h2.i - h2.k)).abs() <= p.max_diagdiff
        || ((h1.j - h1.m) - (h2.j - h2.m)).abs() <= p.max_diagdiff
}

/// `esl_cluster_SingleLinkage`, with its stack order (cluster numbers depend on it).
fn single_linkage<T>(v: &[T], linked: impl Fn(&T, &T) -> bool, c: &mut Vec<usize>) -> usize {
    let n = v.len();
    let mut a: Vec<usize> = (0..n).rev().collect();
    let mut b: Vec<usize> = Vec::with_capacity(n);
    c.clear();
    c.resize(n, 0);
    let mut nc = 0;
    while let Some(x) = a.pop() {
        b.push(x);
        while let Some(x) = b.pop() {
            c[x] = nc;
            let mut i = a.len();
            while i > 0 {
                i -= 1;
                if linked(&v[x], &v[a[i]]) {
                    let w = a[i];
                    let last = a.len() - 1;
                    a[i] = a[last];
                    a.pop();
                    b.push(w);
                }
            }
        }
        nc += 1;
    }
    nc
}
