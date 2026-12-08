# mmhm design: crate layout and core types

Agreed with the user on 2026-12-08, with two decisions:

- **The CLI uses HMMER's program names as subcommands, with HMMER's flags:** `mmhm hmmsearch --tblout
  out.tbl model.hmm seqs.fa`, `mmhm nhmmer ...`, so a pipeline switches by putting `mmhm ` in front.
- **The GitHub remote is ARU-life-sciences/mmhm**, next to mmft and mmst.

This was first written as the proposal the handover asked for before much code was written. `docs/scope.md` says what
mmhm covers; this file says how the code is organised and how it stays faithful to HMMER 3.4.

## Exactness: emulate HMMER's SSE lanes, don't approximate them

The reference is HMMER 3.4 as built in `/software/team301/hmmer-3.4`: `impl_sse`, gcc `-O3`, no
`-march` (so no FMA contraction), with flush-to-zero **and** denormals-are-zero switched on in
`impl_Init()` (`pmmintrin.h` is included unconditionally). Under those conditions every float
result HMMER prints is a deterministic function of IEEE single-precision adds and multiplies in a
known order, so mmhm can reproduce it bit for bit rather than to within 1e-5:

- **Integer filters (SSV/MSV 8-bit, Viterbi 16-bit)** are saturating adds and maxes, which give the
  same answer in any order. Any lane width works: 16 or 32 lanes for MSV, 8 or 16 for Viterbi.
- **Float stages** (Forward/Backward parsers, full Forward/Backward on domain regions, posterior
  decoding, stochastic traceback, optimal accuracy, null2) depend on summation order. HMMER's order
  is the 4-lane striped layout: Q = max(2, ⌈M/4⌉) segments, the serialised D→D passes (fully serial
  when M < 100, early exit otherwise), and its horizontal sums ((a0+a1)+(a2+a3)). mmhm implements
  these kernels **once**, over a small 4-lane float type with three implementations:
  a portable `[f32; 4]` (the reference, and what runs off x86), SSE2, and later AVX2 carrying **two
  independent problems per 256-bit register** (two targets, or two domain regions), which keeps
  each problem's order intact.
- **FTZ/DAZ** are emulated explicitly: subnormal results and inputs become zero. Rust can't safely
  change MXCSR, and this also matters for doubles (an E-value below 2.2e-308 prints as 0 in HMMER,
  which happens for hits over about 1,020 bits).
- **libm**: `logf`/`expf`/`exp`/`log` come from the system glibc in both programs. HMMER's own
  `p7_FLogsum` lookup table and Easel's Knuth RNG (`x = 69069x + 1`, seed 42, reseeded per target)
  are ported exactly.
- **Printing**: tblout uses C `%9.2g`/`%6.1f`. Rust has no `%g`, so mmhm gets a small formatter that
  is tested against C `printf` on millions of values, including the rounding of exact ties.

If something turns out not to be reproducible (a libm difference, say), it is recorded with
counts and falls back to the tolerances in `docs/scope.md`.

## Crate layout

Library first, binary behind the `cli` feature, as in mmft and mmst. File names follow HMMER's
where there is a one-to-one port, so the C source is always one step away.

```
src/
  lib.rs            public API re-exports
  alphabet.rs       Easel digital alphabets (amino, DNA, RNA): K/Kp, symbol map, degeneracies,
                    digitisation (ambiguity codes, '*' and '~', lowercase)
  hmm.rs            Hmm: the model as written in the file (probabilities, STATS, cutoffs, MAXL, ...)
  hmmfile.rs        reader for HMMER3/f and 3/e text (3/a-d if cheap); multi-model files; gzip via mmft's reader
  bg.rs             Background: null1 frequencies, p1, omega, and the 2-state bias-filter HMM
  profile.rs        Profile: log-odds search profile (modelconfig.c): local multihit, ReconfigLength
  oprofile.rs       OProfile: the striped profile (p7_oprofile.c): SSV i8, MSV u8, Viterbi i16,
                    Forward f32 odds, with the text->float->roundf chain HMMER uses
  lanes/            the lane types: portable.rs, sse2.rs, avx2.rs (later); runtime dispatch
  dp/               kernels, one per HMMER file, generic over the lane types
    ssv.rs msv.rs vit.rs fwdback.rs decoding.rs stotrace.rs optacc.rs null2.rs
  logsum.rs         p7_FLogsum table
  random.rs         Easel's fast RNG
  evd.rs            Gumbel and exponential tails (esl_gumbel_surv, esl_exp_surv/logsurv)
  domaindef.rs      p7_domaindef.c: posterior heuristics, regions, ensemble clustering, envelopes
  pipeline/
    mod.rs          Options (E/T/domE/domT/Z/domZ, F1-F3, --max, cutoffs) and per-thread workspace
    search.rs       p7_Pipeline (hmmsearch/hmmscan)
    longtarget.rs   p7_Pipeline_LongTarget (nhmmer/nhmmscan), milestone 2
  tophits.rs        Hit, Domain, TopHits: sort with HMMER's tie-breaks, thresholds, inclusion
  tblout.rs         --tblout / --domtblout writers, and the C printf formatter
  seq.rs            DigitalSeq built from mmft records
  main.rs           (feature cli) the mmhm binary: `mmhm hmmsearch|nhmmer|hmmscan|nhmmscan`
tests/              golden.rs (byte comparison with tests/data/golden), stage tests against pyhmmer
                    values, CLI tests; tests/data holds the fixtures and regen.sh
```

## Core types

```rust
pub enum Alphabet { Amino, Dna, Rna }           // K = 20 or 4; Kp = 29 or 18 (Easel order)

pub struct Hmm {                                 // as read; immutable once parsed
    pub name: String, pub acc: Option<String>, pub desc: Option<String>,
    pub alphabet: Alphabet, pub m: usize,
    pub mat: Vec<f32>, pub ins: Vec<f32>,        // emission probabilities, nodes 0..=M, K per node
    pub t: Vec<[f32; 7]>,                        // MM MI MD IM II DM DD per node
    pub compo: Option<Vec<f32>>,
    pub stats: Stats,                            // MSV/Viterbi (mu, lambda), Forward (tau, lambda)
    pub cutoffs: Cutoffs,                        // GA/TC/NC, each Option<(f32, f32)>
    pub max_length: Option<usize>,               // MAXL; computed as HMMER does if absent (3/e DNA)
    pub consensus: Option<Vec<u8>>, pub rf: .., pub mm: .., pub cs: .., pub map: ..,
    pub nseq: Option<u32>, pub effn: Option<f32>, pub checksum: Option<u32>,
}

pub struct Profile  { /* log-odds tsc/rsc/xsc, mode, L; built by Profile::configure(&Hmm, &Background, L) */ }
pub struct OProfile { /* striped scores for SSV/MSV/Viterbi/Forward + evparam + cutoffs; from &Profile */ }
pub struct DigitalSeq { pub name: String, pub acc: Option<String>, pub desc: Option<String>,
                        pub dsq: Vec<u8> /* sentinels at 0 and L+1, as Easel */ }

pub struct Pipeline { opts: Options, ws: Workspace /* DP matrices reused across targets */ }
impl Pipeline {
    pub fn search(&mut self, om: &OProfile, bg: &Background, seq: &DigitalSeq, hits: &mut TopHits);
}
pub struct Hit    { /* name, acc, desc, score, pre/sum scores, lnP, domain-count stats, flags, domains */ }
pub struct Domain { /* env/ali coords, scores, bias, lnP, hmm coords, posterior acc, reported/included */ }
pub struct TopHits { /* hits; sort, apply thresholds (Z, domZ), write tblout/domtblout */ }
```

`Hmm`, `Profile` and `OProfile` are shared read-only across threads; each thread owns a
`Pipeline` (its matrices and RNG), as HMMER's worker threads do. For rep, the library entry point
is "parse models once, then `search` sequences in memory", with no files in between.

## Dependencies

`mmft` (FASTA/FASTQ/GenBank input, gzip/BGZF/zstd, parallel reading), `rayon`, `memchr`; `clap` 4
derive behind `cli`. No C, no build script. SIMD through `std::arch` with runtime detection.

## Where the per-stage reference values come from

pyhmmer 0.12.3 (venv at `/lustre/scratch122/tol/teams/blaxter/users/mb39/mmhm/pyhmmer-venv`)
exposes the striped MSV/SSV bytes and Forward floats (`rbv`, `sbv`, `rfv`, `tfv`, `xf`), the
`msv_filter`/`ssv_filter` scores and the full pipeline. It does not expose the Viterbi words or
the scores of the later stages. For those, small C drivers are linked against `libhmmer.a` in the
reference tree, so they use the same build as the binaries. Their outputs are kept as small TSV
fixtures, so `cargo test` needs neither pyhmmer nor HMMER.

## Order of work (milestone 1)

1. `alphabet`, `hmm`, `hmmfile`: parse every fixture; check against `hmmstat` and pyhmmer.
2. `bg`, `profile`, `oprofile`: compare every score array with pyhmmer's and the C drivers' (exact).
3. Integer filters, then the bias filter: per-target scores identical to the reference on the fixtures.
4. Forward/Backward parsers, then domain definition, null2, optimal accuracy: bit-identical.
5. `evd`, `tophits`, `tblout`: the golden tables byte-identical apart from the trailer lines
   (`# Option settings`, `# Current dir`, `# Date`, which vary between HMMER runs too).
6. The CLI: `mmhm hmmsearch`.
