#!/usr/bin/env python3
"""Print one line per model, as HMMER 3.4 (through pyhmmer) parses it, for comparison with
mmhm's `examples/hmm_dump.rs`. Every float is printed as its exact bit pattern, and the big
arrays as a checksum of their f32 bit patterns in node-major order: sum of bits[i] * (2i+1)
mod 2^64, which changes with any single value. Equal lines mean bit-identical models.

usage: hmm_dump.py MODELS.hmm [...]   (needs pyhmmer; see docs/design.md for the venv)
"""
import struct
import sys

import numpy as np
import pyhmmer.plan7 as p7


def wsum(arr) -> str:
    b = np.ascontiguousarray(np.asarray(arr, dtype=np.float32)).ravel().view(np.uint32).astype(np.uint64)
    w = np.arange(b.size, dtype=np.uint64) * np.uint64(2) + np.uint64(1)
    with np.errstate(over="ignore"):
        return f"{int((b * w).sum(dtype=np.uint64)):016x}"


def bits(x) -> str:
    return struct.pack("<f", x)[::-1].hex()


def opt(x, f=str) -> str:
    return "-" if x is None else f(x)


def pair(available, a, b) -> str:
    return f"{bits(a)},{bits(b)}" if available else "-"


def s(x):
    return x.decode() if isinstance(x, bytes) else x


for path in sys.argv[1:]:
    with p7.HMMFile(path) as hf:
        for h in hf:
            K = h.alphabet.K
            compo = h.composition
            compo = "-" if compo is None else wsum(compo)
            e = h.evalue_parameters
            ev = ",".join(bits(v) for v in e.as_vector())  # MMU MLAMBDA VMU VLAMBDA FTAU FLAMBDA
            c = h.cutoffs
            alph = {20: "amino", 4: "DNA"}[K] if not h.alphabet.is_rna() else "RNA"
            row = [
                s(h.name), opt(s(h.accession)), opt(s(h.description)), alph, str(h.M),
                opt(h.nseq), opt(h.nseq_effective, bits), opt(h.checksum),
                pair(c.gathering_available(), *(c.gathering or (0, 0))),
                pair(c.trusted_available(), *(c.trusted or (0, 0))),
                pair(c.noise_available(), *(c.noise or (0, 0))),
                ev, compo, wsum(h.match_emissions), wsum(h.insert_emissions), wsum(h.transition_probabilities),
                opt(h.consensus), opt(h.reference), opt(h.model_mask), opt(h.consensus_structure),
            ]
            print("\t".join(row))
