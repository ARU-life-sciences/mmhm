#!/usr/bin/env python3
"""Copy reference runs from the native corpus into trnascan/tests/data/golden for tests/golden.rs.

  MMHM_TRNASCAN_INSTALL=DIR make_golden.py REF_DIR CASE...

REF_DIR holds one CASE.tar.gz per case (run_native.sh with tRNAscan-SE 2.0.12 on Infernal
1.1.5). For each CASE this writes tests/data/golden/CASE/ with the case's arguments (args,
the cases.tsv text with @NAME turned into the input's file name), exit, stdout, stderr and
every output file of run 1. Two paths are replaced by placeholders, which the test puts back
for its own run: the installation directory by {INSTALL} and the run's temporary directory
by {TMP}. MMHM_TRNASCAN_INSTALL names the installation the reference runs used, as for the
tests. Everything else is kept as tRNAscan-SE wrote it; the test normalises host names,
dates, CPU times and process ids (N1-N5 of dev/trnascan/native/compare_native.py) on both sides.
"""
import csv
import os
import sys
import tarfile

HERE = os.path.dirname(os.path.abspath(__file__))
CASES = os.path.join(HERE, "..", "..", "dev", "trnascan", "native", "cases.tsv")
OUT = os.path.join(HERE, "..", "tests", "data", "golden")
INSTALL = os.environ.get("MMHM_TRNASCAN_INSTALL", "").rstrip("/").encode()


def main():
    if not INSTALL:
        sys.exit("make_golden.py: set MMHM_TRNASCAN_INSTALL to the tRNAscan-SE installation the reference runs used")
    ref, ids = sys.argv[1], sys.argv[2:]
    rows = {r["id"]: r for r in csv.DictReader(open(CASES), delimiter="\t")}
    for cid in ids:
        row = rows[cid]
        tmp = f"/tmp/tsnat.{cid}/tmp".encode()
        dest = os.path.join(OUT, cid)
        os.makedirs(dest, exist_ok=True)
        args = row["args"].replace("{CONF}", "{INSTALL}/tRNAscan-SE.conf")
        args = args.replace("@" + row["dataset"], row["dataset"] + ".fa")
        with open(os.path.join(dest, "args"), "w") as f:
            f.write(args + "\n")
        with tarfile.open(os.path.join(ref, cid + ".tar.gz")) as tf:
            for m in tf.getmembers():
                if not m.isfile() or not m.name.startswith("./run1/") or m.name.endswith("/time"):
                    continue
                name = m.name[len("./run1/"):].replace("files/", "", 1)
                data = tf.extractfile(m).read().replace(tmp, b"{TMP}").replace(INSTALL, b"{INSTALL}")
                with open(os.path.join(dest, name), "wb") as f:
                    f.write(data)
        print(cid, len(os.listdir(dest)), "files")


if __name__ == "__main__":
    main()
