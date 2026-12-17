#!/bin/bash
# Recreate the extracted test inputs that cases.tsv points at under data/ (deleted after the
# runs to save space). The other inputs are used in place (poa build dirs, tRNAscan-SE Demo,
# Infernal tutorial, the Meles meles draft MT).
set -euo pipefail
T=${TRNACMP_WORK:?set TRNACMP_WORK to the work dir}
mkdir -p "$T/data"
export MM_LOG=quiet
ADO=$(tol -f dmAdoAnnu1)   # Adonis annua GCA_964200825.2
SQV=$(tol -f mSciVul1)     # Sciurus vulgaris GCA_902686455.2
mmft extract "$ADO" OZ123176.1:300000001-308000000 > "$T/data/ado_8mb.fa"
mmft extract "$SQV" LR738611.1:50000001-58000000 > "$T/data/sqv_8mb.fa"
mmft extract "$SQV" LR822068.1 > "$T/data/sqv_mt.fa"
mmft extract "$SQV" $(for i in $(seq 5 39); do printf 'CACRXJ0200000%02d.1 ' "$i"; done) > "$T/data/sqv_unpl35.fa"
