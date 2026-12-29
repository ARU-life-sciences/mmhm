#!/bin/bash
# Build every generated input that datasets.tsv names under $DATA (NATIVE_DATA; default the
# port's Lustre data dir). Three kinds:
#   1. synthetic edge cases and configuration copies: gen_native_data.py (seeded, from
#      tRNAscan-SE's Demo files and Infernal's tutorial tRNAs only); about 200 MB, most of it
#      the three chunking files of over 50 Mb;
#   2. the four extracts of the first harness (../make_data.sh, via tol and mmft);
#   3. public genomes from the farm's copy of NCBI nt (blastdbcmd): archaea with noncanonical
#      introns (Pyrobaculum aerophilum) and a thaumarchaeon (Nitrosopumilus maritimus),
#      E. coli K-12 (bacterial, with tRNA-SeC), and four mitogenomes for the -g genetic codes
#      (yeast, fly, sea urchin, opossum).
# The other inputs of datasets.tsv are used in place (tRNAscan-SE Demo, Infernal tutorial,
# poa build dirs, the Meles meles draft MT). Run it as a job (bq); it takes a few minutes.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
DATA=${NATIVE_DATA:-/lustre/scratch122/tol/teams/blaxter/users/mb39/trnascan_port/data}
mkdir -p "$DATA"
export MM_LOG=quiet

python3 "$here/gen_native_data.py" "$DATA" "$@"

# the first harness's extracts: make_data.sh writes into $TRNACMP_WORK/data
tmpw=$(mktemp -d "$DATA/.mkdata.XXXXXX")
trap 'rm -rf "$tmpw"' EXIT
TRNACMP_WORK=$tmpw "$here/../make_data.sh"
mv "$tmpw"/data/*.fa "$DATA/"

BDC=${BLASTDBCMD:-/software/team301/ncbi-blast-2.16.0+/bin/blastdbcmd}
NT=${NT_DB:-/lustre/scratch122/tol/resources/nt/latest/nt}
fetch() {   # fetch NAME ACCESSION: one record, its own defline only
    "$BDC" -db "$NT" -entry "$2" -target_only -outfmt '%f' -line_length 60 > "$DATA/$1.fa" 2> "$DATA/.$1.err" || true
    grep -q '^>' "$DATA/$1.fa" || { echo "fetch $1 ($2) failed:" >&2; cat "$DATA/.$1.err" >&2; exit 1; }
    rm -f "$DATA/.$1.err"
}
fetch pae AE009441.1        # Pyrobaculum aerophilum IM2, crenarchaeon, many noncanonical introns
fetch nmar CP000866.1       # Nitrosopumilus maritimus SCM1, thaumarchaeon
fetch eco U00096.3          # Escherichia coli K-12 MG1655
fetch scer_mt KP263414.1    # Saccharomyces cerevisiae S288C mitogenome (gcode.ystmito)
fetch dmel_mt U37541.1      # Drosophila melanogaster mitogenome (gcode.invmito)
fetch spur_mt X12631.1      # Strongylocentrotus purpuratus mitogenome (gcode.echdmito)
fetch dvir_mt Z29573.1      # Didelphis virginiana mitogenome (gcode.marsumito)
ls -l "$DATA"
