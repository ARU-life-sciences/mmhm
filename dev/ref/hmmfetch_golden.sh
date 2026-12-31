#!/usr/bin/env bash
# Regenerates tests/data/ref/hmmfetch.txt.gz: HMMER 3.4's hmmfetch on the fixture models
# (tests/data/models/*.hmm and tests/data/fetch/*), for tests/hmmfetch.rs.
#
# Each case runs in a fresh folder holding copies of those files, so commands name them bare.
# A case is one or more steps (`=> ARGS`, `=> <FILE ARGS` reads FILE on stdin), run in order in
# the same folder. Per step: the exit status, stdout, stderr (without blank lines and
# `Error: `) and every file the step created or changed. A text of more than 2,000 bytes is
# kept as its POSIX `cksum` (CRC and length), as is every SSI index; a text without a final
# newline gets one and a `=- nonl` line. `=> !ARGS` marks a step whose messages are
# clap's in mmhm (option errors): only its status is compared.
#
# Usage: HMMER=/path/to/hmmer-3.4/src dev/ref/hmmfetch_golden.sh   (HMMER: a built HMMER 3.4's src/)
set -euo pipefail
HMMER=${HMMER:?set HMMER to the src/ folder of a built HMMER 3.4}
here=$(cd "$(dirname "$0")/../.." && pwd)
data=$here/tests/data
work=$(mktemp -d "$here/target/hmmfetch_golden.XXXXXX")
trap 'rm -rf "$work"' EXIT
golden=$work/golden.txt
: > "$golden"

show() { # show FILE: the text, or its cksum when long (or an SSI index)
    if [[ $1 != *.ssi ]] && [ "$(wc -c < "$1")" -le 2000 ]; then
        cat "$1"
        # a text without a final newline (`Working...    ` before an error)
        if [ -n "$(tail -c1 "$1")" ]; then printf '\n=- nonl\n'; fi
    else
        echo "=~ cksum $(cksum < "$1")"
    fi
}

sums() { # one line per file of the case folder: name and cksum
    (cd "$work/case" && for f in *; do echo "$f $(cksum < "$f")"; done)
}

case_start() {
    rm -rf "$work/case"
    mkdir "$work/case"
    cp "$data"/models/*.hmm "$data"/fetch/* "$work/case/"
    echo "== $1" >> "$golden"
}

step() { # step [<FILE] [!] ARGS...
    local stdin=/dev/null mark=""
    if [[ $1 == "<"* ]]; then stdin=$work/case/${1#<}; mark="<${1#<} "; shift; fi
    if [[ $1 == "!" ]]; then mark="$mark!"; shift; fi
    echo "=> $mark$*" >> "$golden"
    sums > "$work/before"
    local st=0
    (cd "$work/case" && "$HMMER/hmmfetch" "$@" < "$stdin" > "$work/stdout" 2> "$work/stderr") || st=$?
    sums > "$work/after"
    {
        echo "=- status $st"
        echo "=- stdout"
        show "$work/stdout"
        echo "=- stderr"
        grep -v '^$' "$work/stderr" | sed 's/^Error: //' || true
        # files made or changed by the step
        comm -13 "$work/before" "$work/after" | while read -r f _; do
            echo "=- file $f"
            show "$work/case/$f"
        done
    } >> "$golden"
}

# every model by name and by accession, from every fixture file (no index)
for f in mixed_protein.hmm mixed_dna.hmm RRM_1.3e.hmm AATase.hmm te_hat42.hmm legacy_3a.hmm legacy_3c.hmm; do
    case_start "keys_$f"
    for k in $(grep -E '^(NAME|ACC) ' "$data/models/$f" "$data/fetch/$f" 2>/dev/null | awk '{print $2}'); do
        step "$f" "$k"
    done
done

case_start single_files
step -o out.hmm mixed_protein.hmm fn3
step -O mixed_protein.hmm PF00069.17
step "<fn3.hmm" - fn3
step "<mixed_protein.hmm" - PF02162.8
step mixed_protein.hmm nope
step dupname.hmm XYPPX
step nofile.hmm fn3

case_start alphabets_and_truncation
step mixed_abc.hmm XYPPX
step mixed_abc.hmm ecori
step mixed_abc.hmm M1
step -f mixed_abc.hmm keys.txt
step trunc.hmm XYPPX
step trunc.hmm M1
step -f trunc.hmm keys.txt

case_start keyfile_scan
step -f mixed_protein.hmm keys.txt
step -f -o out.hmm mixed_protein.hmm keys.txt
step -f mixed_protein.hmm keys_missing.txt
step -f mixed_protein.hmm keys_dup.txt
step "<keys.txt" -f mixed_protein.hmm -
step "<mixed_protein.hmm" -f - keys.txt
step -f - -
step -f mixed_protein.hmm nokeys.txt
step -f mixed_dna.hmm keys.txt

case_start keyfile_ssi
step --index mixed_protein.hmm
step -f mixed_protein.hmm keys.txt
step -f -o out.hmm mixed_protein.hmm keys.txt
step -f mixed_protein.hmm keys_missing.txt
step -f -o out2.hmm mixed_protein.hmm keys_dup.txt
step mixed_protein.hmm PF00076.13
step mixed_protein.hmm XYPPX
step mixed_protein.hmm nope
step --index mixed_protein.hmm
step "<keys.txt" -f mixed_protein.hmm -

case_start index_files
step --index mixed_dna.hmm
step mixed_dna.hmm DF0000629.2
step --index legacy_3a.hmm
step legacy_3a.hmm XYPPX
step --index legacy_3c.hmm
step --index RRM_1.3e.hmm
step --index te_hat42.hmm
step --index AATase.hmm
step AATase.hmm PF07247.17

case_start index_errors
step --index dupname.hmm
step --index dupacc.hmm
step --index mixed_abc.hmm
step --index trunc.hmm
step --index -
step --index mixed_protein.hmm fn3
step --index nofile.hmm
step mixed_protein.hmm
step mixed_protein.hmm fn3 globins4
step ! --index -f mixed_protein.hmm keys.txt
step ! -O -f mixed_protein.hmm keys.txt
step ! -o x.hmm -O mixed_protein.hmm fn3
step ! --index -o x.hmm mixed_protein.hmm

gzip -9 -n < "$golden" > "$data/ref/hmmfetch.txt.gz"
echo "$(grep -c '^=> ' "$golden") steps in $(grep -c '^== ' "$golden") cases written to tests/data/ref/hmmfetch.txt.gz"
