#!/usr/bin/env bash
# Closed arithmetic controls. No externally supplied points or challenges.
set -euo pipefail
cd "$(dirname "$0")"
if [[ $# -gt 1 || (${1:-} != "" && ${1:-} != --small && ${1:-} != --verify) ]]; then
    echo 'usage: ./replay.sh [--small|--verify]' >&2
    exit 2
fi
src=$PWD
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
sha256sum -c sources.sha256
export OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 OMP_DYNAMIC=FALSE
base=../p61_dickson_coefficients_20261215
sed '/^use std::io/d; /^fn main()/,$d' ../p61_dickson_m7_20261127/p61_audit.rs > "$d/combined.rs"
sed '/^#\[derive(Default, Clone, Debug, PartialEq)\]/,$d' "$base/coefficients.rs" >> "$d/combined.rs"
cat proof.rs >> "$d/combined.rs"
rs=(--edition 2021 -O -C overflow-checks=yes -D warnings -A dead-code)
sed '/^struct Count {$/,$d' "$base/independent.cpp" > "$d/combined.cpp"
cat verify.cpp >> "$d/combined.cpp"
cpp=(-std=c++20 -O3 -fopenmp -Wall -Wextra -Werror)
sed '/^use std::io/d; /^use std::collections::HashSet/d; /^fn main()/,$d' ../p61_dickson_m7_20261127/p61_audit.rs > "$d/stress.rs"
sed '/^fn main()/,$d; /^fn visit(/,/^}/d; /^fn parts(/,/^}/d; s/1 << 29/1 << 8/; s/2353329126/45/' proof.rs >> "$d/stress.rs"
cat stress.rs >> "$d/stress.rs"
sed '/^use std::io/d; /^fn main()/,$d' ../p61_dickson_m7_20261127/p61_audit.rs > "$d/addresses.rs"
sed '/^#\[derive(Default)\]/,$d' "$base/coefficients.rs" >> "$d/addresses.rs"
cat addresses.rs >> "$d/addresses.rs"

# Use a private copy per executable. Recheck after both positive and
# deliberate negative tests, and propagate timeout or unexpected failure.
run_check() {
    local bin=$1 out=$2 log=$3 wanted=${4:-0} status=0
    cp "$bin" "$bin.run"
    chmod 500 "$bin.run"
    cmp "$bin" "$bin.run"
    sha256sum "$bin.run" > "$bin.before"
    (ulimit -c 0; ulimit -v 14680064; timeout 1800 "./$bin.run") > "$out" 2> "$log" || status=$?
    sha256sum --quiet -c "$bin.before"
    cmp "$bin" "$bin.run"
    rm "$bin.run"
    if [[ $status != "$wanted" ]]; then
        cat "$log" >&2
        echo "Unexpected status $status in $bin" >&2
        exit 1
    fi
}
compare_terminal() {
    local result=$1 stages=$2
    # Compare the two stream evaluations separately as strings, without
    # rounding the 61-bit values through floating point.
    local actual expected
    actual=$(tail -1 "$result" | cut -d, -f3-5)
    expected=$(tail -3 "$stages" | cut -d, -f2 | paste -sd, -)
    [[ "$actual" == "$expected" ]]
}
for mode in optimized checked; do
    mkdir "$d/$mode"
    r=("${rs[@]}")
    c=("${cpp[@]}" -DSMALL)
    if [[ $mode == checked ]]; then
        r+=(-C debug-assertions=yes)
        c+=(-O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
    fi
    rustc "${r[@]}" --cfg small "$d/combined.rs" -o "$d/$mode/tiny"
    g++ "${c[@]}" "$d/combined.cpp" -o "$d/$mode/verify"
    rustc "${r[@]}" "$d/stress.rs" -o "$d/$mode/stress"
    rustc "${r[@]}" bounds.rs -o "$d/$mode/bounds"
    rustc "${r[@]}" --cfg small "$d/addresses.rs" -o "$d/$mode/smalladdr"
    rustc "${r[@]}" "$d/addresses.rs" -o "$d/$mode/fulladdr"
    (
        cd "$d/$mode"
        run_check tiny proof.csv stages.csv
        cmp proof.csv "$src/tiny-proof.csv"
        cmp stages.csv "$src/tiny-stages.csv"
        run_check verify sums.csv verify.log
        cmp sums.csv "$src/tiny-sums.csv"
        compare_terminal sums.csv stages.csv
        run_check stress test.csv stress-stages.csv
        cmp stress-stages.csv "$src/stress-stages.csv"
        sha256sum -c "$src/stress.sha256"
        run_check bounds bounds.csv bounds.log
        cmp bounds.csv "$src/bounds.csv"
        for f in tiny panel; do
            tag=smalladdr
            if [[ $f == panel ]]; then tag=fulladdr; fi
            run_check "$tag" "$f.csv" "$f-packed.csv"
            cmp "$f.csv" "$src/$base/$f.csv"
            cmp "$f-packed.csv" "$src/$f-packed.csv"
        done
        # The last change is invisible to a verifier checking only
        # the terminal value. The extra tiny oracle must reject it.
        for bad in '2s/,34$/,33/' '62s/,0,0,0,0,0$/,0,0,1,0,0/'; do
            sed "$bad" "$src/tiny-proof.csv" > proof.csv
            run_check verify invalid.csv invalid.log 1
            test ! -s invalid.csv
            grep -q '^fixed-panel verification failed:' invalid.log
        done
        echo "$mode tiny, stress, packed addresses, negative tests and ledger passed"
    )
done
if [[ ${1:-} == --small ]]; then
    echo 'Skipping the large scans.'
    exit 0
fi
g++ "${cpp[@]}" "$d/combined.cpp" -o "$d/verifier"
if [[ ${1:-} != --verify ]]; then
    rustc "${rs[@]}" "$d/combined.rs" -o "$d/producer"
    (cd "$d"; run_check producer proof.csv stages.csv)
    cmp "$d/proof.csv" proof.csv
    cmp "$d/stages.csv" stages.csv
    echo 'Full producer matched.'
else
    cp proof.csv "$d/"
fi
(cd "$d"; run_check verifier sums.csv verifier.log)
cmp "$d/sums.csv" sums.csv
compare_terminal "$d/sums.csv" stages.csv
echo 'Both full terminal evaluations checked.'
