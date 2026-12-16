#!/usr/bin/env bash
# Recompute the four fixed coefficients. No query inputs, network or saved index.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cat <<'PINNED' | sha256sum -c -
925fb43ca9b2f905c14eda697d5a9afe27a7c767bc43e4bbbbfc2af945558314  ../p61_dickson_m7_20261127/p61_audit.rs
c56f1acf5b42e6d2d13a7499d57a26ff41572bd184252affb0446dcce85414e3  ../p61_dickson_multiplicity_20261215/shapes.csv
b55921ab5eebd4ca3d0c18293b39e743bfd4c0eb774bfa5a06c6c6f0bbdfb91d  ../p61_dickson_multiplicity_20261215/spectrum.csv
PINNED
sha256sum -c SHA256SUMS
sed '/^use std::io/d; /^fn main()/,$d' ../p61_dickson_m7_20261127/p61_audit.rs > "$work/check.rs"
cat coefficients.rs >> "$work/check.rs"
rust=(--edition=2021 -O -D warnings -C overflow-checks=yes)
cpp=(-std=c++20 -Wall -Wextra -Werror -O3 -fopenmp)
run_check() {
    local name=$1 out=$2
    (ulimit -v 12582912; timeout 1200 "$work/$name") > "$work/$name.csv" 2> "$work/$name.log" ||
        { cat "$work/$name.log" >&2; return 1; }
    cmp "$work/$name.csv" "$out"
    echo "$name matched $out"
}
rustc "${rust[@]}" audit.rs -o "$work/audit"
run_check audit ledger.csv
rustc "${rust[@]}" -A dead-code --cfg small "$work/check.rs" -o "$work/tiny"
g++ "${cpp[@]}" -DSMALL -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all independent.cpp -o "$work/alt_small"
run_check tiny tiny.csv
run_check alt_small tiny.csv
if [[ ${1:-} == --small ]]; then
    echo 'Small checks and ledger only. The full panel is an input in this mode.'
    exit 0
fi
[[ $# == 0 ]] || exit 2
rustc "${rust[@]}" -A dead-code "$work/check.rs" -o "$work/full"
g++ "${cpp[@]}" independent.cpp -o "$work/alt"
run_check full panel.csv
run_check alt panel.csv
cat "$work"/{tiny,alt_small,full,alt}.log > "$work/diagnostics.txt"
cmp "$work/diagnostics.txt" diagnostics.txt
echo 'Both complete coefficient traversals and diagnostics matched.'
