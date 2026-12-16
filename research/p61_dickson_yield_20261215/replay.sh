#!/usr/bin/env bash
# Closed mathematical panel. All public random bytes are already in Git.
set -euo pipefail
cd "$(dirname "$0")"
[[ $# == 0 || ($# == 1 && $1 == --small) ]] || { echo 'usage: ./replay.sh [--small]' >&2; exit 2; }
src=$PWD
d=$(mktemp -d)
export OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE OMP_THREAD_LIMIT=4
trap 'rm -rf -- "$d"' EXIT
sha256sum -c FROZEN
sha256sum -c sources.sha256
sha256sum -c reuse.sha256
base=../p61_dickson_coefficients_20261215
sed '/^use std::io/d; /^fn main()/,$d' ../p61_dickson_m7_20261127/p61_audit.rs > "$d/combined.rs"
sed '/^#\[derive(Default, Clone, Debug, PartialEq)\]/,$d' "$base/coefficients.rs" >> "$d/combined.rs"
sed -n '/^fn visit(/,/^fn first(/p' ../p61_dickson_batch_20261215/proof.rs | sed '$d' >> "$d/combined.rs"
cp seeds.csv "$d/"
cat image.rs >> "$d/combined.rs"
rs=(--edition 2021 -O -C overflow-checks=yes -D warnings -A dead-code)
sed '/^Panel fixed(/,$d' "$base/independent.cpp" > "$d/combined.cpp"
cp ranks.inc "$d/"
cat audit.cpp >> "$d/combined.cpp"
cpp=(-std=c++20 -O3 -fopenmp -Wall -Wextra -Werror)
base=../p61_dickson_coefficients_20261215
sed '/^use std::io/d; /^fn main()/,$d' ../p61_dickson_m7_20261127/p61_audit.rs > "$d/fibres.rs"
sed '/^#\[derive(Default, Clone, Debug, PartialEq)\]/,$d' "$base/coefficients.rs" >> "$d/fibres.rs"
cat fibres.rs >> "$d/fibres.rs"

# Assembly must be byte-identical. Local executables may vary by compiler.
(cd "$d"; head -2 "$src/build.sha256" | sha256sum -c -)
run_checked() {
    local bin=$1 output=$2 limit_mb=$3 limit_s=$4
    cp "$bin" "$bin.run"
    chmod 500 "$bin.run"
    sha256sum "$bin.run" > "$bin.before"
    local rc=0
    (ulimit -c 0; ulimit -v "$((limit_mb*1024))"; timeout "$limit_s" "./$bin.run") > "$output" 2> "$bin.log" || rc=$?
    sha256sum --quiet -c "$bin.before"
    cmp "$bin" "$bin.run"
    rm "$bin.run"
    if [[ $rc != 0 ]]; then cat "$bin.log" >&2; exit "$rc"; fi
}
for mode in optimized checked; do
    work="$d/$mode"
    mkdir "$work"
    rust=("${rs[@]}")
    cxx=("${cpp[@]}")
    if [[ $mode == checked ]]; then
        rust+=(-C debug-assertions=yes)
        cxx+=(-O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
    fi
    rustc "${rust[@]}" seed.rs -o "$work/seeds"
    rustc "${rust[@]}" --cfg small "$d/combined.rs" -o "$work/tiny"
    g++ "${cxx[@]}" -DSMALL "$d/combined.cpp" -o "$work/small"
    rustc "${rust[@]}" "$d/fibres.rs" -o "$work/direct"
    g++ "${cxx[@]}" limits.cpp -lgmpxx -lgmp -o "$work/limits"
    rustc "${rust[@]}" --cfg small stats.rs -o "$work/control"
    rustc "${rust[@]}" explain.rs -o "$work/explain"
    rustc "${rust[@]}" stats.rs -o "$work/stats"
    g++ "${cxx[@]}" shape.cpp -lgmpxx -lgmp -o "$work/shape"
    (
        cd "$work"
        run_checked seeds seeds.csv 512 60
        cmp seeds.csv "$src/seeds.csv"
        cmp seeds.log "$src/ranks.inc"
        run_checked tiny tiny.csv 2048 180
        run_checked small small.csv 2048 180
        cmp small.csv tiny.csv
        sha256sum -c "$src/tiny.sha256"
        run_checked direct fibres.csv 2048 180
        cmp fibres.csv "$src/fibres.csv"
        run_checked limits limits.csv 512 300
        cmp limits.csv "$src/limits.csv"
        run_checked control control.csv 512 180
        cmp control.csv "$src/control.csv"
        cp "$src/panel.csv" .
        run_checked explain explain.csv 512 180
        cmp explain.csv "$src/explain.csv"
        run_checked stats ledger.csv 512 180
        cmp ledger.csv "$src/ledger.csv"
        run_checked shape shape.csv 512 300
        cmp shape.csv "$src/shape.csv"
        echo "$mode seeds, direct controls, confidence and block bounds passed."
    )
done
if [[ ${1:-} == --small ]]; then
    echo 'Reused panel.csv. No large scans.'
    exit 0
fi
rustc "${rs[@]}" "$d/combined.rs" -o "$d/primary"
g++ "${cpp[@]}" "$d/combined.cpp" -o "$d/audit"
(
    cd "$d"
    for job in primary audit; do
        run_checked "$job" "$job.csv" 14336 2400
        cmp "$job.csv" "$src/panel.csv"
        echo "$job regenerated all 128 rows."
    done
)
