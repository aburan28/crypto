#!/usr/bin/env bash
# Closed finite calculations. No point inputs, sampling or remote services.
set -euo pipefail
cd "$(dirname "$0")"
[[ $# == 0 ]] || { echo 'usage: ./replay.sh' >&2; exit 2; }
src=$PWD
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
sha256sum -c sources.sha256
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
    rust=(--edition 2021 -O -C overflow-checks=yes -D warnings)
    cxx=(-std=c++20 -O3 -Wall -Wextra -Werror)
    if [[ $mode == checked ]]; then
        rust+=(-C debug-assertions=yes)
        cxx+=(-O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
    fi
    cp ../p61_dickson_multiplicity_20261215/bounds.csv ../p61_dickson_yield_20261215/ledger.csv "$work/"
    cp ../p61_dickson_shared_20261215/exact.csv "$work/prior.csv"
    for f in ledger tiny dual matroid alternatives; do
        rustc "${rust[@]}" "$f.rs" -o "$work/$f"
    done
    rustc "${rust[@]}" ../p61_dickson_shared_20261215/affine.rs -o "$work/affine"
    g++ "${cxx[@]}" exact.cpp -lgmpxx -lgmp -o "$work/exact"
    (
        cd "$work"
        run_checked affine affine.csv 1024 180
        cmp affine.csv "$src/../p61_dickson_shared_20261215/affine.csv"
        run_checked ledger cost.csv 512 120
        cmp cost.csv "$src/cost.csv"
        cmp jumps.csv "$src/jumps.csv"
        run_checked exact gmp.csv 1024 120
        cmp gmp.csv cost.csv
        for f in matroid alternatives dual tiny; do
            run_checked "$f" "$f.csv" 1024 180
            cmp "$f.csv" "$src/$f.csv"
        done
        cat cost.csv
        echo "$mode build passed"
    )
done
