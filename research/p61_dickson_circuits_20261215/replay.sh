#!/usr/bin/env bash
# Closed finite calculations. No point inputs, sampling or remote services.
set -euo pipefail
cd "$(dirname "$0")"
[[ $# == 0 || ($# == 1 && $1 == --small) ]] || { echo 'usage: ./replay.sh [--small]' >&2; exit 2; }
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
    cp ../p61_dickson_yield_20261215/ledger.csv ../p61_dickson_cover_20261215/cost.csv "$work/"
    for f in controls menus spaces cross mixture; do
        rustc "${rust[@]}" "$f.rs" -o "$work/$f"
    done
    programs=(verify)
    if [[ $# == 0 ]]; then programs+=(counts prefix); fi
    for f in "${programs[@]}"; do
        g++ "${cxx[@]}" "$f.cpp" -lgmpxx -lgmp -o "$work/$f"
    done
    (
        cd "$work"
        for f in controls menus spaces; do
            run_checked "$f" "$f.csv" 512 60
            cmp "$f.csv" "$src/$f.csv"
        done
        run_checked cross cross.csv 512 300
        if [[ $# == 0 ]]; then
            run_checked counts integers.csv 2048 600
            sha256sum -c "$src/large.sha256"
            cmp cross.csv residues.csv
            run_checked prefix prefix.csv 2048 180
            for f in prefix tails sizes virtual work; do cmp "$f.csv" "$src/$f.csv"; done
        else
            cp "$src/virtual.csv" .
            cp cross.csv residues.csv
            grep '  residues.csv$' "$src/large.sha256" | sha256sum -c -
        fi
        run_checked mixture stopping.csv 512 120
        run_checked verify verified.csv 512 120
        for f in stopping bounds mixture pricing verified; do cmp "$f.csv" "$src/$f.csv"; done
        cat stopping.csv
        echo "$mode checks passed"
    )
done
