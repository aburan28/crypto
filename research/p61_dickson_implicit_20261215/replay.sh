#!/usr/bin/env bash
# Fixed aggregate identities. No user input, network services or performance measurements.
set -euo pipefail
cd "$(dirname "$0")"
if [[ $# -gt 1 || (${1:-} != "" && ${1:-} != --small) ]]; then
    echo 'usage: ./replay.sh [--small]' >&2
    exit 2
fi
d=$(mktemp -d)
work=$d
trap 'rm -rf -- "$work"' EXIT

run_check() {
    local n="$d/$1"
    shift
    sha256sum "$n.bin" > "$n.build"
    cp "$n.bin" "$n.exec"
    chmod 500 "$n.exec"
    cmp "$n.bin" "$n.exec"
    (set -C; sha256sum "$n.exec" > "$n.before")
    (ulimit -v 4194304; timeout 600 "$n.exec" "$@") > "$n.csv"
    sha256sum "$n.exec" > "$n.after"
    cmp "$n.before" "$n.after"
}

base=../p61_dickson_multiplicity_20261215
fixture=../p61_dickson_m7_20261127/p61_audit.rs
sha256sum -c sources.sha256
if [[ ${1:-} != --small ]]; then
    for name in original twist; do
        sed '/^fn main()/,$d' "$fixture" > "$d/$name.rs"
        cat "$base/oriented.rs" >> "$d/$name.rs"
        cp "$base/quadratic.cpp" "$d/$name.cpp"
        if [[ $name == twist ]]; then
            # Same root set under negation. Use the twist and adjust only sizes.
            sed -i 's/const B: u64 = 0x/const B: u64 = P - 0x/;s/n,486/n,538/;s/76_764_348/104_104_076/' "$d/$name.rs"
            sed -i 's/,B=0x/,B=p-0x/;s/size()==486/size()==538/' "$d/$name.cpp"
        fi
        rustc --edition 2021 -O -C overflow-checks=yes -D warnings -A dead-code "$d/$name.rs" -o "$d/$name.bin"
        g++ -std=c++20 -O3 -Wall -Wextra -Werror "$d/$name.cpp" -lcrypto -o "$d/$name-2.bin"
        run_check "$name"
        run_check "$name-2"
        cmp "$d/$name.csv" "$d/$name-2.csv"
        if [[ $name == original ]]; then cmp "$d/original.csv" "$base/spectrum.csv"; fi
        cat "$d/$name.csv"
    done
    cmp twist.csv "$d/twist.csv"
    echo 'Original and twist censuses matched with both methods'
else
    echo 'Using committed spectra and checking the small controls'
fi

for mode in optimized checked; do
    mkdir "$d/$mode"
    d="$d/$mode"
    rs=(--edition 2021 -C overflow-checks=yes -O -D warnings)
    cpp=(-std=c++20 -Wall -Wextra -Werror -O3)
    if [[ $mode == checked ]]; then
        rs+=(-C debug-assertions=yes)
        cpp+=(-O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
    fi
    for name in forms shapes cost; do
        rustc "${rs[@]}" "$name.rs" -o "$d/$name.bin"
    done
    for name in extension correction padding; do
        libs=()
        if [[ $name == padding ]]; then libs=(-lgmpxx -lgmp); fi
        g++ "${cpp[@]}" "$name.cpp" "${libs[@]}" -o "$d/$name.bin"
    done
    run_check forms
    run_check extension
    cmp "$d/forms.csv" "$d/extension.csv"
    cp forms.sha256 "$d/"
    (cd "$d"; sha256sum -c forms.sha256)
    run_check correction < "$d/forms.csv"
    for name in shapes padding cost; do run_check "$name"; done
    for name in shapes padding cost correction; do
        cmp "$name.csv" "$d/$name.csv"
        echo "$mode $name matched"
    done
    d=$(dirname "$d")
done
