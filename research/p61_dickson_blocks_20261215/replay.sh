#!/usr/bin/env bash
# Pure finite checks. Each executable runs alone and from an immutable copy.
set -euo pipefail
cd "$(dirname "$0")"
if [[ $# -gt 1 || (${1:-} != "" && ${1:-} != --small) ]]; then
    echo 'usage: ./replay.sh [--small]' >&2
    exit 2
fi
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
sed '/^U triples(/,$d' face.cpp > "$d/phases.cpp"
cat phases.cpp >> "$d/phases.cpp"
for name in anchor cuts ledger; do
    rustc -D warnings --edition=2021 -O -C overflow-checks=yes "$name.rs" -o "$d/$name.bin"
done
for name in face minors phases; do
    source="$name.cpp"
    if [[ $name == phases ]]; then source="$d/phases.cpp"; fi
    g++ -std=c++20 -O3 -pthread -Wall -Wextra -Werror "$source" -o "$d/$name.bin"
done
run_check() {
    local n="$d/$1"
    shift
    sha256sum "$n.bin" > "$n.build"
    cp "$n.bin" "$n.exec"
    chmod 500 "$n.exec"
    cmp "$n.bin" "$n.exec"
    (set -C; sha256sum "$n.exec" > "$n.before")
    (ulimit -v 12582912; timeout 1200 "$n.exec" "$@") > "$n.csv"
    sha256sum "$n.exec" > "$n.after"
    cmp "$n.before" "$n.after"
}
for name in anchor face; do
    run_check "$name" "$@"
    if [[ ${1:-} == --small ]]; then
        head -4 "$name.csv" | cmp - "$d/$name.csv"
        cp "$name.csv" "$d/$name.csv"
        echo "$name controls matched, using committed full row"
    else
        cmp "$name.csv" "$d/$name.csv"
        echo "$name complete traversal matched"
    fi
done
run_check cuts
run_check minors
cmp "$d/cuts.csv" "$d/minors.csv"
cp cuts.sha256 "$d/"
(cd "$d"; sha256sum -c cuts.sha256)
run_check ledger "$d/anchor.csv" "$d/face.csv" "$d/cuts.csv"
run_check phases
for name in ledger phases; do
    cmp "$name.csv" "$d/$name.csv"
    echo "$name matched"
done
