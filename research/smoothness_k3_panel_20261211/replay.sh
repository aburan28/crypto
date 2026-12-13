#!/usr/bin/env bash
# Run from this directory. Set CXXFLAGS and LDFLAGS for non-system FLINT.
set -euo pipefail
export LC_ALL=C
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
crate=../smoothness_fp_20261205/native/surface-sections
cargo build --release --manifest-path "$crate/Cargo.toml" --target-dir "$work/build"
panel() { "$work/build/release/surface-sections" --k3-panel "$@"; }
panel models > "$work/models.txt"
cmp models.txt "$work/models.txt"
rows=traces
if [[ ${1:-} == --recompute ]]; then
    "${CXX:-g++}" -std=c++17 -Wall -Wextra -O3 ${CXXFLAGS:-} matrix.cpp ${LDFLAGS:-} -lflint -lgmp -o "$work/matrix"
    rows=$work/traces
    mkdir "$rows"
    export work rows
    for i in 4 8 3 7 2 6 1 5; do
        for r in 11 9 7 5 3 1; do
            echo "$i $r"
        done
    done | xargs -n2 -P "${JOBS:-2}" bash -ec '
        file=row-$1-$2
        sed -n "${1}p" "$work/models.txt" | "$work/matrix" "$2" > "$rows/$file"
        cmp "traces/$file" "$rows/$file"
        echo "matched $file"
    ' row
fi
panel rank "$rows" > "$work/ranks.txt"
cmp ranks.txt "$work/ranks.txt"
panel hunt > "$work/discovery.txt"
cmp discovery.txt "$work/discovery.txt"
mkdir "$work/records"
panel profiles "$rows" "$work/records" > "$work/profiles.txt"
cmp profiles.txt "$work/profiles.txt"
(cd "$work" && sha256sum --quiet -c "$OLDPWD/POINTS.sha256")
for file in records/*.tsv; do
    cmp "$file" "$work/$file"
done
if [[ -n ${POINTS_DIR:-} ]]; then
    mkdir -p "$POINTS_DIR"
    cp "$work"/records/points-*.tsv "$POINTS_DIR/"
fi
cargo test --release --manifest-path "$crate/Cargo.toml" --target-dir "$work/build"
echo 'Matched models, ranks, searches, profiles, points and witnesses.'
