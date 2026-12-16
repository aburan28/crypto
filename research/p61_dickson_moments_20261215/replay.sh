#!/usr/bin/env bash
# Only finite checks and the pinned integer census. No target or network.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
src=../p61_dickson_multiplicity_20261215
echo "c56f1acf5b42e6d2d13a7499d57a26ff41572bd184252affb0446dcce85414e3  $src/shapes.csv" | sha256sum -c -
echo "d034e3493e0121b20de76eb09e1053aa865a0fc6fb0696c746ba9f4ebedb2b3c  $src/bounds.csv" | sha256sum -c -
for mode in optimized checked; do
    rust=(--edition=2021 -D warnings -C overflow-checks=yes)
    if [[ "$mode" == optimized ]]; then
        rust+=(-O)
    else
        rust+=(-C opt-level=1 -C debug-assertions=yes)
    fi
    for name in ledger rational toy; do
        rustc "${rust[@]}" "$name.rs" -o "$work/$name"
        (ulimit -v 2097152; timeout 180 "$work/$name") > "$work/$name.csv"
        cmp "$work/$name.csv" "$name.csv"
        echo "$mode $name matched"
    done
done
