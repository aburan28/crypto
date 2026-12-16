#!/usr/bin/env bash
# Tiny fixed cyclic groups and integer checks. No S3 or external target.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
echo "d034e3493e0121b20de76eb09e1053aa865a0fc6fb0696c746ba9f4ebedb2b3c  ../p61_dickson_multiplicity_20261215/bounds.csv" | sha256sum -c -
echo "179bc7217b849dd719b8a9c82f46dd68b7645d36bb13686028c2af1e8642b199  ../p61_dickson_moments_20261215/toy.csv" | sha256sum -c -
for mode in optimized checked; do
    rust=(--edition=2021 -D warnings -C overflow-checks=yes)
    if [[ "$mode" == optimized ]]; then
        rust+=(-O)
    else
        rust+=(-C opt-level=1 -C debug-assertions=yes)
    fi
    for name in ledger toy audit rank; do
        rustc "${rust[@]}" "$name.rs" -o "$work/$name"
        args=()
        if [[ "$name" == ledger ]]; then args=("$work/envelope" "$work/search"); fi
        (ulimit -v 2097152; timeout 180 "$work/$name" "${args[@]}") > "$work/$name.csv"
        cmp "$work/$name.csv" "$name.csv"
        if [[ "$name" == ledger ]]; then
            cmp "$work/envelope" envelope.csv
            cmp "$work/search" search.csv
        fi
        echo "$mode $name matched"
    done
done
