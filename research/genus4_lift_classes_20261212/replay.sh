#!/bin/sh
# Full offline check. Optionally print the detailed TSV for one
# subgroup (M267, E001, ...) or all 32,928 cross pairings ("all").
set -eu
cd "$(dirname "$0")"
if [ "$#" -gt 1 ]; then echo 'usage: sh replay.sh [ID|all]' >&2; exit 2; fi
out=$(mktemp -d)
trap 'rm -f "$out/tests" "$out/check" "$out/detail.tsv" "$out/orbits.tsv" "$out/counts.tsv" "$out/fields.tsv" "$out/profiles.tsv" "$out/examples.tsv" "$out/subgroups.tsv" "$out/actions.tsv" && rmdir "$out"' EXIT
{
    sha256sum -c inputs.sha256
    rustc --version
    rustc --edition=2021 -D warnings -O -C overflow-checks=yes --test main.rs -o "$out/tests"
    "$out/tests"
    rustc --edition=2021 -D warnings -O -C overflow-checks=yes main.rs -o "$out/check"
    "$out/check" "$out" all > "$out/detail.tsv"
    for file in orbits.tsv counts.tsv fields.tsv profiles.tsv examples.tsv subgroups.tsv actions.tsv; do
        diff -u "$file" "$out/$file"
    done
    (cd "$out" && sha256sum -c -) < detail.sha256
} >&2
case "${1:-}" in
    "") cat "$out/orbits.tsv" "$out/counts.tsv" ;;
    all) cat "$out/detail.tsv" ;;
    *) awk -F '\t' -v id="$1" 'NR==1 {print;next} $1==id {print;found=1}
       END {if (!found) {print "unknown subgroup" > "/dev/stderr";exit 1}}' "$out/detail.tsv" ;;
esac
