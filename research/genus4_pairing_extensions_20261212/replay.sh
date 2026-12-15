#!/bin/sh
# Offline validation. An optional subgroup ID or "all" emits detailed
# TSV records to stdout. Build and test messages then go to stderr.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out/tests" "$out/check" "$out/groups.tsv" "$out/bases.tsv" "$out/examples.tsv" "$out/profiles.tsv" "$out/totals.tsv" "$out/detail" && rmdir "$out"' EXIT
{
    sha256sum -c fixtures.sha256
    rustc --version
    rustc --edition=2021 -D warnings -O -C overflow-checks=yes --test main.rs -o "$out/tests"
    "$out/tests"
    rustc --edition=2021 -D warnings -O -C overflow-checks=yes main.rs -o "$out/check"
    "$out/check" "$out" "$@" > "$out/detail"
    for file in groups.tsv bases.tsv examples.tsv profiles.tsv totals.tsv; do
        diff -u "$file" "$out/$file"
    done
} >&2
cat "$out/detail"
