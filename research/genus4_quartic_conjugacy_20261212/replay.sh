#!/bin/sh
# Offline replay. Pin the earlier label, target and root tables by digest
# before using them. Keep all regenerated detail in a temporary directory.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
mkdir "$out/old" "$out/new"
trap 'rm -f "$out/prior" "$out/check" "$out/tests" "$out/old"/*.tsv "$out/new"/*.tsv && rmdir "$out/old" "$out/new" "$out"' EXIT
{
    sha256sum -c inputs.sha256
    rustc --version
    rustc --edition=2021 -D warnings -O -C overflow-checks=yes --test main.rs -o "$out/tests"
    "$out/tests"
    rustc --edition=2021 -D warnings -O -C overflow-checks=yes baseline/main.rs -o "$out/prior"
    "$out/prior" "$out/old"
    (cd "$out/old" && sha256sum -c -) < baseline/source/details.sha256
    (cd "$out/old" && sha256sum -c -) < baseline/details.sha256
    diff -u baseline/counts.tsv "$out/old/counts.tsv"
    rustc --edition=2021 -D warnings -O -C overflow-checks=yes main.rs -o "$out/check"
    "$out/check" "$out/old" "$out/new"
    (cd "$out/new" && sha256sum -c -) < details.sha256
    for file in counts.tsv by_action.tsv by_image.tsv examples.tsv; do
        diff -u "$file" "$out/new/$file"
    done
} >&2
case "${1:-}" in
    "") cat "$out/new/counts.tsv" "$out/new/by_image.tsv"; exit 0 ;;
    records|changes) max=4 ;;
    summary) max=3 ;;
    *) echo 'usage: sh replay.sh [summary|records|changes [ID [C [label [target]]]]]' >&2; exit 2 ;;
esac
table=$1
shift
if [ "$#" -gt "$max" ]; then echo 'too many selectors' >&2; exit 2; fi
awk -F '\t' -v n="$#" -v args="$*" '
    BEGIN {split(args,want," ")}
    NR==1 {print;next}
    {for (i=1;i<=n;i++) if (("x" $i)!=("x" want[i])) next; print; found=1}
    END {if (!found) {print "no matching rows" > "/dev/stderr";exit 1}}
' "$out/new/$table.tsv"
