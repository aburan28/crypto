#!/bin/sh
# Offline finite replay. No prior answers enter the group computation.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out/check" "$out/tests" "$out"/*.tsv && rmdir "$out"' EXIT
{
    sha256sum -c inputs.sha256
    rustc --version
    rustc --edition=2021 -D warnings -O -C overflow-checks=yes --test main.rs -o "$out/tests"
    "$out/tests"
    rustc --edition=2021 -D warnings -O -C overflow-checks=yes main.rs -o "$out/check"
    "$out/check" "$out"
    {
        grep -E '  (roots|targets)\.tsv$' base/prior/baseline/details.sha256
        grep -E '  records\.tsv$' base/prior/details.sha256
        cat base/details.sha256 details.sha256
    } | (cd "$out" && sha256sum -c -)
    for table in ranks orders shapes sample; do
        diff -u "$table.tsv" "$out/$table.tsv"
    done
} >&2
case "${1:-}" in
    "") cat "$out/ranks.tsv" "$out/orders.tsv"; exit 0 ;;
    actions|anchors) max=3 ;;
    moves|orbits|targets|records|roots|decisions) max=4 ;;
    *) echo 'usage: sh replay.sh [moves|orbits|actions|targets|records|roots|decisions|anchors [ID [C [class [word]]]]]' >&2; exit 2 ;;
esac
table=$1
shift
if [ "$#" -gt "$max" ]; then echo 'too many selectors' >&2; exit 2; fi
awk -F '\t' -v n="$#" -v args="$*" '
    BEGIN {split(args,want," ")}
    NR==1 {print;next}
    {for(i=1;i<=n;i++) if(("x" $i)!=("x" want[i])) next; print; found=1}
    END {if(!found){print "no matching rows" > "/dev/stderr";exit 1}}
' "$out/$table.tsv"
