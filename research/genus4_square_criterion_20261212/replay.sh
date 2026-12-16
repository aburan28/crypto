#!/bin/sh
# The program constructs the full output before any old digest is read.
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
    # Exact comparisons against the three detailed outputs of #7996 and #8000.
    {
        grep -E '  (roots|targets)\.tsv$' prior/baseline/details.sha256
        grep -E '  records\.tsv$' prior/details.sha256
    } | (cd "$out" && sha256sum -c -)
    (cd "$out" && sha256sum -c -) < details.sha256
    for file in counts.tsv types.tsv examples.tsv; do
        diff -u "$file" "$out/$file"
    done
} >&2
case "${1:-}" in
    "") cat "$out/counts.tsv" "$out/types.tsv"; exit 0 ;;
    decisions|targets|records|roots) max=4 ;;
    anchors) max=3 ;;
    *) echo 'usage: sh replay.sh [decisions|targets|records|roots|anchors [ID [C [label [word]]]]]' >&2; exit 2 ;;
esac
table=$1
shift
if [ "$#" -gt "$max" ]; then echo 'too many selectors' >&2; exit 2; fi
awk -F '\t' -v n="$#" -v args="$*" '
    BEGIN {split(args,want," ")}
    NR==1 {print;next}
    {for (i=1;i<=n;i++) if (("x" $i)!=("x" want[i])) next; print; found=1}
    END {if (!found) {print "no matching rows" > "/dev/stderr";exit 1}}
' "$out/$table.tsv"
