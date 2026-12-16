#!/bin/sh
# Offline replay. Optional selectors are exact matches on the first
# columns of the requested table. Diagnostics always go to stderr.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out/tests" "$out/check" "$out/detail.tsv" "$out/classes.tsv" "$out/corrections.tsv" "$out/counts.tsv" "$out/systems.tsv" "$out/obstructions.tsv" "$out/defects.tsv" "$out/direct.tsv" "$out/examples.tsv" "$out/moves.tsv" && rmdir "$out"' EXIT
{
    sha256sum -c inputs.sha256
    rustc --version
    rustc --edition=2021 -D warnings -O -C overflow-checks=yes --test main.rs -o "$out/tests"
    "$out/tests"
    rustc --edition=2021 -D warnings -O -C overflow-checks=yes main.rs -o "$out/check"
    "$out/check" "$out" > /dev/null
    (cd "$out" && sha256sum -c -) < prior/detail.sha256
    (cd "$out" && sha256sum -c -) < details.sha256
    for file in counts.tsv systems.tsv obstructions.tsv defects.tsv direct.tsv examples.tsv moves.tsv; do
        diff -u "$file" "$out/$file"
    done
} >&2
case "${1:-}" in
    "") cat "$out/counts.tsv"; exit 0 ;;
    classes) table=classes.tsv; max=4 ;;
    corrections) table=corrections.tsv; max=2 ;;
    *) echo 'usage: sh replay.sh [classes [ID [C [label [degree]]]] | corrections [action [defect]]]' >&2; exit 2 ;;
esac
shift
if [ "$#" -gt "$max" ]; then echo 'too many selectors' >&2; exit 2; fi
awk -F '\t' -v n="$#" -v args="$*" '
    BEGIN {split(args,want," ")}
    NR==1 {print;next}
    {for (i=1;i<=n;i++) if (("x" $i)!=("x" want[i])) next; print; found=1}
    END {if (!found) {print "no matching rows" > "/dev/stderr";exit 1}}
' "$out/$table"
