#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 1 ]]; then
    printf 'Usage: %s /path/to/mathlib4\n' "$0" >&2
    exit 2
fi
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "$1" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp/Same.lean" "$tmp/log" "$tmp/controls" "$tmp/names" "$tmp/reported" "$tmp/gp"; rmdir -- "$tmp"' EXIT
sed -nE 's/^theorem ([a-zA-Z0-9_.]+).*/EllipticRank.Same.\1/p' "$src/Same.lean" > "$tmp/names"
test "$(wc -l < "$tmp/names")" = 14
{
    cat "$src/Same.lean"
    sed 's/^/#print axioms /' "$tmp/names"
} > "$tmp/Same.lean"
(cd -- "$lib" && lake env lean -DwarningAsError=true "$tmp/Same.lean") | tee "$tmp/log"
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" "$tmp/log" > "$tmp/reported"
diff -u "$tmp/names" "$tmp/reported"
cc -std=c11 -pedantic -Wall -Wextra -Werror -UNDEBUG -O2 "$src/series.c" -lmpfr -lgmp -o "$tmp/controls"
"$tmp/controls"
gp -fq -s 64M "$src/models.gp" > "$tmp/gp" 2>&1
diff -u "$src/models.expected" "$tmp/gp"
cat "$tmp/gp"
