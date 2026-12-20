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
trap 'rm -f -- "$tmp/Observed.lean" "$tmp/log" "$tmp/controls" "$tmp/names" "$tmp/reported" "$tmp/gp"; rmdir -- "$tmp"' EXIT
sed -nE 's/^theorem ([a-zA-Z0-9_.]+).*/EllipticRank.Observed.\1/p' "$src/Observed.lean" > "$tmp/names"
test "$(wc -l < "$tmp/names")" = 9
{
    cat "$src/Observed.lean"
    sed 's/^/#print axioms /' "$tmp/names"
} > "$tmp/Observed.lean"
(cd -- "$lib" && lake env lean -DwarningAsError=true "$tmp/Observed.lean") | tee "$tmp/log"
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" "$tmp/log" > "$tmp/reported"
diff -u "$tmp/names" "$tmp/reported"
cc -std=c11 -Wall -Wextra -Werror "$src/controls.c" -o "$tmp/controls"
"$tmp/controls"
gp -fq -s64M "$src/examples.gp" >"$tmp/gp" 2>&1
diff -u "$src/examples.expected" "$tmp/gp"
cat "$tmp/gp"
