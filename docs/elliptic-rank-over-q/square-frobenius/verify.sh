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
trap 'rm -f -- "$tmp/Audit.lean" "$tmp/log" "$tmp/controls" "$tmp/names" "$tmp/reported" "$tmp/gp"; rmdir -- "$tmp"' EXIT
sed -nE 's/^theorem ([a-zA-Z0-9_.]+).*/EllipticRank.Twist.\1/p' "$src/Twist.lean" > "$tmp/names"
test -s "$tmp/names"
{
    cat "$src/Twist.lean"
    sed 's/^/#print axioms /' "$tmp/names"
} > "$tmp/Audit.lean"
(cd -- "$lib" && lake env lean -DwarningAsError=true "$tmp/Audit.lean") | tee "$tmp/log"
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" "$tmp/log" > "$tmp/reported"
diff -u "$tmp/names" "$tmp/reported"
cc -std=c11 -pedantic -Wall -Wextra -Werror -UNDEBUG "$src/controls.c" -o "$tmp/controls"
"$tmp/controls"
gp -fq -s 64M "$src/rank.gp" > "$tmp/gp" 2>&1
test "$(grep -c '^[12] -\?[0-9][0-9]* [0-9][0-9]* \[' "$tmp/gp")" = 28
test "$(wc -l < "$tmp/gp")" = 29
test "$(tail -1 "$tmp/gp")" = "28 preservation, 16 growth and 2 single-bit checks passed"
cat "$tmp/gp"
