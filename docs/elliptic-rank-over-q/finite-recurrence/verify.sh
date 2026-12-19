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
trap 'rm -f -- "$tmp/Recurrence.lean" "$tmp/log" "$tmp/controls" "$tmp/names" "$tmp/reported" "$tmp/gp"; rmdir -- "$tmp"' EXIT
sed -nE 's/^theorem ([a-zA-Z0-9_.]+).*/EllipticRank.Recurrence.\1/p' "$src/Recurrence.lean" > "$tmp/names"
test "$(wc -l < "$tmp/names")" = 8
{
    cat "$src/Recurrence.lean"
    sed 's/^/#print axioms /' "$tmp/names"
} > "$tmp/Recurrence.lean"
(cd -- "$lib" && lake env lean -DwarningAsError=true "$tmp/Recurrence.lean") | tee "$tmp/log"
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" "$tmp/log" > "$tmp/reported"
diff -u "$tmp/names" "$tmp/reported"
gp -fq -s 64M "$src/models.gp" > "$tmp/gp" 2>&1
diff -u "$src/models.expected" "$tmp/gp"
cat "$tmp/gp"
cc -std=c11 -Wall -Wextra -Werror "$src/controls.c" -o "$tmp/controls"
"$tmp/controls"
