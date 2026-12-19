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
trap 'rm -f -- "$tmp/Audit.lean" "$tmp/log" "$tmp/controls" "$tmp/names" "$tmp/reported" "$tmp/gp" "$tmp/native" "$tmp/Products.lean" "$tmp/Products.olean"; rmdir -- "$tmp"' EXIT
pin=f6496e2597227b9f2d218bc18c1c8c767ba90a05
if [[ -n ${PRODUCTS_LEAN:-} ]]; then
    cp -- "$PRODUCTS_LEAN" "$tmp/Products.lean"
else
    git -C "$src" show "$pin:docs/elliptic-rank-over-q/prime-products/Products.lean" > "$tmp/Products.lean"
fi
(cd "$tmp" && echo 'd70b0f5296d7045ca13a70fdb796bab24799553dac87e79fe4a95e32e0296518  Products.lean' | sha256sum -c -)
sed -nE 's/^theorem ([a-zA-Z0-9_.]+).*/EllipticRank.Seeds.\1/p' "$src/Seeds.lean" > "$tmp/names"
test -s "$tmp/names"
{
    cat "$src/Seeds.lean"
    sed 's/^/#print axioms /' "$tmp/names"
} > "$tmp/Audit.lean"
(cd -- "$lib" && lake env bash -euc '
    dir=$1
    lean --root="$dir" -DwarningAsError=true -o "$dir/Products.olean" "$dir/Products.lean"
    LEAN_PATH="$dir:$LEAN_PATH" lean -DwarningAsError=true "$dir/Audit.lean"
' _ "$tmp") | tee "$tmp/log"
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" "$tmp/log" > "$tmp/reported"
diff -u "$tmp/names" "$tmp/reported"
cc -std=c11 -pedantic -Wall -Wextra -Werror -UNDEBUG "$src/controls.c" -o "$tmp/controls"
"$tmp/controls" | tee "$tmp/native"
gp -fq -s 64M "$src/rank.gp" > "$tmp/gp" 2>&1
awk '
NR == FNR {
    if ($1 ~ /^seed=/) {
        split($1,a,"="); split($2,b,"="); split($4,c,"=")
        limit[a[2],b[2]]=c[2]
    }
    next
}
$1 == "control" {
    if ($2 !~ /^(34|219|291)$/ || $3 != 2 || $4 != 2 || control[$2]++) exit 1
    next
}
{
    if (NF != 4 || !(($1,$2) in limit) || $3 !~ /^[0-9]+$/ || $4 !~ /^[0-9]+$/ ||
        $3 > $4 || $4+0 > limit[$1,$2]+0) exit 1
    delete limit[$1,$2]
    count++
}
END { if (count != 27 || length(limit) || length(control) != 3) exit 1 }
' "$tmp/native" "$tmp/gp"
cat "$tmp/gp"
