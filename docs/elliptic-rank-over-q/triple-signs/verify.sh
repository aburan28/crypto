#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "${1:?supply the Mathlib directory}" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/{Triple.lean,log,names,reported,gp,check,counts,expected}; rmdir -- "$tmp"' EXIT
cp "$src/Triple.lean" "$tmp/"
cd "$tmp"
sed -nE 's/^(theorem|def|abbrev) ([a-zA-Z0-9_]+).*/EllipticRank.Triple.\2/p' Triple.lean >names
test "$(wc -l <names)" = 34
sed 's/^/#print axioms /' names >>Triple.lean
(cd "$lib" && lake env bash -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -DwarningAsError=true Triple.lean
' _ "$tmp") | tee log
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" log > reported
diff -u names reported
cc -std=c11 -Wall -Wextra -Werror -O2 "$src/controls.c" -lm -o check
./check > counts
gp -fq -s 64M "$src/rank.gp" >gp 2>&1
cat gp
test "$(wc -l <gp)" = 14
cut -d ' ' -f1-3 gp >expected
diff -u expected counts
echo 'Signed enumeration and divisor counts agree on both seven-product lists'
