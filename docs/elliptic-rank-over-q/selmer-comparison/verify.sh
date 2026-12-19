#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "${1:?supply the Mathlib directory}" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/{TwoLevel.lean,TwoLevel.olean,SelmerComparison.lean,log,controls,names,reported}; rmdir -- "$tmp"' EXIT
cp "$src/../two-level/TwoLevel.lean" "$tmp/"
cp "$src/SelmerComparison.lean" "$tmp/"
cd "$tmp"
sed -nE 's/^(theorem|def) ([a-zA-Z0-9_]+).*/EllipticRank.SelmerComparison.\2/p' SelmerComparison.lean >names
test "$(wc -l <names)" = 7
sed 's/^/#print axioms /' names >>SelmerComparison.lean
(cd "$lib" && lake env bash -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -DwarningAsError=true -o TwoLevel.olean TwoLevel.lean
  lean -DwarningAsError=true SelmerComparison.lean
' _ "$tmp") | tee log
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" log > reported
diff -u names reported
cc -std=c11 -Wall -Wextra -Werror "$src/controls.c" -o controls
./controls
