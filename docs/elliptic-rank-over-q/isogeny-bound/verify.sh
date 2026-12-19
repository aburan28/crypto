#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "${1:?supply the Mathlib directory}" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/{Neighbor.lean,log,names,reported,gp,check,counts,expected}; rmdir -- "$tmp"' EXIT
cp "$src/Neighbor.lean" "$tmp/"
cd "$tmp"
sed -nE 's/^(theorem|def|abbrev) ([a-zA-Z0-9_]+).*/EllipticRank.Neighbor.\2/p' Neighbor.lean >names
test "$(wc -l <names)" = 10
sed 's/^/#print axioms /' names >>Neighbor.lean
(cd "$lib" && lake env bash -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -DwarningAsError=true Neighbor.lean
' _ "$tmp") | tee log
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" log > reported
diff -u names reported
gp -fq -s 64M "$src/rank.gp" >gp 2>&1
cat gp
test "$(wc -l <gp)" = 16
test "$(tail -1 gp)" = "All quotient and point controls passed"
python3 "$src/profiles.py"
