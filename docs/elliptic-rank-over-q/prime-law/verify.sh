#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "${1:?supply the Mathlib directory}" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/{Twist.lean,Twist.olean,PrimeLaw.lean,log,names,reported,gp}; rmdir -- "$tmp"' EXIT
cp "$src/../square-frobenius/Twist.lean" "$tmp/"
cp "$src/PrimeLaw.lean" "$tmp/"
cd "$tmp"
sed -nE 's/^(theorem|def|structure|instance) ([a-zA-Z0-9_]+).*/EllipticRank.PrimeLaw.\2/p' PrimeLaw.lean >names
test "$(wc -l <names)" = 22
sed 's/^/#print axioms /' names >>PrimeLaw.lean
(cd "$lib" && lake env bash -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -DwarningAsError=true -o Twist.olean Twist.lean
  lean -DwarningAsError=true PrimeLaw.lean
' _ "$tmp") | tee log
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" log > reported
diff -u names reported
python3 -I "$src/controls.py"
gp -fq -s 64M "$src/rank.gp" >gp 2>&1
cat gp
test "$(wc -l <gp)" = 5
test "$(tail -1 gp)" = "64 sign classes passed"
