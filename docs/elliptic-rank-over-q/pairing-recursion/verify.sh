#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "${1:?supply the Mathlib directory}" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/{Depth.lean,Depth.olean,MixedDepth.lean,MixedDepth.olean,Growing.lean,Growing.olean,Border.lean,Border.olean,Forms.lean,Forms.olean,Twist.lean,Twist.olean,Mean.lean,Mean.olean,Recursion.lean,Recursion.olean,log,names,reported,gp}; rmdir -- "$tmp"' EXIT
cp "$src/../finite-depth/Depth.lean" "$tmp/"
cp "$src/../mixed-depth/MixedDepth.lean" "$tmp/"
cp "$src/../growing-depth/Growing.lean" "$tmp/"
cp "$src/../border-moment/Border.lean" "$tmp/"
cp "$src/../alternating-forms/Forms.lean" "$tmp/"
cp "$src/../square-frobenius/Twist.lean" "$tmp/"
cp "$src/../mean-radical/Mean.lean" "$tmp/"
cp "$src/Recursion.lean" "$tmp/"
cd "$tmp"
sed -nE 's/^(theorem|def|abbrev) ([a-zA-Z0-9_]+).*/EllipticRank.Recursion.\2/p' Recursion.lean >names
test "$(wc -l <names)" = 38
sed 's/^/#print axioms /' names >>Recursion.lean
(cd "$lib" && lake env bash -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  for n in Depth MixedDepth Growing Border Forms Twist Mean Recursion; do
    lean -DwarningAsError=true -o "$n.olean" "$n.lean"
  done
' _ "$tmp") | tee log
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" log > reported
diff -u names reported
gp -fq -s 64M "$src/rank.gp" >gp 2>&1
cat gp
test "$(wc -l <gp)" = 44
test "$(tail -1 gp)" = "31 products passed and 3 triple omissions detected"
python3 -I "$src/controls.py" gp
