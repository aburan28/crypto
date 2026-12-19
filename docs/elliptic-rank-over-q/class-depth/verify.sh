#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "${1:?supply the Mathlib directory}" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/{ClassDepth.lean,Depth.lean,Depth.olean,Depth.olean.private,Depth.olean.server,Depth.ir,log,names,reported,gp,check,counts,expected}; rmdir -- "$tmp"' EXIT
cp "$src/../finite-depth/Depth.lean" "$src/ClassDepth.lean" "$tmp/"
cd "$tmp"
sed -nE 's/^(theorem|def|abbrev) ([a-zA-Z0-9_]+).*/EllipticRank.ClassDepth.\2/p' "$src/ClassDepth.lean" >names
test "$(wc -l <names)" = 5
sed 's/^/#print axioms /' names >>ClassDepth.lean
(cd "$lib" && lake env bash -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -DwarningAsError=true -o Depth.olean Depth.lean
  lean -DwarningAsError=true ClassDepth.lean
' _ "$tmp") | tee log
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" log > reported
diff -u names reported
python3 "$src/controls.py"
gp -fq "$src/rank.gp" >gp 2>&1
cat gp
test "$(wc -l <gp)" = 2
grep -q '^113 ' gp
