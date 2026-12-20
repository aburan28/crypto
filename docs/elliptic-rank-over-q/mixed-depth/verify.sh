#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "${1:?supply the Mathlib directory}" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/{Depth.lean,Depth.olean,MixedDepth.lean,log,output,names,reported}; rmdir -- "$tmp"' EXIT
cp "$src/../finite-depth/Depth.lean" "$tmp/"
cp "$src/MixedDepth.lean" "$tmp/"
cd "$tmp"
sed -nE 's/^(theorem|def) ([a-zA-Z0-9_]+).*/EllipticRank.MixedDepth.\2/p' MixedDepth.lean >names
test "$(wc -l <names)" = 12
sed 's/^/#print axioms /' names >>MixedDepth.lean
(cd "$lib" && lake env bash -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -DwarningAsError=true -o Depth.olean Depth.lean
  lean -DwarningAsError=true MixedDepth.lean
' _ "$tmp") | tee log
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" log > reported
diff -u names reported
gp -fq -s 64M "$src/local.gp" > output 2>&1
diff -u "$src/local.expected" output
cat output
