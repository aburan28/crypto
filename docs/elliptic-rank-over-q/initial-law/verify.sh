#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "${1:?supply the Mathlib directory}" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/{Depth.lean,Depth.olean,MixedDepth.lean,MixedDepth.olean,Growing.lean,Growing.olean,Border.lean,Border.olean,Forms.lean,Forms.olean,Initial.lean,log,names,reported}; rmdir -- "$tmp"' EXIT
cp "$src/../finite-depth/Depth.lean" "$tmp/"
cp "$src/../mixed-depth/MixedDepth.lean" "$tmp/"
cp "$src/../growing-depth/Growing.lean" "$tmp/"
cp "$src/../border-moment/Border.lean" "$tmp/"
cp "$src/../alternating-forms/Forms.lean" "$tmp/"
cp "$src/Initial.lean" "$tmp/"
cd "$tmp"
sed -nE 's/^(theorem|def|abbrev|local instance) ([a-zA-Z0-9_]+).*/EllipticRank.Initial.\2/p' Initial.lean >names
test "$(wc -l <names)" = 25
sed 's/^/#print axioms /' names >>Initial.lean
(cd "$lib" && lake env bash -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -DwarningAsError=true -o Depth.olean Depth.lean
  lean -DwarningAsError=true -o MixedDepth.olean MixedDepth.lean
  lean -DwarningAsError=true -o Growing.olean Growing.lean
  lean -DwarningAsError=true -o Border.olean Border.lean
  lean -DwarningAsError=true -o Forms.olean Forms.lean
  lean -DwarningAsError=true Initial.lean
' _ "$tmp") | tee log
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" log > reported
diff -u names reported
python3 -I "$src/controls.py"
