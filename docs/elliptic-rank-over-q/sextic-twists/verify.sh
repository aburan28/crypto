#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "${1:?supply the Mathlib directory}" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/{Twists.lean,log,names,reported,gp}; rmdir -- "$tmp"' EXIT
cp "$src/Twists.lean" "$tmp/"
cd "$tmp"
sed -nE 's/^(theorem|def|abbrev|noncomputable def) ([a-zA-Z0-9_]+).*/EllipticRank.Twists.\2/p' "$src/Twists.lean" >names
test "$(wc -l < names)" = 11
sed 's/^/#print axioms /' names >>Twists.lean
(cd "$lib" && lake env bash -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -DwarningAsError=true Twists.lean
' _ "$tmp") | tee log
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" log > reported
diff -u names reported
python3 -I "$src/controls.py"
gp -fq "$src/augment.gp" >gp 2>&1
cat gp
test "$(cat gp)" = 'All 16 inert augmentations of 257 have zero 2-Selmer dimension'
