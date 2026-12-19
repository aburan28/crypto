#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "${1:?supply the Mathlib directory}" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/{Switch.lean,log,names,reported,gp}; rmdir -- "$tmp"' EXIT
cp "$src/Switch.lean" "$tmp/"
cd "$tmp"
sed -nE 's/^(theorem|def|abbrev|noncomputable def) ([a-zA-Z0-9_]+).*/EllipticRank.Switch.\2/p' "$src/Switch.lean" >names
test "$(wc -l < names)" = 12
sed 's/^/#print axioms /' names >>Switch.lean
(cd "$lib" && lake env bash -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -DwarningAsError=true Switch.lean
' _ "$tmp") | tee log
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" log > reported
diff -u names reported
gp -fq "$src/check.gp" >gp 2>&1
cat gp
python3 -I "$src/controls.py"
