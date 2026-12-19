#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "${1:?supply the Mathlib directory}" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/{Sextic.lean,log,names,reported,gp}; rmdir -- "$tmp"' EXIT
cp "$src/Sextic.lean" "$tmp/"
cd "$tmp"
sed -nE 's/^(theorem|def|abbrev|noncomputable def) ([a-zA-Z0-9_]+).*/EllipticRank.Sextic.\2/p' "$src/Sextic.lean" >names
test "$(wc -l < names)" = 10
sed 's/^/#print axioms /' names >>Sextic.lean
(cd "$lib" && lake env bash -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -DwarningAsError=true Sextic.lean
' _ "$tmp") | tee log
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" log > reported
diff -u names reported
python3 -I "$src/controls.py"
gp -fq "$src/field.gp" >gp 2>&1
cat gp
test "$(wc -l <gp)" = 2
grep -q '^GP comparison' gp
