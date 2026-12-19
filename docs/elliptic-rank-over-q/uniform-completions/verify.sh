#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "${1:?supply the Mathlib directory}" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/{Twist.lean,Twist.olean,Completion.lean,Completion.olean,Mean.lean,Mean.olean,Uniform.lean,log,names,reported}; rmdir -- "$tmp"' EXIT
cp "$src/../square-frobenius/Twist.lean" "$tmp/"
cp "$src/../one-prime/Completion.lean" "$tmp/"
cp "$src/../mean-radical/Mean.lean" "$tmp/"
cp "$src/Uniform.lean" "$tmp/"
cd "$tmp"
sed -nE 's/^(theorem|def|noncomputable def) ([a-zA-Z0-9_]+).*/EllipticRank.Uniform.\2/p' Uniform.lean >names
test "$(wc -l <names)" = 15
sed 's/^/#print axioms /' names >>Uniform.lean
(cd "$lib" && lake env bash -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -DwarningAsError=true -o Twist.olean Twist.lean
  lean -DwarningAsError=true -o Completion.olean Completion.lean
  lean -DwarningAsError=true -o Mean.olean Mean.lean
  lean -DwarningAsError=true Uniform.lean
' _ "$tmp") | tee log
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" log > reported
diff -u names reported
python3 -I "$src/controls.py"
