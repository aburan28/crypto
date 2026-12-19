#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "${1:?supply the Mathlib directory}" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/{Depth.lean,Depth.olean,MixedDepth.lean,MixedDepth.olean,Growing.lean,Growing.olean,Border.lean,Border.olean,Forms.lean,Forms.olean,Twist.lean,Twist.olean,Completion.lean,Completion.olean,Mean.lean,Mean.olean,Uniform.lean,Uniform.olean,Lines.lean,Lines.olean,Binary.lean,Binary.olean,log,names,reported}; rmdir -- "$tmp"' EXIT
cp "$src/../finite-depth/Depth.lean" "$tmp/"
cp "$src/../mixed-depth/MixedDepth.lean" "$tmp/"
cp "$src/../growing-depth/Growing.lean" "$tmp/"
cp "$src/../border-moment/Border.lean" "$tmp/"
cp "$src/../alternating-forms/Forms.lean" "$tmp/"
cp "$src/../square-frobenius/Twist.lean" "$tmp/"
cp "$src/../one-prime/Completion.lean" "$tmp/"
cp "$src/../mean-radical/Mean.lean" "$tmp/"
cp "$src/../uniform-completions/Uniform.lean" "$tmp/"
cp "$src/Lines.lean" "$tmp/"
cp "$src/Binary.lean" "$tmp/"
cd "$tmp"
for n in Lines Binary; do
  sed -nE "s/^(theorem|def|structure|abbrev) ([a-zA-Z0-9_.]+).*/EllipticRank.$n.\\2/p" "$n.lean" >>names
done
test "$(wc -l <names)" = 37
sed 's/^/#print axioms /' names >>Binary.lean
(cd "$lib" && lake env bash -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  for n in Depth MixedDepth Growing Border Forms Twist Completion Mean Uniform Lines Binary; do
    lean -DwarningAsError=true -o "$n.olean" "$n.lean"
  done
' _ "$tmp") | tee log
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" log > reported
diff -u names reported
python3 -I "$src/../uniform-completions/controls.py"
python3 -I "$src/controls.py"
