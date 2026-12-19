#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 1 ]]; then
    printf 'Usage: %s /path/to/mathlib4\n' "$0" >&2
    exit 2
fi
src=$(cd -- "$(dirname -- "$0")" && pwd)
lib=$(cd -- "$1" && pwd)
revision=56a005855ea17e0b0958f73ec801ae140b0a1679
test "$(git -C "$lib" rev-parse HEAD)" = "$revision"
printf 'Mathlib %s\n' "$revision"
tmp=$(mktemp -d)
trap 'rm -f -- "$tmp"/*.lean "$tmp"/*.olean "$tmp/log" "$tmp/controls" "$tmp/names" "$tmp/reported" "$tmp/gp"; rmdir -- "$tmp"' EXIT
cp "$src/../finite-depth/Depth.lean" "$src/Tower.lean" "$src/Mirror.lean" "$tmp/"
(
  cd "$tmp"
  echo 'f797bd06ec96ca7cbaae9da1b245a88bee88f879746135368c56609672980a97  Depth.lean' | sha256sum -c -
  for mod in Depth Tower Mirror; do
    awk -v prefix="EllipticRank.$mod." '
      /^namespace Data$/ { prefix = prefix "Data." }
      /^theorem / { print prefix $2 }
    ' "$mod.lean"
  done > names
  test "$(wc -l < names)" = 44
  sed 's/^/#print axioms /' names >> Mirror.lean
)
(
  cd "$lib"
  lake env bash -euc '
    tmp=$1
    export LEAN_PATH="$tmp:$LEAN_PATH"
    for mod in Tower Depth; do
      lean -R "$tmp" -DwarningAsError=true -o "$tmp/$mod.olean" "$tmp/$mod.lean"
    done
    lean -R "$tmp" -DwarningAsError=true "$tmp/Mirror.lean"
  ' verify "$tmp"
) | tee "$tmp/log"
ax='(propext|Classical\.choice|Quot\.sound)'
sed -nE "s/^'([^']+)' depends on axioms: \\[$ax(, $ax)*\\]$/\\1/p; s/^'([^']+)' does not depend on any axioms$/\\1/p" "$tmp/log" > "$tmp/reported"
diff -u "$tmp/names" "$tmp/reported"
cc -std=c11 -pedantic -Wall -Wextra -Werror -UNDEBUG "$src/controls.c" -o "$tmp/controls"
"$tmp/controls"
gp -fq -s 64M "$src/rank.gp" > "$tmp/gp" 2>&1
test "$(wc -l < "$tmp/gp")" = 2
test "$(head -1 "$tmp/gp")" = '41 rank interval [2, 2] pure dimensions [2, 2]'
test "$(tail -1 "$tmp/gp")" = '113 rank interval [0, 2] pure dimensions [2, 2]'
cat "$tmp/gp"
