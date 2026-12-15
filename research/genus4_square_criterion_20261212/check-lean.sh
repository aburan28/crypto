#!/bin/sh
# Run with the pinned Lean distribution on PATH. No Mathlib or Lake
# dependency is needed. Capture the exact evidence in lean-output.txt.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out"/Criterion.* "$out"/log && rmdir "$out"' EXIT
export LEAN_PATH="$out"
case "$(lean --version)" in
  "Lean (version 4.35.0,"*) ;;
  *) echo "Use Lean 4.35.0 as pinned in lean-toolchain" >&2; exit 1 ;;
esac
{
  lean --version
  lean -o "$out/Criterion.olean" Criterion.lean &&
  leanchecker --fresh -v Criterion
} > "$out/log" 2>&1 || { cat "$out/log"; exit 1; }
cat "$out/log"
diff -u lean-output.txt "$out/log"
