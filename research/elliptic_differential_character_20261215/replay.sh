#!/usr/bin/env bash
set -euo pipefail
study=$(cd "$(dirname "$0")" && pwd)
cd "${1:?pass the Mathlib checkout directory}"
test "$(git rev-parse HEAD)" = cfc55fc58714a59dc06e6e79edc6d1d95140d3c2
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
for name in IntegralProjector CurveSquaresAPI002 Character; do
  LEAN_PATH="$build:${LEAN_PATH:-}" lake env lean --root="$study" -o "$build/$name.olean" "$study/$name.lean" > "$build/$name.txt"
  if grep -E 'sorryAx|warning:|error:' "$build/$name.txt"; then exit 1; fi
done
cmp "$build/Character.txt" "$study/expected.txt"
grep -c 'depends on axioms' "$build/Character.txt"
