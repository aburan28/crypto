#!/bin/bash
# Build custody only: materialize missing literal includes from the pinned Git
# tree, without replacing existing files or running any included content.
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-runtime-20261129
receipt="$study/hydrated-literal-inputs.txt"
test ! -e "$receipt" || { echo 'fresh hydration receipt required' >&2; exit 2; }
touch "$receipt"
while IFS=: read -r source_file literal; do
  relative=${literal#*\"}
  relative=${relative%\"*}
  target=$(realpath -m "$(dirname "$source_file")/$relative")
  [[ "$target" == "$repo/"* ]] || continue
  test ! -e "$target" || continue
  relative=${target#"$repo/"}
  git ls-files --error-unmatch -- "$relative" >/dev/null 2>&1 || continue
  mkdir -p "$(dirname "$target")"
  git show "HEAD:$relative" > "$target"
  sha256sum "$relative" >> "$receipt"
done < <(rg -N -o 'include_(str|bytes)!\("[^\"]+"\)' src -g '*.rs')
