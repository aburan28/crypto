#!/bin/bash
# Administrative source hydration. Rust's compiler remains authoritative for
# inline-module bases, generated paths and dynamic macros.
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-runtime-20261129
receipt="$study/hydrated-module-inputs.txt"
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
done < <(rg -N -o '#\[path\s*=\s*"[^\"]+"\]' src -g '*.rs')
