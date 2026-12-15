#!/bin/sh
# No external data, network, crates or random choices.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -f "$out/tests" "$out/check" "$out/witness.txt" && rmdir "$out"' EXIT
rustc --version
rustc --edition=2021 -D warnings -C overflow-checks=yes -O --test main.rs -o "$out/tests"
"$out/tests"
rustc --edition=2021 -D warnings -C overflow-checks=yes -O main.rs -o "$out/check"
"$out/check" >"$out/witness.txt"
diff -u witness.txt "$out/witness.txt"
echo "The genus four trace matches the recorded witness."
