#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_round72_public_coverage_20261130
frozen=research/p192_round72_tail_multipoint_20261130
deps=${P192_FLINT_DEPS:-/workspace/.p192-flint-deps/root}
output=${1:-$study/build/coverage}
opt=${2:--O3}
mkdir -p "$study/build" "$(dirname "$output")"
test "$(rg -c '^int main\(int argc,char\*\*argv\) \{' "$frozen/extractor.cpp")" = 1
sed 's/^int main(int argc,char\*\*argv) {/int coverage72_frozen_extractor_unused_main(int argc,char**argv) {/' \
  "$frozen/extractor.cpp" > "$study/build/frozen-extractor.inc.new"
if test -f "$study/build/frozen-extractor.inc"; then
  cmp "$study/build/frozen-extractor.inc" "$study/build/frozen-extractor.inc.new"
  rm "$study/build/frozen-extractor.inc.new"
else
  mv "$study/build/frozen-extractor.inc.new" "$study/build/frozen-extractor.inc"
fi
sha256sum "$frozen/extractor.cpp" "$study/build/frozen-extractor.inc"
g++ -std=c++20 "$opt" -DNDEBUG -Wall -Wextra -Wpedantic \
  -I"$frozen" -I/workspace/.p192-replay-deps -isystem "$deps/usr/include" \
  "$study/coverage.cpp" -L "$deps/usr/lib/x86_64-linux-gnu" \
  -Wl,-rpath,"$deps/usr/lib/x86_64-linux-gnu" \
  -lflint -lgmpxx -lgmp -lcrypto -o "$output"
