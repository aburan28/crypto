#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_fp5_poles_20261130
prior=research/p192_degree311_signed_extension_jet_20261130
output=${1:-$study/build/poles}
opt=${2:--O3}
mkdir -p "$study/build" "$(dirname "$output")"
test "$(rg -c '^int main\(int argc,char \*\*argv\) \{' "$prior/dispatch.cpp")" = 1
sed 's/^int main(int argc,char \*\*argv) {/int poles311_frozen_dispatch_unused_main(int argc,char **argv) {/' \
 "$prior/dispatch.cpp" > "$study/build/frozen-dispatch.inc.new"
if test -f "$study/build/frozen-dispatch.inc"; then
 cmp "$study/build/frozen-dispatch.inc" "$study/build/frozen-dispatch.inc.new"
 rm "$study/build/frozen-dispatch.inc.new"
else
 mv "$study/build/frozen-dispatch.inc.new" "$study/build/frozen-dispatch.inc"
fi
sha256sum "$prior/dispatch.cpp" "$study/build/frozen-dispatch.inc"
${CXX:-g++} -std=c++20 "$opt" -DNDEBUG -Wall -Wextra -Wpedantic \
 -I"$prior" -I"${JSON_INCLUDE:-/workspace/.p192-replay-deps}" \
 "$study/poles.cpp" -lgmpxx -lgmp -lcrypto -o "$output"
