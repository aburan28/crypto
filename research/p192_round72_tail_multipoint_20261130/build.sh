#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_round72_tail_multipoint_20261130
deps=${P192_FLINT_DEPS:-/workspace/.p192-flint-deps/root}
mkdir -p "$study/build"
g++ -std=c++20 "${2:--O3}" -DNDEBUG -Wall -Wextra -Wpedantic \
  -I/workspace/.p192-replay-deps -isystem "$deps/usr/include" \
  "$study/extractor.cpp" -L "$deps/usr/lib/x86_64-linux-gnu" \
  -Wl,-rpath,"$deps/usr/lib/x86_64-linux-gnu" \
  -lflint -lgmpxx -lgmp -lcrypto -o "${1:-$study/build/extractor}"
