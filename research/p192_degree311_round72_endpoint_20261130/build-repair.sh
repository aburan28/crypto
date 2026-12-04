#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_round72_endpoint_20261130
output=${1:-$study/build/repair-bindings}
mkdir -p "$(dirname "$output")"
g++ -std=c++20 "${2:--O3}" -DNDEBUG -Wall -Wextra -Wpedantic \
  -I/workspace/.p192-replay-deps "$study/repair_bindings.cpp" \
  -lcrypto -o "$output"
