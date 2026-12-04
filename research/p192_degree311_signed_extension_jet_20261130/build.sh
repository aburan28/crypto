#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_signed_extension_jet_20261130
output=${1:-$study/build/dispatch}
opt=${2:--O3}
mkdir -p "$(dirname "$output")"
${CXX:-g++} -std=c++20 "$opt" -DNDEBUG -Wall -Wextra -Wpedantic \
  -I"${JSON_INCLUDE:-/workspace/.p192-replay-deps}" \
  "$study/dispatch.cpp" -lgmpxx -lgmp -lcrypto -o "$output"
