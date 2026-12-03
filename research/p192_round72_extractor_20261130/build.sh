#!/usr/bin/env bash
set -euo pipefail
task_root=$(git rev-parse --show-toplevel)
cd "$task_root"
mkdir -p research/p192_round72_extractor_20261130/build
g++ -std=c++20 "${2:--O3}" -DNDEBUG -Wall -Wextra -Wpedantic \
  -I/workspace/.p192-replay-deps \
  research/p192_round72_extractor_20261130/extractor.cpp \
  -lgmpxx -lgmp -lcrypto \
  -o "${1:-research/p192_round72_extractor_20261130/build/extractor}"
