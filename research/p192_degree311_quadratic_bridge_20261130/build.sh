#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_quadratic_bridge_20261130
out=${1:-$study/build/bridge}
opt=${2:--O3}
mkdir -p "$(dirname "$out")"
${CXX:-g++} -std=c++20 "$opt" -Wall -Wextra -Wpedantic   -I"${JSON_INCLUDE:-/workspace/.p192-replay-deps}" "$study/bridge.cpp"   -lgmpxx -lgmp -lcrypto -o "$out"
