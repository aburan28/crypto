#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-wide-endpoint-20261130
out=${1:?fresh output}
bash "$study/gate-v4.sh" "$out"
sha256sum -c "$study/source-v5.sha256" > "$out/source-v5-check.txt"
