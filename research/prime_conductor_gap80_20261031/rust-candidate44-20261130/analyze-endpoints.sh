#!/bin/bash
# Reuse frozen native descriptive statistics after full independent replay.
set -euo pipefail
label=${1:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-candidate44-20261130
out=/workspace/recovery-tools/conductor44-runs/endpoint-analysis-$label
bash "$study/gate.sh" "$out"
sha256sum -c "$study/endpoint-completed.sha256" > "$out/completed-input-check.txt"
sha256sum -c "$study/endpoint-tools.sha256" > "$out/endpoint-tools-check.txt"
source "$study/endpoint-backend.sh"
check_endpoint_backend "$out"
binary=/workspace/recovery-tools/conductor-analysis-target/release/conductor-endpoint-analysis
printf 'c35ac50cb3677f49a98a524addf675a371b64d823f16f8df4dc22b8cb4148f12  %s\n' "$binary" | sha256sum -c - > "$out/native-check.txt"
source_dir=research/prime_conductor_gap80_20261031/rust-bench-20261130/analysis
sha256sum "$binary" "$study/analyze-endpoints.sh" "$source_dir/main.rs" "$source_dir/Cargo.toml" "$source_dir/Cargo.lock" src/cryptanalysis/curve_id.rs >> "$out/pre-call.sha256"
input=/workspace/recovery-tools/conductor44-runs/endpoint-bench-a/data/records.jsonl
fixture=/workspace/recovery-tools/conductor44-runs/endpoint-prepare-a/data/cases.json
cmd=(timeout --kill-after=5s 120s "$binary" "$input" "$fixture" "$out/data")
printf '%q ' "${cmd[@]}" > "$out/command.txt"
printf '\n' >> "$out/command.txt"
ulimit -v 12582912
set +e
"${cmd[@]}" > "$out/stdout" 2> "$out/stderr"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
test "$status" = 0
test ! -s "$out/stderr"
test -s "$out/data/summary.json"
