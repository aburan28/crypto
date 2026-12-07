#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel);cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact-endpoints-20261130
label=${1:?fresh label};[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/compact-endpoint-runs/endpoint-$label";bash "$study/gate-v3.sh" "$out"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u "+%Y-%m-%dT%H:%M:%SZ" > "$out/end-utc.txt"' EXIT
sha256sum -c "$study/backend-built-v3.sha256" > "$out/binary-check.txt"
sha256sum -c "$study/qualified-endpoint-v3.sha256" > "$out/qualification-check.txt"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu ENDPOINT_OUT="$out"
printf "96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp\n" | sha256sum -c - > "$out/GP-check.txt"
ulimit -v 4194304
run_stage(){ local name=$1 seconds=$2;shift 2;printf '%q ' "$@" > "$out/$name.command";printf '\n' >> "$out/$name.command";set +e;timeout --kill-after=5s "${seconds}s" "$@" > "$out/$name.stdout" 2> "$out/$name.stderr";local status=$?;set -e;printf '%s\n' "$status" > "$out/$name.exit";test "$status" = 0 && test ! -s "$out/$name.stderr"; }
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
binary=/workspace/recovery-tools/compact-endpoint-target-c/release/conductor-compact-endpoint-bench
run_stage prepare 120 "$binary" compact-prepare /workspace/recovery-tools/compact-point-runs/qualify-v2-b/fixtures/fixture.json "$out/inputs"
sha256sum "$out/inputs/"* > "$out/inputs.sha256"
cmp "$out/inputs/cases.json" /workspace/recovery-tools/compact-endpoint-runs/endpoint-v2-b/inputs/cases.json
cmp "$out/inputs/answers.gpvec" /workspace/recovery-tools/compact-endpoint-runs/endpoint-v2-b/inputs/answers.gpvec
run_stage native 1800 "$binary" compact-bench "$out/inputs/cases.json" "$out/native"
export BENCH_REPLAY="$out/native/replay.gpvec" BENCH_ANSWERS="$out/inputs/answers.gpvec"
run_stage endpoint-check 180 "${gp[@]}" "$repo/$study/replay.gp";rg -q '^PASS independent endpoint replay:' "$out/endpoint-check.stdout"
run_stage compact-check 180 "${gp[@]}" "$repo/$study/check-compact.gp";rg -q '^PASS independent compact endpoint replay:' "$out/compact-check.stdout"
