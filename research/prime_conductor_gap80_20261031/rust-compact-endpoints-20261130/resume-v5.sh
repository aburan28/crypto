#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel);cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact-endpoints-20261130
label=${1:?fresh label};[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
prefix=/workspace/recovery-tools/compact-endpoint-runs/endpoint-v3-c
[[ "$(cat "$prefix/native.exit")" =~ ^(124|137)$ ]]
out="/workspace/recovery-tools/compact-endpoint-runs/endpoint-$label";bash "$study/gate-v5.sh" "$out"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u "+%Y-%m-%dT%H:%M:%SZ" > "$out/end-utc.txt"' EXIT
sha256sum -c "$study/backend-built-v5.sha256" > "$out/binary-check.txt"
sha256sum -c "$study/qualified-endpoint-v5.sha256" > "$out/qualification-check.txt"
sha256sum -c "$study/qualified-resume-v5.sha256" > "$out/restart-check.txt"
sha256sum -c "$study/censored-v3-successor-input.sha256" > "$out/predecessor-check.txt"
cp -a "$prefix/inputs" "$out/inputs"
sha256sum "$out/inputs/"* > "$out/inputs.sha256"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu ENDPOINT_OUT="$out"
printf '96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp\n' | sha256sum -c - > "$out/GP-check.txt"
ulimit -v 4194304
run_stage(){ local name=$1 seconds=$2;shift 2;printf '%q ' "$@" > "$out/$name.command";printf '\n' >> "$out/$name.command";set +e;timeout --kill-after=5s "${seconds}s" "$@" > "$out/$name.stdout" 2> "$out/$name.stderr";local status=$?;set -e;printf '%s\n' "$status" > "$out/$name.exit";test "$status" = 0 && test ! -s "$out/$name.stderr"; }
binary=/workspace/recovery-tools/compact-endpoint-target-e/release/conductor-compact-endpoint-bench
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
run_stage native 1800 "$binary" compact-resume "$out/inputs/cases.json" "$prefix" "$out/native"
export BENCH_REPLAY="$out/native/replay.gpvec" BENCH_ANSWERS="$out/inputs/answers.gpvec"
run_stage endpoint-check 180 "${gp[@]}" "$repo/$study/replay.gp";rg -q '^PASS independent endpoint replay:' "$out/endpoint-check.stdout"
run_stage compact-check 180 "${gp[@]}" "$repo/$study/check-compact.gp";rg -q '^PASS independent compact endpoint replay:' "$out/compact-check.stdout"
