#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel);cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact-endpoints-20261130
label=${1:?fresh label};[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/compact-endpoint-runs/resume-control-$label";bash "$study/gate-v6.sh" "$out"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u "+%Y-%m-%dT%H:%M:%SZ" > "$out/end-utc.txt"' EXIT
sha256sum -c "$study/backend-built-v6.sha256" > "$out/binary-check.txt"
sha256sum -c "$study/qualified-endpoint-v6.sha256" > "$out/ordinary-qualification-check.txt"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
printf '96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp\n' | sha256sum -c - > "$out/GP-check.txt"
ulimit -v 4194304
run_stage(){ local name=$1 seconds=$2;shift 2;printf '%q ' "$@" > "$out/$name.command";printf '\n' >> "$out/$name.command";set +e;timeout --kill-after=5s "${seconds}s" "$@" > "$out/$name.stdout" 2> "$out/$name.stderr";local status=$?;set -e;printf '%s\n' "$status" > "$out/$name.exit";test "$status" = 0 && test ! -s "$out/$name.stderr"; }
binary=/workspace/recovery-tools/compact-endpoint-target-f/release/conductor-compact-endpoint-bench
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
run_stage prepare-control 60 "$binary" resume-prepare-control "$out/inputs"
sha256sum "$out/inputs/"* > "$out/inputs.sha256"
run_stage full-control 300 "$binary" compact-bench "$out/inputs/cases.json" "$out/full"
run_stage prefix-fixtures 60 "$binary" resume-control-prefix "$out/full" "$out/inputs/cases.json" "$out/synthetic"
run_stage resumed-control 300 "$binary" compact-resume "$out/inputs/cases.json" "$out/synthetic/positive" "$out/resumed"
run_stage exact-control 60 "$binary" resume-check-control "$out/full" "$out/resumed" "$out/synthetic/positive" "$out/exact"
rg -q '^PASS restart control:' "$out/exact-control.stdout"
export BENCH_REPLAY="$out/resumed/replay.gpvec" BENCH_ANSWERS="$out/inputs/answers.gpvec"
run_stage independent-control 120 "${gp[@]}" "$repo/$study/resume-control-replay.gp"
rg -q '^PASS independent endpoint replay:' "$out/independent-control.stdout"
for name in nonresource changed-input missing-row changed-seed paired-counter;do
 cmd=("$binary" compact-resume "$out/inputs/cases.json" "$out/synthetic/$name" "$out/invalid-$name")
 printf '%q ' "${cmd[@]}" > "$out/invalid-$name.command";printf '\n' >> "$out/invalid-$name.command"
 set +e;timeout --kill-after=5s 60s "${cmd[@]}" > "$out/invalid-$name.stdout" 2> "$out/invalid-$name.stderr";status=$?;set -e
 printf '%s\n' "$status" > "$out/invalid-$name.exit"
 test "$status" = 101 && test ! -e "$out/invalid-$name/completed.json"
 rg -q "panicked at" "$out/invalid-$name.stderr"
done
