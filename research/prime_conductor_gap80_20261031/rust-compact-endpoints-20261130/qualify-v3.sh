#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel);cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact-endpoints-20261130
point=research/prime_conductor_gap80_20261031/rust-compact-point-20261130
wide=research/prime_conductor_gap80_20261031/rust-wide-endpoint-20261130
label=${1:?fresh label};[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/compact-endpoint-runs/qualify-$label";bash "$study/gate-v3.sh" "$out"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u "+%Y-%m-%dT%H:%M:%SZ" > "$out/end-utc.txt"' EXIT
sha256sum -c "$study/backend-built-v3.sha256" > "$out/binary-check.txt"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
printf "96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp\n" | sha256sum -c - > "$out/GP-check.txt"
ulimit -v 4194304
run_stage(){ local name=$1 seconds=$2;shift 2;printf '%q ' "$@" > "$out/$name.command";printf '\n' >> "$out/$name.command";set +e;timeout --kill-after=5s "${seconds}s" "$@" > "$out/$name.stdout" 2> "$out/$name.stderr";local status=$?;set -e;printf '%s\n' "$status" > "$out/$name.exit";test "$status" = 0 && test ! -s "$out/$name.stderr"; }
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
binary=/workspace/recovery-tools/compact-endpoint-target-c/release/conductor-compact-endpoint-bench
mkdir "$out/point"
export COMPACT_POINT_OUT="$out/point"
run_stage point-fixtures 30 python3 "$repo/$point/prepare-point-fixtures.py" "$out/point/fixtures"
run_stage point-native 300 "$binary" point-qualify "$out/point/fixtures/fixture.json" "$out/point/native"
run_stage point-copy 30 python3 "$repo/$point/prepare-point-audit.py" "$out/point/native" "$out/point/native-audit.gpvec"
run_stage point-check 120 "${gp[@]}" "$repo/$point/check-points.gp";rg -q '^PASS compact point API:' "$out/point-check.stdout"
run_stage invalid-fixtures 30 python3 "$repo/$point/prepare-invalid-points.py" "$out/point/fixtures/fixture.json" "$out/invalid-fixtures"
for name in source-query-in-parameters unknown-scalar origin-extra-fields outside-field nondecimal;do
 cmd=("$binary" point-qualify "$out/invalid-fixtures/$name.json" "$out/invalid-$name");printf '%q ' "${cmd[@]}" > "$out/invalid-$name.command";printf '\n' >> "$out/invalid-$name.command"
 set +e;timeout --kill-after=5s 60s "${cmd[@]}" > "$out/invalid-$name.stdout" 2> "$out/invalid-$name.stderr";status=$?;set -e
 printf '%s\n' "$status" > "$out/invalid-$name.exit";test "$status" = 2 && test ! -e "$out/invalid-$name/completed.json";rg -q '^ERROR:' "$out/invalid-$name.stderr"
done
mkdir "$out/wide"
cp /workspace/recovery-tools/wide-cofactor-runs/qualify-v5-a/fixture-hex.json "$out/wide/fixture-hex.json"
cp /workspace/recovery-tools/wide-cofactor-runs/qualify-v5-a/expected-parameters.gpvec "$out/wide/expected-parameters.gpvec"
export WIDE_PROJECT_OUT="$out/wide"
run_stage wide-native 300 "$binary" project-qualify "$out/wide/fixture-hex.json" "$out/wide/native"
run_stage wide-copy 30 python3 "$repo/$wide/prepare-projector-audit.py" "$out/wide/native/records.jsonl" "$out/wide/native-audit.gpvec"
run_stage wide-check 120 "${gp[@]}" "$repo/$wide/check-projector-v2.gp";rg -q '^PASS wide projector:' "$out/wide-check.stdout"
run_stage finite-native 300 "$binary" qualify "$out/finite"
export BENCH_REPLAY="$out/finite/replay.gpvec" BENCH_ANSWERS="$out/finite/answers.gpvec"
run_stage finite-check 120 "${gp[@]}" "$repo/$study/replay.gp";rg -q '^PASS independent endpoint replay:' "$out/finite-check.stdout"
