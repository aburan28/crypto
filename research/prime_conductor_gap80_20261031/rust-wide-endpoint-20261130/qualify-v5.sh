#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel);cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-wide-endpoint-20261130
label=${1:?fresh label};[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/wide-cofactor-runs/qualify-v5-$label"
bash "$study/gate-v5.sh" "$out"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u "+%Y-%m-%dT%H:%M:%SZ" > "$out/end-utc.txt"' EXIT
sha256sum -c "$study/backend-built.sha256" > "$out/built-backend-check.txt"
sha256sum -c /workspace/conductor-runtime-handoff-20261130/research/prime_conductor_gap80_20261031/rust-candidate44-20261130/main-success.sha256 > "$out/source44-check.txt"
printf '96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp\n' | sha256sum -c - > "$out/GP-check.txt"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu WIDE_PROJECT_OUT="$out"
ulimit -v 4194304
run_stage(){
 local name=$1 seconds=$2;shift 2
 printf '%q ' "$@" > "$out/$name.command";printf '\n' >> "$out/$name.command"
 set +e
 timeout --kill-after=5s "${seconds}s" "$@" > "$out/$name.stdout" 2> "$out/$name.stderr"
 local status=$?
 set -e
 printf '%s\n' "$status" > "$out/$name.exit"
 test "$status" = 0 && test ! -s "$out/$name.stderr"
}
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
binary=/workspace/recovery-tools/conductor-wide-target-c/release/conductor-wide-endpoint-bench
run_stage fixture 120 "${gp[@]}" "$repo/$study/prepare-projector-v2.gp"
sha256sum "$out/fixture.json" "$out/expected-parameters.gpvec" > "$out/fixture.sha256"
run_stage point-encoding 30 python3 "$repo/$study/encode-native-points.py" "$out/fixture.json" "$out/fixture-hex.json"
sha256sum "$out/fixture.json" "$out/fixture-hex.json" >> "$out/fixture.sha256"
run_stage projector 300 "$binary" project-qualify "$out/fixture-hex.json" "$out/native"
run_stage copy 30 python3 "$repo/$study/prepare-projector-audit.py" "$out/native/records.jsonl" "$out/native-audit.gpvec"
run_stage projector-check 120 "${gp[@]}" "$repo/$study/check-projector-v2.gp"
rg -q '^PASS wide projector:' "$out/projector-check.stdout"
run_stage finite-solvers 300 "$binary" qualify "$out/finite-solvers"
export BENCH_REPLAY="$out/finite-solvers/replay.gpvec" BENCH_ANSWERS="$out/finite-solvers/answers.gpvec"
run_stage finite-check 120 "${gp[@]}" "$repo/$study/replay.gp"
rg -q '^PASS independent endpoint replay' "$out/finite-check.stdout"
