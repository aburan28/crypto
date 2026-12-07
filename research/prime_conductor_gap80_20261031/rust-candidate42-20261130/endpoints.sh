#!/bin/bash
# Same frozen production benchmark, a new independently checked field/endpoints.
set -euo pipefail
stage=${1:?qualify, qual-check, prepare or bench}
label=${2:?fresh label}
[[ "$stage" =~ ^(qualify|qual-check|prepare|bench)$ && "$label" =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031
local_study="$study/rust-candidate42-20261130"
bench="$study/rust-bench-20261130"
runs=/workspace/recovery-tools/conductor42-runs
out="$runs/endpoint-$stage-$label"
bash "$local_study/gate.sh" "$out"
sha256sum -c "$local_study/dual-success.sha256" > "$out/dual-prerequisite-check.txt"
sha256sum -c "$bench/backend.sha256" > "$out/backend-check.txt"
sha256sum "$local_study/endpoints.sh" "$bench/replay.gp" >> "$out/pre-call.sha256"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
binary=/workspace/recovery-tools/conductor-endpoint-target/release/conductor-endpoint-bench
ulimit -v 12582912
if [[ "$stage" == qualify ]]; then
  cmd=(timeout --kill-after=5s 300s "$binary" qualify "$out/data")
elif [[ "$stage" == qual-check ]]; then
  previous="$runs/endpoint-qualify-$label"
  test "$(cat "$previous/exit")" = 0
  test ! -s "$previous/stderr"
  export BENCH_ANSWERS="$previous/data/answers.gpvec" BENCH_REPLAY="$previous/data/replay.gpvec"
  sha256sum "$BENCH_ANSWERS" "$BENCH_REPLAY" >> "$out/pre-call.sha256"
  cmd=(timeout --kill-after=5s 300s /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$bench/replay.gp")
else
  sha256sum -c "$local_study/endpoint-qualified.sha256" > "$out/endpoint-qualification-check.txt"
  if [[ "$stage" == prepare ]]; then
    candidate="$runs/generate-a/raw/candidate.json"
    map="$runs/main-a/result.json"
    sha256sum "$candidate" "$map" >> "$out/pre-call.sha256"
    cmd=(timeout --kill-after=5s 120s "$binary" prepare "$candidate" "$map" "$out/data")
  else
    sha256sum -c "$local_study/endpoint-inputs.sha256" > "$out/input-check.txt"
    cmd=(timeout --kill-after=5s 3600s "$binary" bench "$runs/endpoint-prepare-a/data/cases.json" "$out/data")
    record=$(python3 tools/benchrec.py init --slug conductor42-endpoints-l0 --problem conductor42:endpoint-diagnostics)
    printf '%s\n' "$record" > "$out/bench-record.txt"
    cmd=(python3 tools/benchrec.py run "$record" -- "${cmd[@]}")
  fi
fi
printf '%q ' "${cmd[@]}" > "$out/command.txt"
printf '\n' >> "$out/command.txt"
set +e
"${cmd[@]}" > "$out/stdout" 2> "$out/stderr"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
test "$status" -eq 0 || { echo "Incomplete stage retained at $out" >&2; exit "$status"; }
test ! -s "$out/stderr"
if [[ "$stage" == bench ]]; then
  export BENCH_REPLAY="$out/data/replay.gpvec" BENCH_ANSWERS="$runs/endpoint-prepare-a/data/answers.gpvec"
  sha256sum "$BENCH_REPLAY" "$BENCH_ANSWERS" >> "$out/pre-call.sha256"
  set +e
  timeout --kill-after=5s 300s /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$bench/replay.gp" > "$out/replay.stdout" 2> "$out/replay.stderr"
  replay_status=$?
  set -e
  printf '%s\n' "$replay_status" > "$out/replay.exit"
  date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/replay-end-utc.txt"
  test "$replay_status" -eq 0
  test ! -s "$out/replay.stderr"
  rg -q '^PASS independent endpoint replay' "$out/replay.stdout"
  test -s "$out/data/completed.json"
elif [[ "$stage" == qual-check ]]; then
  rg -q '^PASS independent endpoint replay' "$out/stdout"
elif [[ "$stage" == qualify ]]; then
  test -s "$out/data/summary.json"
else
  test -s "$out/data/cases.json"
fi
