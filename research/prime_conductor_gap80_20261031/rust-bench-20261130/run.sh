#!/bin/bash
set -euo pipefail
stage=${1:?qualify, qual-check, prepare, bench or check}
label=${2:-a}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
[[ "$stage" =~ ^(qualify|qual-check|prepare|bench|check)$ ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031
bench="$study/rust-bench-20261130"
runs=/workspace/recovery-tools/conductor-local-runs
out="$runs/endpoint-$stage-$label"
bash "$study/rust-local-20261130/git-custody.sh" "$out" inverse
sha256sum -c "$bench/backend.sha256" > "$out/backend-check.txt"
sha256sum -c "$study/rust-local-20261130/dual-success.sha256" > "$out/dual-check.txt"
sha256sum "$bench/run.sh" "$bench/replay.gp" >> "$out/pre-call.sha256"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
binary=/workspace/recovery-tools/conductor-endpoint-target/release/conductor-endpoint-bench
ulimit -v 12582912
if [[ "$stage" == qualify ]]; then
  cmd=(timeout --kill-after=60s 300s "$binary" qualify "$out/data")
elif [[ "$stage" == prepare ]]; then
  test "$(cat "$runs/endpoint-qual-check-c/exit")" = 0
  rg -q '^PASS independent endpoint replay' "$runs/endpoint-qual-check-c/stdout"
  cmd=(timeout --kill-after=60s 120s "$binary" prepare "$study/rust-cm40-20261129/candidate.json" "$study/rust-local-20261130/constructed40-result.json" "$out/data")
elif [[ "$stage" == bench ]]; then
  test "$(cat "$runs/endpoint-qual-check-c/exit")" = 0
  rg -q '^PASS independent endpoint replay' "$runs/endpoint-qual-check-c/stdout"
  sha256sum -c "$bench/inputs.sha256" > "$out/input-check.txt"
  cmd=(timeout --kill-after=60s 3600s "$binary" bench "$runs/endpoint-prepare-a/data/cases.json" "$out/data")
  record=$(python3 tools/benchrec.py init --slug conductor40-endpoints-l0 --problem conductor40:endpoint-diagnostics)
  printf '%s\n' "$record" > "$out/bench-record.txt"
  cmd=(python3 tools/benchrec.py run "$record" -- "${cmd[@]}")
else
  previous="$runs/endpoint-qualify-a"
  export BENCH_ANSWERS="$previous/data/answers.gpvec"
  if [[ "$stage" == check ]]; then
    previous="$runs/endpoint-bench-a"
    export BENCH_ANSWERS="$runs/endpoint-prepare-a/data/answers.gpvec"
  fi
  test "$(cat "$previous/exit")" = 0
  test ! -s "$previous/stderr"
  export BENCH_REPLAY="$previous/data/replay.gpvec"
  sha256sum "$BENCH_REPLAY" "$BENCH_ANSWERS" >> "$out/pre-call.sha256"
  cmd=(timeout --kill-after=5s 300s /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$bench/replay.gp")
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
  export BENCH_REPLAY="$out/data/replay.gpvec"
  export BENCH_ANSWERS="$runs/endpoint-prepare-a/data/answers.gpvec"
  set +e
  timeout --kill-after=5s 300s /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$bench/replay.gp" > "$out/replay.stdout" 2> "$out/replay.stderr"
  replay_status=$?
  set -e
  printf '%s\n' "$replay_status" > "$out/replay.exit"
  date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/replay-end-utc.txt"
  test "$replay_status" -eq 0
  test ! -s "$out/replay.stderr"
  rg -q '^PASS independent endpoint replay' "$out/replay.stdout"
fi
if [[ "$stage" == check || "$stage" == qual-check ]]; then
  rg -q '^PASS independent endpoint replay' "$out/stdout"
elif [[ "$stage" == qualify ]]; then
  test -s "$out/data/summary.json"
elif [[ "$stage" == bench ]]; then
  test -s "$out/data/completed.json"
else
  test -s "$out/data/cases.json"
fi
