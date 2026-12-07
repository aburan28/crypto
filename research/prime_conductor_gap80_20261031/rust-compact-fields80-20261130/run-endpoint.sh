#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact-fields80-20261130
old=research/prime_conductor_gap80_20261031/rust-compact-endpoints-20261130
field=${1:?field1 or2}
[[ "$field" =~ ^[12]$ ]]
label=${2:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
predecessor=${3:-}
out="/workspace/recovery-tools/fields80-runs/endpoint-field$field-$label"
test ! -e "$out" && test -z "$(git status --porcelain)"
head=$(git rev-parse HEAD)
branch=$(git branch --show-current)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
test "$(cat /workspace/recovery-tools/fields80-runs/panels-c/exit)" = 0
sha256sum -c "$study/inputs.sha256"
sha256sum -c "$study/measurement-runner.sha256"
sha256sum -c "$study/endpoint-source-v2.sha256"
if pgrep -f '^/workspace/recovery-tools/(native/usr/bin/gp |compact-endpoint-target-[^/]+/release/conductor-compact-endpoint-bench )' >/dev/null; then
 echo 'Numerical job active' >&2;exit 2
fi
mkdir -p "$out/inputs"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u +%FT%TZ > "$out/end-utc.txt"' EXIT
date -u +%FT%TZ > "$out/start-utc.txt"
printf 'source=%s\nbranch=%s\nfield=%s\npredecessor=%s\n' "$head" "$branch" "$field" "$predecessor" > "$out/checkpoint.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
cat > "$out/backend.sha256" <<'PIN'
96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp
dfb8b6f04491f51be48d777f81eb9ad9544a2eb9d8251b9cae36f3b0e150223a  /workspace/recovery-tools/compact-endpoint-target-f/release/conductor-compact-endpoint-bench
PIN
sha256sum -c "$out/backend.sha256" > "$out/backend-check.txt"
cp "$study/inputs/field$field-cases.json" "$out/inputs/cases.json"
cp "$study/inputs/answers.gpvec" "$out/inputs/answers.gpvec"
cp "$study/inputs/field$field-compact-context.gpvec" "$out/inputs/compact-context.gpvec"
sha256sum "$out/inputs/"* > "$out/inputs.sha256"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
ulimit -v 4194304
run_stage() {
 local name=$1 seconds=$2
 shift 2
 printf '%q ' "$@" > "$out/$name.command"
 printf '\n' >> "$out/$name.command"
 date -u +%FT%TZ > "$out/$name.start-utc.txt"
 set +e
 timeout --kill-after=5s "${seconds}s" "$@" > "$out/$name.stdout" 2> "$out/$name.stderr"
 local status=$?
 set -e
 printf '%s\n' "$status" > "$out/$name.exit"
 date -u +%FT%TZ > "$out/$name.end-utc.txt"
 test "$status" = 0 && test ! -s "$out/$name.stderr"
}
binary=/workspace/recovery-tools/compact-endpoint-target-f/release/conductor-compact-endpoint-bench
if [ -n "$predecessor" ]; then
 test "$(cat "$predecessor/native.exit")" = 124 || test "$(cat "$predecessor/native.exit")" = 137
 cmp "$predecessor/inputs/cases.json" "$out/inputs/cases.json"
 run_stage native 1800 "$binary" compact-resume "$out/inputs/cases.json" "$predecessor" "$out/native"
else
 run_stage native 1800 "$binary" compact-bench "$out/inputs/cases.json" "$out/native"
fi
export ENDPOINT_OUT="$out" BENCH_REPLAY="$out/native/replay.gpvec" BENCH_ANSWERS="$out/inputs/answers.gpvec" COMPACT_CONTEXT_INPUT="$out/inputs/compact-context.gpvec"
printf 'ENDPOINT_OUT=%s\nBENCH_REPLAY=%s\nBENCH_ANSWERS=%s\nCOMPACT_CONTEXT_INPUT=%s\n' "$ENDPOINT_OUT" "$BENCH_REPLAY" "$BENCH_ANSWERS" "$COMPACT_CONTEXT_INPUT" > "$out/replay-environment.txt"
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
run_stage endpoint-check 180 "${gp[@]}" "$repo/$old/replay.gp"
rg -q '^PASS independent endpoint replay:' "$out/endpoint-check.stdout"
run_stage compact-check 180 "${gp[@]}" "$repo/$study/check-compact.gp"
rg -q '^PASS independent compact endpoint replay:' "$out/compact-check.stdout"
printf 'PASS full matched endpoint panel and independent compact/endpoint replay for field%s.\n' "$field"
