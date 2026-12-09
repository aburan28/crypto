#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact120-ecdlp-20261209
label=${1:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/endpoint120-runs/endpoint-$label"
test ! -e "$out"
test -z "$(git status --porcelain)"
head=$(git rev-parse HEAD)
branch=$(git branch --show-current)
remote=$(git ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
sha256sum -c "$study/endpoint-source.sha256"
sha256sum -c "$study/backend-binaries.sha256"
sha256sum -c /workspace/recovery-tools/wide-backend-f13-v3/SHA256SUMS > /dev/null
if pgrep -f '^/workspace/recovery-tools/(native/usr/bin/gp |endpoint120-backend-restored-a/release/conductor-compact-endpoint-bench )' >/dev/null; then echo 'Numerical job active' >&2;exit 2;fi
mkdir -p "$out/inputs"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u +%FT%TZ > "$out/end-utc.txt"' EXIT
printf 'source=%s\nbranch=%s\nremote=%s\n' "$head" "$branch" "$remote" > "$out/checkpoint.txt"
date -u +%FT%TZ > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /proc/self/status > "$out/launcher-process-status.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
cp "$study/inputs/"* "$out/inputs/"
sha256sum "$out/inputs/"* > "$out/input-pins.sha256"
cp "$study/backend-binaries.sha256" "$out/"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
ulimit -v 4194304
run_stage(){
 local name=$1 seconds=$2;shift 2
 printf '%q ' "$@" > "$out/$name.command";printf '\n' >> "$out/$name.command"
 date -u +%FT%TZ > "$out/$name.start-utc.txt"
 set +e;timeout --kill-after=5s "${seconds}s" "$@" > "$out/$name.stdout" 2> "$out/$name.stderr";local status=$?;set -e
 printf '%s\n' "$status" > "$out/$name.exit";date -u +%FT%TZ > "$out/$name.end-utc.txt"
 test "$status" = 0;test ! -s "$out/$name.stderr"
}
binary=/workspace/recovery-tools/endpoint120-backend-restored-a/release/conductor-compact-endpoint-bench
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
run_stage native 5400 taskset -c 2 "$binary" compact-bench "$out/inputs/cases.json" "$out/native"
export ENDPOINT_OUT="$out" BENCH_REPLAY="$out/native/replay.gpvec" BENCH_ANSWERS="$out/inputs/answers.gpvec" COMPACT_CONTEXT_INPUT="$out/inputs/compact-context.gpvec"
run_stage endpoint-check 180 "${gp[@]}" "$repo/$study/replay120.gp"
rg -q '^PASS independent endpoint replay:' "$out/endpoint-check.stdout"
run_stage compact-check 180 "${gp[@]}" "$repo/$study/check-compact.gp"
rg -q '^PASS independent compact endpoint replay:' "$out/compact-check.stdout"
printf 'PASS full actual120matched endpoint workload and independent replays; L0 diagnosis, global End certification remains open.\n'
