#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/miller-origin-chart-20261130
label=${1:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/miller-cover-runs/origin-v2-$label"
test ! -e "$out" && test -z "$(git status --porcelain)"
branch=$(git branch --show-current);head=$(git rev-parse HEAD)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
if pgrep -f '^/workspace/recovery-tools/(focused-(candidate|preinverse)-target/release/conductor-isogeny isogeny-|conductor-endpoint-target/release/conductor-endpoint-bench bench|native/usr/bin/gp |miller-cover-target-[^/]+/release/conductor-miller-cover-prototype )' >/dev/null;then echo 'Existing numerical experiment active.' >&2;exit 2;fi
sha256sum -c "$study/source-v2.sha256"
sha256sum -c research/prime_conductor_gap80_20261031/miller-cover-native-20261130/replay-success.sha256
sha256sum -c research/prime_conductor_gap80_20261031/miller-cover19-20261130/control19-success.sha256
sha256sum -c research/prime_conductor_gap80_20261031/miller-cover80-20261130/compact80-success.sha256
mkdir -p "$out"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u "+%Y-%m-%dT%H:%M:%SZ" > "$out/end-utc.txt"' EXIT
printf 'branch=%s\nsource=%s\nremote=%s\n' "$branch" "$head" "$remote" > "$out/checkpoint.txt"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
uname -a > "$out/host.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
printf '96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp\n' | sha256sum -c - > "$out/backend-check.txt"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
ulimit -v 2097152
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
run_stage copy 30 python3 "$repo/$study/prepare-cases.py" "$out/cases.gpvec"
export ORIGIN_CASES="$out/cases.gpvec" ORIGIN_RECEIPT="$out/chart-receipt.gpvec"
run_stage chart 120 /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$study/check-chart-v2.gp"
rg -q '^PASS origin charts:' "$out/chart.stdout"
test -s "$out/chart-receipt.gpvec"
