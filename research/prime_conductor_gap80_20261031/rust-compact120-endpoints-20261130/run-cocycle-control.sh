#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact120-endpoints-20261130
label=${1:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/compact120-endpoint-runs/cocycle-$label"
test ! -e "$out"
test -z "$(git status --porcelain)"
head=$(git rev-parse HEAD)
branch=$(git branch --show-current)
remote=$(git ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
if pgrep -f '^/workspace/recovery-tools/(native/usr/bin/gp |compact-endpoint-target-[^/]+/release/conductor-compact-endpoint-bench |cocycle-control-target-[^/]+/release/conductor-native-cocycle-control )' >/dev/null; then
 echo 'Numerical job active.' >&2;exit 2
fi
sha256sum -c "$study/source.sha256"
mkdir -p "$out"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u +%FT%TZ > "$out/end-utc.txt"' EXIT
printf 'source=%s\nbranch=%s\nremote=%s\n' "$head" "$branch" "$remote" > "$out/checkpoint.txt"
date -u +%FT%TZ > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
export PATH=/workspace/recovery-tools/rust-1.100/bin:$PATH
export CARGO_HOME=/workspace/recovery-tools/cargo-home
export CARGO_TARGET_DIR=/workspace/recovery-tools/cocycle-control-target-a
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
rustc -Vv > "$out/compiler.txt"
printf '96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp\n' > "$out/gp.sha256"
sha256sum -c "$out/gp.sha256" > "$out/gp-check.txt"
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
 test "$status" = 0
 if [[ "$name" != build ]]; then test ! -s "$out/$name.stderr";fi
}
run_stage build 180 cargo build --release --locked --offline --manifest-path "$repo/$study/Cargo.toml"
binary="$CARGO_TARGET_DIR/release/conductor-native-cocycle-control"
sha256sum "$binary" > "$out/native-binary.sha256"
export COCYCLE_FIXTURE="$repo/research/prime_conductor_gap80_20261031/rust-compact-global-certificate-20261130/degree3-fixture.gpvec"
export COCYCLE_FIELD=/workspace/recovery-tools/compact120-qualification-a-extracted/qualification-a
export COCYCLE_OUT="$out" COCYCLE_NATIVE="$out/native-small"
printf 'COCYCLE_FIXTURE=%s\nCOCYCLE_FIELD=%s\nCOCYCLE_OUT=%s\nCOCYCLE_NATIVE=%s\n' "$COCYCLE_FIXTURE" "$COCYCLE_FIELD" "$COCYCLE_OUT" "$COCYCLE_NATIVE" > "$out/environment.txt"
sha256sum "$COCYCLE_FIXTURE" "$COCYCLE_FIELD/native-audit.gpvec" "$COCYCLE_FIELD/source/candidate-audit.gpvec" > "$out/input-pins.sha256"
run_stage native-small 60 "$binary" "$COCYCLE_FIXTURE" "$COCYCLE_NATIVE"
run_stage independent-replay 120 /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$study/check-cocycle.gp"
rg -q '^PASS native cocycle independent small replay:' "$out/independent-replay.stdout"
rg -q '^PASS GP-only actual120 cocycle formula control:' "$out/independent-replay.stdout"
printf 'PASS declared native small and GP large cocycle controls; no large native implementation, benchmark or conductor promotion.\n'
