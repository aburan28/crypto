#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact120-endpoints-20261130/native-large-v1
label=${1:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/direct120-runs/$label"
test ! -e "$out"
test -z "$(git status --porcelain)"
head=$(git rev-parse HEAD)
branch=$(git branch --show-current)
remote=$(git ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
sha256sum -c "$study/source.sha256"
if pgrep -f '^/workspace/recovery-tools/(native/usr/bin/gp |direct120-target-[^/]+/release/conductor-direct-compact120 )' >/dev/null; then echo 'numerical job active' >&2;exit 2;fi
mkdir -p "$out"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u +%FT%TZ > "$out/end-utc.txt"' EXIT
printf 'source=%s\nbranch=%s\nremote=%s\n' "$head" "$branch" "$remote" > "$out/checkpoint.txt"
date -u +%FT%TZ > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /proc/self/status > "$out/launcher-process-status.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
export PATH=/workspace/recovery-tools/rust-1.100/bin:$PATH
export CARGO_HOME=/workspace/recovery-tools/cargo-home
export CARGO_TARGET_DIR=/workspace/recovery-tools/direct120-target-a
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
 if [[ "$name" != build && "$name" != unit ]]; then test ! -s "$out/$name.stderr";fi
}
run_stage build 180 cargo build --release --locked --offline --manifest-path "$repo/$study/Cargo.toml"
run_stage unit 60 cargo test --release --locked --offline --manifest-path "$repo/$study/Cargo.toml"
binary="$CARGO_TARGET_DIR/release/conductor-direct-compact120"
sha256sum "$binary" > "$out/native-binary.sha256"
field=/workspace/recovery-tools/compact120-qualification-a-extracted/qualification-a
sums=/workspace/recovery-tools/compact120-endpoint-runs/cocycle-recovery-a/large-sums.gpvec
sha256sum "$field/source/native-input.json" "$field/native-result.json" "$sums" > "$out/input-pins.sha256"
run_stage qualification 300 taskset -c 2 "$binary" qualify "$field/source/native-input.json" "$field/native-result.json" "$sums" "$out/qualification"
rg -q '^PASS native actual120 direct compact arithmetic:' "$out/qualification.stdout"
export DIRECT120_QUALIFICATION="$out/qualification/complete.json"
run_stage scalar 900 taskset -c 2 "$binary" scalar "$field/source/native-input.json" "$field/native-result.json" "$sums" "$out/scalar"
rg -q '^PASS actual120 matched scalar panel:' "$out/scalar.stdout"
export DIRECT120_FIELD="$field" DIRECT120_REFERENCES="$out/scalar/references.gpvec"
run_stage independent 120 taskset -c 2 /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$study/check-scalar.gp"
rg -q '^PASS independent actual120 matched scalar references:' "$out/independent.stdout"
run_stage reduction 30 "$binary" summary "$out/scalar/rows.partial.jsonl" "$out/scalar-summary.json"
printf 'PASS native120 qualification and paired local scalar diagnostic; global End proof and matched ECDLP remain open.\n'
