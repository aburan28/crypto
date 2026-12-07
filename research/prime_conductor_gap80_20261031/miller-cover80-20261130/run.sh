#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/miller-cover80-20261130
old=research/prime_conductor_gap80_20261031/miller-cover-native-20261130
label=${1:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/miller-cover-runs/compact80-$label"
test ! -e "$out" && test -z "$(git status --porcelain)"
branch=$(git branch --show-current)
head=$(git rev-parse HEAD)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
if pgrep -f '^/workspace/recovery-tools/(focused-(candidate|preinverse)-target/release/conductor-isogeny isogeny-|conductor-endpoint-target/release/conductor-endpoint-bench bench|native/usr/bin/gp |miller-cover-target-[^/]+/release/conductor-miller-cover-prototype )' >/dev/null; then
 echo 'Existing numerical experiment active.' >&2;exit 2
fi
sha256sum -c "$old/source.sha256"
sha256sum -c research/prime_conductor_gap80_20261031/miller-cover19-20261130/control19-success.sha256
sha256sum -c "$study/source.sha256"
mkdir -p "$out"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u "+%Y-%m-%dT%H:%M:%SZ" > "$out/end-utc.txt"' EXIT
printf 'branch=%s\nsource=%s\nremote=%s\n' "$branch" "$head" "$remote" > "$out/checkpoint.txt"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
cat > "$out/backend.sha256" <<'PIN'
070c43b78ec3dae493201b7080757c89570174a338e0f9b733e634601597a0c2  /workspace/recovery-tools/focused-preinverse-target/release/conductor-isogeny
094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf  /workspace/recovery-tools/libcrypto_flint_bridge_threads4.so
96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp
1a92838dc4f09d584b8b99f11b1318f1171fb00154259ff2094d4ebe84d0ed05  /workspace/recovery-tools/miller-cover-target-a/release/conductor-miller-cover-prototype
PIN
sha256sum -c "$out/backend.sha256" > "$out/backend-check.txt"
printf 'candidate_compiled_source=bf8c54f3bad6e06bbdd564ba9de522d4713cbfc5\nprototype_compiled_source=3be8ebd59c5e48c254a59f15a4bfbfa0cad5922f\n' > "$out/compiled-source.txt"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
ulimit -v 4194304
run_stage() {
 local name=$1 seconds=$2
 shift 2
 printf '%q ' "$@" > "$out/$name.command"
 printf '\n' >> "$out/$name.command"
 set +e
 timeout --kill-after=5s "${seconds}s" "$@" > "$out/$name.stdout" 2> "$out/$name.stderr"
 local status=$?
 set -e
 printf '%s\n' "$status" > "$out/$name.exit"
 test "$status" = 0 && test ! -s "$out/$name.stderr"
}
run_stage generate 300 /workspace/recovery-tools/focused-preinverse-target/release/conductor-isogeny isogeny-candidate --out "$out/source" --native-library /workspace/recovery-tools/libcrypto_flint_bridge_threads4.so --native-sha256 094a409e5e7ad253d55e15a2ae25ac0308aef88dc2b0cad6c8e8b7edb5b71cbf --degree-bits 80 --seed 2026113080 --q-draws 100000 --degree-trials 1000000 --point-trials 4096
export CANDIDATE_AUDIT_INPUT="$out/source/candidate-audit.gpvec" CANDIDATE_OUT="$out/source" MILLER80_OUT="$out"
sha256sum "$out/source/candidate.json" "$CANDIDATE_AUDIT_INPUT" > "$out/candidate-inputs.sha256"
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
run_stage source-check 300 "${gp[@]}" "$repo/$study/check-source.gp"
rg -q '^PASS80 source' "$out/source-check.stdout"
sha256sum "$out/source/native-input.json" "$out/source/source-certificate.gpvec" "$out/source/panel.gpvec" > "$out/native-inputs.sha256"
run_stage native 300 /workspace/recovery-tools/miller-cover-target-a/release/conductor-miller-cover-prototype --input "$out/source/native-input.json" --out "$out/native-result.json"
run_stage audit-copy 30 python3 "$repo/$study/prepare-audit.py" "$out/native-result.json" "$out/native-audit.gpvec"
sha256sum "$out/native-result.json" "$out/native-audit.gpvec" > "$out/replay-inputs.sha256"
run_stage replay 120 "${gp[@]}" "$repo/$study/check-native.gp"
rg -q '^PASS80 native' "$out/replay.stdout"
test -s "$out/function-circuit-certificate.gpvec"
