#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/miller-cover19-20261130
old=research/prime_conductor_gap80_20261031/miller-cover-native-20261130
label=${1:?fresh control label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/miller-cover-runs/control19-$label"
test ! -e "$out" && test -z "$(git status --porcelain)"
branch=$(git branch --show-current)
head=$(git rev-parse HEAD)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
if pgrep -f '^/workspace/recovery-tools/(focused-(candidate|preinverse)-target/release/conductor-isogeny isogeny-|conductor-endpoint-target/release/conductor-endpoint-bench bench|native/usr/bin/gp |miller-cover-target-[^/]+/release/conductor-miller-cover-prototype )' >/dev/null; then
  echo 'Existing numerical experiment active; degree19 remains pending.' >&2; exit 2
fi
sha256sum -c "$old/source.sha256"
sha256sum -c "$old/replay-source.sha256"
sha256sum -c "$old/replay-success.sha256"
sha256sum -c "$study/source.sha256"
printf '1a92838dc4f09d584b8b99f11b1318f1171fb00154259ff2094d4ebe84d0ed05  /workspace/recovery-tools/miller-cover-target-a/release/conductor-miller-cover-prototype\n' | sha256sum -c -
mkdir -p "$out/gp" "$out/native"
trap 'status=$?; printf "%s\n" "$status" > "$out/exit"; date -u "+%Y-%m-%dT%H:%M:%SZ" > "$out/end-utc.txt"' EXIT
printf 'branch=%s\nsource=%s\nremote=%s\n' "$branch" "$head" "$remote" > "$out/checkpoint.txt"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
uname -a > "$out/host.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
printf '96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp\n' | sha256sum -c - > "$out/GP-backend-check.txt"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
export MILLER19_OUT="$out/gp"
ulimit -v 2097152
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
run_stage() {
  local name=$1
  local seconds=$2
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
run_stage dense 120 "${gp[@]}" "$repo/$study/control19.gp"
grep -q '^PASS degree19/' "$out/dense.stdout"
sha256sum "$out/gp/source-certificate.gpvec" "$out/gp/dense-polynomials.gpvec" > "$out/GP-source-inputs.sha256"
run_stage native-batch 300 bash "$repo/$study/batch-native.sh" "$out"
export MILLER19_OUT="$out"
run_stage check 120 "${gp[@]}" "$repo/$study/check-native.gp"
grep -q '^PASS760 ' "$out/check.stdout"
python3 "$old/prepare-invalid-inputs.py" "$out/gp/input-case1.json" "$out/gp"
binary=/workspace/recovery-tools/miller-cover-target-a/release/conductor-miller-cover-prototype
for name in source kernel square-twist unknown-key subgroup; do
  printf '%q ' "$binary" --input "$out/gp/invalid-$name.json" --out "$out/invalid-$name-result.json" > "$out/invalid-$name.command"
  printf '\n' >> "$out/invalid-$name.command"
  set +e
  timeout --kill-after=5s 60s "$binary" --input "$out/gp/invalid-$name.json" --out "$out/invalid-$name-result.json" > "$out/invalid-$name.stdout" 2> "$out/invalid-$name.stderr"
  status=$?
  set -e
  printf '%s\n' "$status" > "$out/invalid-$name.exit"
  test "$status" = 2 && test ! -e "$out/invalid-$name-result.json"
  grep -q '^ERROR: ' "$out/invalid-$name.stderr"
done
