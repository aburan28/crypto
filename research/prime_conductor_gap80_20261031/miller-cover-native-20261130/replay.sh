#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/miller-cover-native-20261130
label=${1:?fresh replay label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/miller-cover-runs/replay-$label"
control=/workspace/recovery-tools/miller-cover-runs/control3-a
build=/workspace/recovery-tools/miller-cover-runs/build-a
test ! -e "$out"
test -z "$(git status --porcelain)"
branch=$(git branch --show-current)
head=$(git rev-parse HEAD)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
if pgrep -f '^/workspace/recovery-tools/(focused-(candidate|preinverse)-target/release/conductor-isogeny isogeny-|conductor-endpoint-target/release/conductor-endpoint-bench bench|native/usr/bin/gp |miller-cover-target-[^/]+/release/conductor-miller-cover-prototype )' >/dev/null; then
  echo 'A numerical experiment is active.' >&2; exit 2
fi
test "$(cat "$control/exit")" = 0 && test ! -s "$control/stderr"
test "$(cat "$build/exit")" = 0
sha256sum -c "$build/binary.sha256"
sha256sum -c "$study/source.sha256"
sha256sum -c "$study/replay-source.sha256"
sha256sum -c research/prime_conductor_gap80_20261031/miller-cover-20261130/control3-success.sha256
mkdir -p "$out/prepared"
trap 'status=$?; printf "%s\n" "$status" > "$out/exit"; date -u "+%Y-%m-%dT%H:%M:%SZ" > "$out/end-utc.txt"' EXIT
printf 'branch=%s\nsource=%s\nremote=%s\n' "$branch" "$head" "$remote" > "$out/checkpoint.txt"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/start-utc.txt"
cp "$build/binary.sha256" "$out/"
printf '96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp\n' | sha256sum -c - > "$out/gp-backend-check.txt"
sha256sum "$control/coordinates.gpvec" "$control/stdout" > "$out/fixture.sha256"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
export MILLER_CONTROL_RAW="$control" MILLER_PREPARED_OUT="$out/prepared" MILLER_REPLAY_OUT="$out"
export MILLER_CONTROL_RECEIPT="sha256:$(sha256sum "$control/coordinates.gpvec" | cut -f1 -d' ')"
ulimit -v 2097152
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
binary=/workspace/recovery-tools/miller-cover-target-a/release/conductor-miller-cover-prototype
run_stage() {
  local name=$1
  shift
  printf '%q ' "$@" > "$out/$name.command"
  printf '\n' >> "$out/$name.command"
  set +e
  timeout --kill-after=5s 60s "$@" > "$out/$name.stdout" 2> "$out/$name.stderr"
  local status=$?
  set -e
  printf '%s\n' "$status" > "$out/$name.exit"
  test "$status" = 0 && test ! -s "$out/$name.stderr"
}
run_stage prepare "${gp[@]}" "$repo/$study/prepare-control3.gp"
grep -q '^PASS ' "$out/prepare.stdout"
for line in 1 2 3 4; do
  run_stage "native-$line" "$binary" --input "$out/prepared/input-line$line.json" --out "$out/result-line$line.json"
  python3 "$study/prepare-native-audit.py" "$out/result-line$line.json" "$out/line$line.gpvec"
done
run_stage check "${gp[@]}" "$repo/$study/replay-control3.gp"
grep -q '^PASS168 ' "$out/check.stdout"
python3 "$study/prepare-invalid-inputs.py" "$out/prepared/input-line1.json" "$out/prepared"
for name in source kernel square-twist unknown-key subgroup; do
  printf '%q ' "$binary" --input "$out/prepared/invalid-$name.json" --out "$out/invalid-$name-result.json" > "$out/invalid-$name.command"
  printf '\n' >> "$out/invalid-$name.command"
  set +e
  timeout --kill-after=5s 60s "$binary" --input "$out/prepared/invalid-$name.json" --out "$out/invalid-$name-result.json" > "$out/invalid-$name.stdout" 2> "$out/invalid-$name.stderr"
  status=$?
  set -e
  printf '%s\n' "$status" > "$out/invalid-$name.exit"
  test "$status" = 2 && test ! -e "$out/invalid-$name-result.json"
  grep -q '^ERROR: ' "$out/invalid-$name.stderr"
done
printf '0\n' > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
