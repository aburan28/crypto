#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact-fields80-20261130
point=research/prime_conductor_gap80_20261031/rust-compact-point-20261130
label=${1:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
base=/workspace/recovery-tools/fields80-runs
out="$base/panels-$label"
test ! -e "$out" && test -z "$(git status --porcelain)"
head=$(git rev-parse HEAD)
branch=$(git branch --show-current)
remote=$(git -c credential.helper= -c 'credential.https://github.com.helper=!gh auth git-credential' ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
test "$(cat "$base/qualification-a/exit")" = 0
sha256sum -c "$study/endpoint-source-v2.sha256"
sha256sum -c "$study/panel-runner-v2.sha256"
mkdir -p "$out/field1/fixtures" "$out/field2/fixtures"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u +%FT%TZ > "$out/end-utc.txt"' EXIT
date -u +%FT%TZ > "$out/start-utc.txt"
printf 'source=%s\nbranch=%s\n' "$head" "$branch" > "$out/checkpoint.txt"
cat > "$out/backend.sha256" <<'PIN'
96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp
dfb8b6f04491f51be48d777f81eb9ad9544a2eb9d8251b9cae36f3b0e150223a  /workspace/recovery-tools/compact-endpoint-target-f/release/conductor-compact-endpoint-bench
PIN
sha256sum -c "$out/backend.sha256" > "$out/backend-check.txt"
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
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
export PANEL_ANSWERS=/workspace/recovery-tools/compact-endpoint-runs/endpoint-resume-v6-f/inputs/answers.gpvec
for field in 1 2; do
 f="$out/field$field"
 export PANEL_FIELD_INPUT="$base/qualification-a/field$field" PANEL_OUT="$f/fixtures" COMPACT_POINT_OUT="$f"
 printf 'PANEL_FIELD_INPUT=%s\nPANEL_OUT=%s\nPANEL_ANSWERS=%s\nCOMPACT_POINT_OUT=%s\n' "$PANEL_FIELD_INPUT" "$PANEL_OUT" "$PANEL_ANSWERS" "$COMPACT_POINT_OUT" > "$f/environment.txt"
 run_stage "field$field/gp-prepare" 180 "${gp[@]}" "$repo/$study/prepare-panel-v2.gp"
 rg -q '^PASS GP prepared32' "$f/gp-prepare.stdout"
 run_stage "field$field/encode" 30 python3 "$repo/$study/encode-panel.py" "$PANEL_FIELD_INPUT" "$f/fixtures"
 sha256sum "$f/fixtures/"* > "$f/fixtures.sha256"
 run_stage "field$field/native-point" 180 "$binary" point-qualify "$f/fixtures/fixture.json" "$f/native"
 run_stage "field$field/audit-copy" 30 python3 "$repo/$point/prepare-point-audit.py" "$f/native" "$f/native-audit.gpvec"
 run_stage "field$field/point-replay" 180 "${gp[@]}" "$repo/$point/check-points.gp"
 rg -q '^PASS compact point API:' "$f/point-replay.stdout"
done
printf 'PASS both new fixed80 endpoint input panels prepared and independently point-qualified; no timing run yet.\n'
