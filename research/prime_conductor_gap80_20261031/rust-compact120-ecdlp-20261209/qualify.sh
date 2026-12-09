#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact120-ecdlp-20261209
label=${1:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/endpoint120-runs/qualify-$label"
test ! -e "$out"
test -z "$(git status --porcelain)"
head=$(git rev-parse HEAD)
branch=$(git branch --show-current)
remote=$(git ls-remote --exit-code origin "refs/heads/$branch" | cut -f1)
test "$head" = "$remote"
sha256sum -c "$study/source.sha256"
sha256sum -c "$study/backend-binaries.sha256"
if pgrep -f '^/workspace/recovery-tools/(native/usr/bin/gp |endpoint120-backend-restored-a/release/conductor-compact-endpoint-bench )' >/dev/null; then echo 'Numerical job active' >&2;exit 2;fi
mkdir -p "$out/inputs" "$out/wide"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u +%FT%TZ > "$out/end-utc.txt"' EXIT
printf 'source=%s\nbranch=%s\nremote=%s\n' "$head" "$branch" "$remote" > "$out/checkpoint.txt"
date -u +%FT%TZ > "$out/start-utc.txt"
uname -a > "$out/host.txt"
lscpu > "$out/lscpu.txt"
cat /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max > "$out/cgroup.txt"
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
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
binary=/workspace/recovery-tools/endpoint120-backend-restored-a/release/conductor-compact-endpoint-bench
tools=/workspace/recovery-tools/endpoint120-tools-target/release
field=/workspace/recovery-tools/compact120-qualification-a-extracted/qualification-a
prior=/workspace/recovery-tools/endpoint120-priors
export PANEL_FIELD_INPUT="$field" PANEL_OUT="$out/inputs" PANEL_ANSWERS="$prior/endpoint-resume-v6-f/inputs/answers.gpvec" PANEL_BASE_EXPECTED="$prior/qualify-v2-b/fixtures/expected.gpvec"
run_stage prepare 180 "${gp[@]}" "$repo/$study/prepare-panel.gp"
run_stage encode 30 "$tools/encode" "$field" "$prior/endpoint-resume-v6-f/inputs" "$prior/qualify-v2-b/fixtures/fixture.json" "$out/inputs"
sha256sum "$out/inputs/"* > "$out/inputs.sha256"
mkdir "$out/point"
ln -s ../inputs "$out/point/fixtures"
export COMPACT_POINT_OUT="$out/point"
run_stage point-native 300 "$binary" point-qualify "$out/inputs/fixture.json" "$out/point/native"
run_stage point-copy 30 "$tools/audit-copy" point "$out/point/native" "$out/point/native-audit.gpvec"
run_stage point-check 180 "${gp[@]}" "$repo/$study/check-points.gp"
rg -q '^PASS compact point API:' "$out/point-check.stdout"
run_stage invalid-fixtures 30 "$tools/invalid-fixtures" "$out/inputs/fixture.json" "$out/invalid-fixtures"
for name in source-query-in-parameters unknown-scalar origin-extra-fields outside-field nondecimal;do
 cmd=("$binary" point-qualify "$out/invalid-fixtures/$name.json" "$out/invalid-$name")
 printf '%q ' "${cmd[@]}" > "$out/invalid-$name.command";printf '\n' >> "$out/invalid-$name.command"
 date -u +%FT%TZ > "$out/invalid-$name.start-utc.txt"
 set +e;timeout --kill-after=5s 60s "${cmd[@]}" > "$out/invalid-$name.stdout" 2> "$out/invalid-$name.stderr";status=$?;set -e
 printf '%s\n' "$status" > "$out/invalid-$name.exit";date -u +%FT%TZ > "$out/invalid-$name.end-utc.txt"
 test "$status" = 2;test ! -e "$out/invalid-$name/completed.json";rg -q '^ERROR:' "$out/invalid-$name.stderr"
done
cp "$prior/qualify-v6-f/wide/fixture-hex.json" "$prior/qualify-v6-f/wide/expected-parameters.gpvec" "$out/wide/"
export WIDE_PROJECT_OUT="$out/wide"
run_stage wide-native 300 "$binary" project-qualify "$out/wide/fixture-hex.json" "$out/wide/native"
run_stage wide-copy 30 "$tools/audit-copy" wide "$out/wide/native/records.jsonl" "$out/wide/native-audit.gpvec"
run_stage wide-check 180 "${gp[@]}" "$repo/$study/check-projector.gp"
rg -q '^PASS wide projector:' "$out/wide-check.stdout"
run_stage finite-native 300 "$binary" qualify "$out/finite"
export BENCH_REPLAY="$out/finite/replay.gpvec" BENCH_ANSWERS="$out/finite/answers.gpvec"
run_stage finite-check 180 "${gp[@]}" "$repo/$study/replay-control.gp"
rg -q '^PASS independent endpoint replay:' "$out/finite-check.stdout"
printf 'PASS actual120 fixture, full native/independent point/wide/finite controls; full endpoint measurement still pending.\n'
