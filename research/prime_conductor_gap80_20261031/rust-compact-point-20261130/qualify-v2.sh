#!/bin/bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel);cd "$repo"
study=research/prime_conductor_gap80_20261031/rust-compact-point-20261130
label=${1:?fresh label};[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]]
out="/workspace/recovery-tools/compact-point-runs/qualify-$label"
bash "$study/gate-v2.sh" "$out"
trap 'status=$?;printf "%s\n" "$status" > "$out/exit";date -u "+%Y-%m-%dT%H:%M:%SZ" > "$out/end-utc.txt"' EXIT
sha256sum -c "$study/backend-built-v2.sha256" > "$out/built-backend-check.txt"
printf '96db9f9c75bcf665232278476bb752777086f6a86d1f645cb03a966987b96140  /workspace/recovery-tools/native/usr/bin/gp\n' | sha256sum -c - > "$out/GP-check.txt"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu COMPACT_POINT_OUT="$out" COMPACT_KERNEL_RECEIPT="$out/kernel-certificate.gpvec"
ulimit -v 4194304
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
gp=(/workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari)
binary=/workspace/recovery-tools/compact-point-target-b/release/conductor-compact-point-bench
run_stage fixtures 30 python3 "$repo/$study/prepare-point-fixtures.py" "$out/fixtures"
sha256sum "$out/fixtures/fixture.json" "$out/fixtures/expected.gpvec" "$out/fixtures/inputs.sha256" > "$out/fixture.sha256"
run_stage native 300 "$binary" point-qualify "$out/fixtures/fixture.json" "$out/native"
run_stage audit-copy 30 python3 "$repo/$study/prepare-point-audit.py" "$out/native" "$out/native-audit.gpvec"
run_stage point-check 120 "${gp[@]}" "$repo/$study/check-points.gp"
rg -q '^PASS compact point API:' "$out/point-check.stdout"
run_stage kernel-check 120 "${gp[@]}" "$repo/$study/check-reverse-kernel.gp"
rg -q '^PASS actual80 reverse-kernel parameter:' "$out/kernel-check.stdout"
run_stage invalid-fixtures 30 python3 "$repo/$study/prepare-invalid-points.py" "$out/fixtures/fixture.json" "$out/invalid-fixtures"
for name in source-query-in-parameters unknown-scalar origin-extra-fields outside-field nondecimal; do
 cmd=("$binary" point-qualify "$out/invalid-fixtures/$name.json" "$out/invalid-$name")
 printf '%q ' "${cmd[@]}" > "$out/invalid-$name.command";printf '\n' >> "$out/invalid-$name.command"
 set +e
 timeout --kill-after=5s 60s "${cmd[@]}" > "$out/invalid-$name.stdout" 2> "$out/invalid-$name.stderr"
 status=$?
 set -e
 printf '%s\n' "$status" > "$out/invalid-$name.exit"
 test "$status" = 2 && test ! -e "$out/invalid-$name/completed.json"
 rg -q '^ERROR:' "$out/invalid-$name.stderr"
done
