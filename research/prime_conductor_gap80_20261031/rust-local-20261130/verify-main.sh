#!/bin/bash
# Run only after complete constructor output; independent verification is PARI.
set -euo pipefail
label=${1:?fresh label}
[[ "$label" =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
repo=$(git rev-parse --show-toplevel)
cd "$repo"
study=research/prime_conductor_gap80_20261031
local_study="$study/rust-local-20261130"
result=/workspace/recovery-tools/conductor-local-runs/inverse-main-a/result.json
test -s "$result"
test "$(cat /workspace/recovery-tools/conductor-local-runs/inverse-main-a/exit)" = 0
test ! -s /workspace/recovery-tools/conductor-local-runs/inverse-main-a/stderr
out=/workspace/recovery-tools/conductor-local-runs/verify-main-$label
bash "$local_study/git-custody.sh" "$out" inverse
mkdir "$out/raw"
cp /workspace/recovery-tools/conductor-local-runs/source-a/raw/candidate-audit.gpvec "$out/raw/candidate-audit.gpvec"
/workspace/recovery-tools/receipt-release-target/release/prepare-map-audit "$out/raw" "$result" > "$out/prepare.stdout" 2> "$out/prepare.stderr"
export MAP_AUDIT_INPUT="$out/raw/main-audit.gpvec"
export LD_LIBRARY_PATH=/workspace/recovery-tools/native/usr/lib/x86_64-linux-gnu
sha256sum "$local_study/verify-main.sh" "$study/rust-cm40-20261129/check-main.gp" "$result" "$MAP_AUDIT_INPUT" >> "$out/pre-call.sha256"
cmd=(timeout --kill-after=5s 120s /workspace/recovery-tools/native/usr/bin/gp -q -f -s 512000000 --default datadir=/workspace/recovery-tools/native/usr/share/pari "$repo/$study/rust-cm40-20261129/check-main.gp")
printf '%q ' "${cmd[@]}" > "$out/command.txt"
printf '\n' >> "$out/command.txt"
ulimit -v 12582912
set +e
"${cmd[@]}" > "$out/stdout" 2> "$out/stderr"
status=$?
set -e
printf '%s\n' "$status" > "$out/exit"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$out/end-utc.txt"
test "$status" -eq 0
test ! -s "$out/stderr"
rg -q '^PASS complete evaluated quotient' "$out/stdout"
echo "Independent main checks pass; probe/dual and timings remain separate: $out"
