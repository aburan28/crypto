#!/usr/bin/env bash
set -euo pipefail

study_dir=$(cd "$(dirname "$0")" && pwd)
repo_dir=$(cd "$study_dir/../.." && pwd)
evidence_dir=${1:-$study_dir/evidence-dickson}
target_dir=${PPLUS_S5_TARGET_DIR:-$study_dir/native/target}
preflight=$(mktemp)
trap 'rm -f "$preflight"' EXIT

cd "$repo_dir"
PPLUS_S5_CUSTODY=${PPLUS_S5_CUSTODY:-} \
PPLUS_S5_TARGET_DIR="$target_dir" \
  "$study_dir/git_custody_gate_dickson.sh" > "$preflight"
mkdir -p "$evidence_dir"
mv "$preflight" "$evidence_dir/custody-preflight.json"
trap - EXIT

"$target_dir/release/nonlinear-orbit-candidate" --dickson \
  > "$evidence_dir/CANDIDATE.txt"
"$target_dir/release/nonlinear-orbit-verify" "$evidence_dir/CANDIDATE.txt" \
  > "$evidence_dir/VERIFIER.txt"
sed 's/coefficient_match=1/coefficient_match=0/' "$evidence_dir/CANDIDATE.txt" \
  > "$evidence_dir/CANDIDATE-CORRUPTED.txt"
if "$target_dir/release/nonlinear-orbit-verify" \
    "$evidence_dir/CANDIDATE-CORRUPTED.txt" \
    > "$evidence_dir/CORRUPTION-STDOUT.txt" \
    2> "$evidence_dir/CORRUPTION-STDERR.txt"; then
  printf 'corrupted transcript was accepted\n' >&2
  exit 1
fi
printf 'corruption_rejected=1\n' > "$evidence_dir/CORRUPTION.txt"
sha256sum "$evidence_dir"/* > "$evidence_dir/SHA256SUMS"
