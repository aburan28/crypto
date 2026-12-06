#!/bin/bash
# Invoked only beneath the outer300s batch budget and its published parent gate.
set -euo pipefail
out=${1:?whole fresh experiment output}
repo=$(git rev-parse --show-toplevel)
study=research/prime_conductor_gap80_20261031/miller-cover19-20261130
binary=/workspace/recovery-tools/miller-cover-target-a/release/conductor-miller-cover-prototype
for caseid in $(seq 1 60); do
  input="$out/gp/input-case$caseid.json"
  result="$out/native/result-case$caseid.json"
  test -s "$input" && test ! -e "$result"
  printf '%q ' "$binary" --input "$input" --out "$result" > "$out/native/case$caseid.command"
  printf '\n' >> "$out/native/case$caseid.command"
  set +e
  timeout --kill-after=5s 60s "$binary" --input "$input" --out "$result" > "$out/native/case$caseid.stdout" 2> "$out/native/case$caseid.stderr"
  status=$?
  set -e
  printf '%s\n' "$status" > "$out/native/case$caseid.exit"
  test "$status" = 0 && test ! -s "$out/native/case$caseid.stderr"
  python3 "$repo/$study/prepare-native-audit.py" "$result" "$out/native/audit-case$caseid.gpvec"
done
