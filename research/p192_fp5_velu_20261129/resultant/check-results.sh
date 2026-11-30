#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -I/workspace/.p192-replay-deps audit.cpp -lcrypto -o build/audit
run=runs/local-20261130-a
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
build/audit "$run/result.json" "$run/samples.jsonl" "$run/isolation.jsonl" > "$scratch/audit.json"
cmp AUDIT.json "$scratch/audit.json"
for mutation in '.summary[0].summary.median += 1' '.rounds |= .[1:]' '.aa_controls[0].accepted = true' '.rounds[0].round = 1'; do
  jq "$mutation" "$run/result.json" > "$scratch/bad.json"
  if build/audit "$scratch/bad.json" "$run/samples.jsonl" "$run/isolation.jsonl" > /dev/null 2> "$scratch/error"; then
    echo 'corruption unexpectedly accepted' >&2; exit 1
  fi
  cat "$scratch/error"
done
cmp "$run/pre-call.sha256" "$run/post-call.sha256"
(cd .. && sha256sum -c resultant/FROZEN_INPUTS.sha256 && sha256sum -c "resultant/$run/output-sha256.txt")
echo 'Native summary/schedule replay, four corruption controls and frozen hashes passed.'
