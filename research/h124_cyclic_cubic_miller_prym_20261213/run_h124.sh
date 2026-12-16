#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "usage: run_h124.sh OUTPUT_DIRECTORY" >&2
  exit 2
fi

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
output_dir=$1
compiler=${H124_RUSTC:-rustc}
lean_bin=${H124_LEAN:-lean}
lean_path=${H124_LEAN_PATH:-}

mkdir -p "$output_dir/bin" "$output_dir/run-1" "$output_dir/run-2" "$output_dir/mutations"

"$compiler" --version > "$output_dir/rustc-version.txt"
"$compiler" --edition=2021 -O -D warnings "$script_dir/h124_producer.rs" -o "$output_dir/bin/h124-producer"
"$compiler" --edition=2021 -O -D warnings "$script_dir/h124_verifier.rs" -o "$output_dir/bin/h124-verifier"
"$compiler" --edition=2021 -O -D warnings "$script_dir/h124_scorer.rs" -o "$output_dir/bin/h124-scorer"
"$compiler" --edition=2021 -O -D warnings "$script_dir/h124_mutator.rs" -o "$output_dir/bin/h124-mutator"

"$output_dir/bin/h124-producer" --selftest | tee "$output_dir/producer-selftest.txt"
"$output_dir/bin/h124-verifier" --selftest | tee "$output_dir/verifier-selftest.txt"
"$output_dir/bin/h124-scorer" --selftest | tee "$output_dir/scorer-selftest.txt"
"$output_dir/bin/h124-mutator" --selftest | tee "$output_dir/mutator-selftest.txt"

if [[ -n "$lean_path" ]]; then
  LEAN_PATH="$lean_path" "$lean_bin" "$script_dir/lean/H124CyclicCubicMillerPrym.lean" > "$output_dir/lean.txt" 2>&1
else
  "$lean_bin" "$script_dir/lean/H124CyclicCubicMillerPrym.lean" > "$output_dir/lean.txt" 2>&1
fi
if grep -Eq 'sorryAx|declaration uses' "$output_dir/lean.txt"; then
  echo "Lean audit found forbidden axiom" >&2
  exit 1
fi

run_once() {
  local destination=$1
  python3 "$script_dir/h124_time.py" "$destination/producer-time.json" -- \
    "$output_dir/bin/h124-producer" --generate \
    "$destination/features.tsv" "$destination/labels.tsv" "$destination/costs.tsv" \
    > "$destination/producer.txt" 2> "$destination/producer.err"
  python3 "$script_dir/h124_time.py" "$destination/verifier-time.json" -- \
    "$output_dir/bin/h124-verifier" --verify \
    "$destination/features.tsv" "$destination/labels.tsv" "$destination/costs.tsv" \
    > "$destination/verifier.txt" 2> "$destination/verifier.err"
  python3 "$script_dir/h124_time.py" "$destination/scorer-time.json" -- \
    "$output_dir/bin/h124-scorer" --score \
    "$destination/features.tsv" "$destination/labels.tsv" "$destination/result.json" \
    > "$destination/scorer.txt" 2> "$destination/scorer.err"
  sha256sum "$destination/features.tsv" "$destination/labels.tsv" \
    "$destination/costs.tsv" "$destination/result.json" > "$destination/SHA256SUMS"
}

run_once "$output_dir/run-1"
run_once "$output_dir/run-2"

for artifact in features.tsv labels.tsv costs.tsv result.json; do
  cmp "$output_dir/run-1/$artifact" "$output_dir/run-2/$artifact"
done

for mutation in local-unit twist-class cover-count symmetric-feature scalar-label charged-cost; do
  mutation_dir="$output_dir/mutations/$mutation"
  mkdir -p "$mutation_dir"
  cp "$output_dir/run-1/features.tsv" "$mutation_dir/features.tsv"
  cp "$output_dir/run-1/labels.tsv" "$mutation_dir/labels.tsv"
  cp "$output_dir/run-1/costs.tsv" "$mutation_dir/costs.tsv"
  "$output_dir/bin/h124-mutator" --mutate "$mutation" "$mutation_dir"
  set +e
  "$output_dir/bin/h124-verifier" --verify \
    "$mutation_dir/features.tsv" "$mutation_dir/labels.tsv" "$mutation_dir/costs.tsv" \
    > "$mutation_dir/verifier.txt" 2> "$mutation_dir/verifier.err"
  status=$?
  set -e
  if [[ $status -eq 0 ]]; then
    echo "mutation unexpectedly accepted: $mutation" >&2
    exit 1
  fi
  printf '%s\n' "$status" > "$mutation_dir/verifier-exit.txt"
  sha256sum "$mutation_dir/features.tsv" "$mutation_dir/labels.tsv" \
    "$mutation_dir/costs.tsv" "$mutation_dir/verifier.txt" \
    "$mutation_dir/verifier.err" > "$mutation_dir/SHA256SUMS"
done

python3 - "$output_dir" <<'PY'
import json
import os
import platform
import sys

root = sys.argv[1]
with open(os.path.join(root, "run-1", "result.json"), encoding="utf-8") as handle:
    result = json.load(handle)
manifest = {
    "format": "h124-run-manifest-v1",
    "protocol": "H124-CYCLIC-CUBIC-MILLER-PRYM-001",
    "platform": platform.platform(),
    "python": platform.python_version(),
    "producer_replays": 2,
    "verifier_passes": 2,
    "scorer_replays": 2,
    "mutation_refusals": 6,
    "byte_identical": True,
    "result": result,
}
with open(os.path.join(root, "manifest.json"), "w", encoding="utf-8") as handle:
    json.dump(manifest, handle, indent=2, sort_keys=True)
    handle.write("\n")
PY

find "$output_dir" -type f ! -path '*/bin/*' -print0 | sort -z | xargs -0 sha256sum > "$output_dir/ALL_SHA256SUMS"
echo "h124 run: pass output=$output_dir"
