#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 1 || -e "$1" ]]; then
  printf 'usage: %s NEW_OUTPUT_DIRECTORY\n' "$0" >&2
  exit 2
fi
out=$1
source=research/pdp_implicit_supersingular_toy_20261204/produce.py
expected=66115b29354f15de3a046a1b8943935cb40544a257d09298ae9d47c4a34c4cb7
actual=$(sha256sum "$source" | cut -d' ' -f1)
if [[ "$actual" != "$expected" ]]; then
  printf 'producer hash mismatch: %s\n' "$actual" >&2
  exit 2
fi
mkdir -p "$out"
printf 'source_sha\t924bf72d5d80f2c10635420027ed31dec1c31fc3\n' > "$out/manifest.tsv"
printf 'source_sha256\t%s\n' "$actual" >> "$out/manifest.tsv"
printf 'experiment_sha\t%s\n' "$(git rev-parse HEAD)" >> "$out/manifest.tsv"
allowed=$(awk '/Cpus_allowed_list/ { print $2 }' /proc/self/status)
cpu=${allowed%%[-,]*}
printf 'cpu\t%s\n' "$cpu" >> "$out/manifest.tsv"
code=0
start_ns=$(date +%s%N)
{
  time -p timeout -s TERM -k 2s 10s taskset -c "$cpu" prlimit --as=536870912 -- \
    env PYTHONDONTWRITEBYTECODE=1 python3 "$source" \
    > "$out/case.json" 2> "$out/case.stderr"
} 2> "$out/resource.txt" || code=$?
end_ns=$(date +%s%N)
printf 'exit_code\t%s\nwall_ns\t%s\n' "$code" "$((end_ns - start_ns))" > "$out/flow.tsv"
(
  cd "$out"
  find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS
)
