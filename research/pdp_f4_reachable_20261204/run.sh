#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 2 || ! -x "$1" || -e "$2" ]]; then
  printf 'usage: %s PINNED_BINARY NEW_OUTPUT_DIRECTORY\n' "$0" >&2
  exit 2
fi
binary=$1
out=$2
expected=2ce729fac370d48c10e4aa1a89bde207d5a1a404e581d037d0074503cecb98cd
actual=$(sha256sum "$binary" | cut -d' ' -f1)
if [[ "$actual" != "$expected" ]]; then
  printf 'binary hash mismatch: %s\n' "$actual" >&2
  exit 2
fi
mkdir -p "$out/cases"
printf 'source_sha\t94916a82a2058f0d53b9aa6995bdb98299abc1ba\n' > "$out/manifest.tsv"
printf 'experiment_sha\t%s\n' "$(git rev-parse HEAD)" >> "$out/manifest.tsv"
printf 'binary_sha256\t%s\n' "$actual" >> "$out/manifest.tsv"
allowed=$(awk '/Cpus_allowed_list/ { print $2 }' /proc/self/status)
cpu=${allowed%%[-,]*}
printf 'cpu\t%s\n' "$cpu" >> "$out/manifest.tsv"
printf 't\texit_code\twall_ns\n' > "$out/flow.tsv"
export RAYON_NUM_THREADS=1

for t in 3 4; do
  id="p12289-t${t}-m4-pairlift-uuqq-cancel"
  code=0
  start_ns=$(date +%s%N)
  timeout -s TERM -k 2s 60s taskset -c "$cpu" prlimit --as=4294967296 -- \
    "$binary" 12289 "$t" 4 pairlift uuqq cancel 0 64000000 \
    > "$out/cases/$id.json" 2> "$out/cases/$id.stderr" || code=$?
  end_ns=$(date +%s%N)
  printf '%s\t%s\t%s\n' "$t" "$code" "$((end_ns - start_ns))" >> "$out/flow.tsv"
done
(
  cd "$out"
  find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS
)
