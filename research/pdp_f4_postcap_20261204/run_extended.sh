#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 2 || ! -x "$1" || -e "$2" ]]; then
  printf 'usage: %s PINNED_BINARY NEW_OUTPUT_DIRECTORY\n' "$0" >&2
  exit 2
fi
binary=$1
out=$2
expected=d9bd23d6ddf6305423a6eff5929e45b8bbfea2f5b05bff193b6aae4b1a1bf3e7
actual=$(sha256sum "$binary" | cut -d' ' -f1)
if [[ "$actual" != "$expected" ]]; then
  printf 'binary hash mismatch: %s\n' "$actual" >&2
  exit 2
fi
mkdir -p "$out"
printf 'source_sha\tec8ea000fa9c253acf424ec19271637ac2958cc5\n' > "$out/manifest.tsv"
printf 'experiment_sha\t%s\n' "$(git rev-parse HEAD)" >> "$out/manifest.tsv"
printf 'binary_sha256\t%s\n' "$actual" >> "$out/manifest.tsv"
allowed=$(awk '/Cpus_allowed_list/ { print $2 }' /proc/self/status)
cpu=${allowed%%[-,]*}
printf 'cpu\t%s\n' "$cpu" >> "$out/manifest.tsv"
export RAYON_NUM_THREADS=1
code=0
start_ns=$(date +%s%N)
/usr/bin/time -v -o "$out/resource.txt" \
  timeout -s TERM -k 2s 180s taskset -c "$cpu" prlimit --as=4294967296 -- \
  "$binary" 12289 4 4 pairlift uuqq cancel 0 64000000 \
  > "$out/case.json" 2> "$out/case.stderr" || code=$?
end_ns=$(date +%s%N)
printf 'exit_code\t%s\nwall_ns\t%s\n' "$code" "$((end_ns - start_ns))" > "$out/flow.tsv"
(
  cd "$out"
  find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS
)
