#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 1 || -e "$1" ]]; then
  printf 'usage: %s NEW_OUTPUT_DIRECTORY\n' "$0" >&2
  exit 2
fi
out=$1
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out"
printf 'source_sha\t%s\n' "$(git rev-parse HEAD)" > "$out/manifest.tsv"
printf 'producer_sha256\t%s\n' "$(sha256sum "$here/produce.py" | cut -d' ' -f1)" >> "$out/manifest.tsv"
printf 'verifier_sha256\t%s\n' "$(sha256sum "$here/verify.py" | cut -d' ' -f1)" >> "$out/manifest.tsv"
printf 'python_version\t%s\n' "$(python3 --version)" >> "$out/manifest.tsv"
allowed=$(awk '/Cpus_allowed_list/ { print $2 }' /proc/self/status)
cpu=${allowed%%[-,]*}
printf 'cpu\t%s\n' "$cpu" >> "$out/manifest.tsv"
code=0
start_ns=$(date +%s%N)
{
  time -p timeout -s TERM -k 2s 60s taskset -c "$cpu" prlimit --as=4294967296 -- \
    python3 "$here/produce.py" > "$out/result.json" 2> "$out/stderr.txt"
} 2> "$out/resource.txt" || code=$?
end_ns=$(date +%s%N)
printf 'exit_code\t%s\nwall_ns\t%s\n' "$code" "$((end_ns - start_ns))" > "$out/flow.tsv"
(
  cd "$out"
  find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS
)
