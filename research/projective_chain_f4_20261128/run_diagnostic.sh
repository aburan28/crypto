#!/usr/bin/env bash
# Frozen five-case trace from PROTOCOL_DIAGNOSTIC.md.
set -euo pipefail

if [[ ! $# =~ ^[23]$ || ! -x $1 || -e $2 || ( $# == 3 && $3 != stopped-step ) ]]; then
  printf 'usage: %s COLD_BINARY NEW_OUTPUT_DIRECTORY [stopped-step]\n' "$0" >&2
  exit 2
fi
binary=$1
out=$2
mkdir -p "$out/cases"
printf 'source_sha\t%s\n' "$(git rev-parse HEAD)" > "$out/manifest.tsv"
printf 'cold_binary_sha256\t%s\n' "$(sha256sum "$binary" | cut -d' ' -f1)" >> "$out/manifest.tsv"
allowed=$(awk '/Cpus_allowed_list/ { print $2 }' /proc/self/status)
cpu=${allowed%%[-,]*}
printf 'cpu\t%s\n' "$cpu" >> "$out/manifest.tsv"
printf 'case\texit_code\n' > "$out/flow.tsv"
export RAYON_NUM_THREADS=1

run_case() {
  local t=$1 mode=$2 kind=$3 degree=$4
  local id="p769-t${t}-m4-${mode}-${kind}-d${degree}-trace"
  local code=0 start_ns end_ns
  start_ns=$(date +%s%N)
  timeout -s TERM -k 2s 30s \
    taskset -c "$cpu" prlimit --as=4294967296 -- \
    "$binary" 769 "$t" 4 "$mode" "$kind" 0 "$degree" trace \
    > "$out/cases/$id.json" 2> "$out/cases/$id.stderr" || code=$?
  end_ns=$(date +%s%N)
  printf 'wall_ns=%s\npeak_rss_kib=%s\n' "$((end_ns - start_ns))" \
    'see JSON; unavailable on forced termination' > "$out/cases/$id.resource"
  printf '%s\t%s\n' "$id" "$code" >> "$out/flow.tsv"
}

for kind in cancel scalar; do
  for mode in projective chain; do
    run_case 3 "$mode" "$kind" 12
  done
done
if [[ $# == 2 ]]; then
  run_case 2 projective cancel 8
fi
sha256sum "$out"/cases/* "$out/flow.tsv" "$out/manifest.tsv" \
  | sed "s#  $out/#  #" > "$out/SHA256SUMS"
