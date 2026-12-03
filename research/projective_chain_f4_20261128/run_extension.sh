#!/usr/bin/env bash
# Adaptive, separately labeled follow-up from PROTOCOL_EXTENSION.md.
set -euo pipefail

if [[ $# != 4 ]]; then
  printf 'usage: %s COLD_BINARY RANK_BINARY ORIGINAL_OUTPUT NEW_OUTPUT_DIRECTORY\n' "$0" >&2
  exit 2
fi
binary=$1
rank_binary=$2
original=$3
out=$4
if [[ ! -x "$binary" || ! -x "$rank_binary" || ! -f "$original/SHA256SUMS" || -e "$out" ]]; then
  printf 'binaries and original checksums must exist; new output must not\n' >&2
  exit 2
fi
mkdir -p "$out/cases"
printf 'source_sha\t%s\n' "$(git rev-parse HEAD)" > "$out/manifest.tsv"
printf 'cold_binary_sha256\t%s\n' "$(sha256sum "$binary" | cut -d' ' -f1)" >> "$out/manifest.tsv"
printf 'rank_binary_sha256\t%s\n' "$(sha256sum "$rank_binary" | cut -d' ' -f1)" >> "$out/manifest.tsv"
printf 'original_sha256s_sha256\t%s\n' "$(sha256sum "$original/SHA256SUMS" | cut -d' ' -f1)" >> "$out/manifest.tsv"
printf 'case\texit_code\n' > "$out/flow.tsv"
export RAYON_NUM_THREADS=1
allowed=$(awk '/Cpus_allowed_list/ { print $2 }' /proc/self/status)
cpu=${allowed%%[-,]*}
printf 'cpu\t%s\n' "$cpu" >> "$out/manifest.tsv"

run_case() {
  local p=$1 t=$2 m=$3 mode=$4 kind=$5 k=$6 degree=$7
  local id="p${p}-t${t}-m${m}-${mode}-${kind}-${k}"
  local code=0
  local start_ns end_ns
  local argv=("$p" "$t" "$m" "$mode" "$kind" "$k")
  if [[ "$degree" != default ]]; then
    id="${id}-d${degree}"
    argv+=("$degree")
  fi
  start_ns=$(date +%s%N)
  timeout -s TERM -k 2s 30s \
    taskset -c "$cpu" prlimit --as=4294967296 -- \
    "$binary" "${argv[@]}" \
    > "$out/cases/$id.json" 2> "$out/cases/$id.stderr" || code=$?
  end_ns=$(date +%s%N)
  printf 'wall_ns=%s\npeak_rss_kib=%s\n' "$((end_ns - start_ns))" \
    'see JSON; unavailable on forced termination' > "$out/cases/$id.resource"
  printf '%s\t%s\n' "$id" "$code" >> "$out/flow.tsv"
}

for t in 2 3; do
  for degree in 6 8 10 12; do
    for kind in cancel scalar; do
      for mode in projective chain; do
        run_case 769 "$t" 4 "$mode" "$kind" 0 "$degree"
      done
    done
  done
done
for k in $(seq 33 64); do
  run_case 769 3 4 projective rank "$k" default
done
rank_code=0
"$rank_binary" "$original" "$out" > "$out/rank.json" 2> "$out/rank.stderr" || rank_code=$?
printf 'rank_exit_code\t%s\n' "$rank_code" >> "$out/manifest.tsv"
sha256sum "$out"/cases/* "$out/flow.tsv" "$out/manifest.tsv" \
  "$out/rank.json" "$out/rank.stderr" \
  | sed "s#  $out/#  #" > "$out/SHA256SUMS"
