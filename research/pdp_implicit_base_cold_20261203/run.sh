#!/usr/bin/env bash
# Frozen panels S, P1-P4 from PROTOCOL.md. One fresh process per arm, cell and target.
set -euo pipefail
if [[ $# != 2 ]]; then
  printf 'usage: %s COLD_BINARY NEW_OUTPUT_DIRECTORY\n' "$0" >&2
  exit 2
fi
binary=$1
out=$2
if [[ ! -x "$binary" || -e "$out" ]]; then
  printf 'binary must be executable and the output directory must not exist\n' >&2
  exit 2
fi
mkdir -p "$out/cases"
{
  printf 'source_sha\t%s\n' "$(git rev-parse HEAD)"
  printf 'source_dirty\t%s\n' "$(git status --porcelain -- src research/pdp_implicit_base_cold_20261203 Cargo.toml | wc -l)"
  printf 'cold_binary_sha256\t%s\n' "$(sha256sum "$binary" | cut -d' ' -f1)"
  printf 'rustc\t%s\n' "$(rustc --version)"
  printf 'kernel\t%s\n' "$(uname -r)"
} > "$out/manifest.tsv"
allowed=$(awk '/Cpus_allowed_list/ { print $2 }' /proc/self/status)
cpu=${allowed%%[-,]*}
printf 'cpu\t%s\n' "$cpu" >> "$out/manifest.tsv"
printf 'case\texit_code\twall_ns\n' > "$out/flow.tsv"
export RAYON_NUM_THREADS=1

run_case() {
  local p=$1 t=$2 m=$3 mode=$4 arm=$5 kind=$6 k=$7
  local id="p${p}-t${t}-m${m}-${mode}-${kind}-k${k}-${arm}"
  local code=0 start_ns end_ns
  start_ns=$(date +%s%N)
  timeout -s TERM -k 2s 30s taskset -c "$cpu" prlimit --as=4294967296 -- \
    "$binary" "$p" "$t" "$m" "$mode" "$arm" "$kind" "$k" \
    > "$out/cases/$id.json" 2> "$out/cases/$id.stderr" || code=$?
  end_ns=$(date +%s%N)
  printf '%s\t%s\t%s\n' "$id" "$code" "$((end_ns - start_ns))" >> "$out/flow.tsv"
}

# S: cold set-up ladder (m = 4 balanced projective, no solve).
for spec in 769:8 12289:12 65537:16; do
  p=${spec%%:*}; tmax=${spec##*:}
  for t in $(seq 2 "$tmax"); do
    for arm in explicit implicit; do run_case "$p" "$t" 4 balanced "$arm" setup 0; done
  done
done
# P1/P2: m = 4 balanced projective parity.
for p in 769 12289; do
  for t in 2 3; do
    for arm in explicit implicit; do run_case "$p" "$t" 4 balanced "$arm" fixed 0; done
    for k in $(seq 1 32); do
      for arm in explicit implicit; do run_case "$p" "$t" 4 balanced "$arm" scalar "$k"; done
    done
  done
done
# P3: m = 2 chain parity.
for t in $(seq 2 8); do
  for k in $(seq 1 16); do
    for arm in explicit implicit; do run_case 12289 "$t" 2 chain "$arm" scalar "$k"; done
  done
done
# P4: m = 3 chain parity.
for t in 2 3 4; do
  for k in $(seq 1 16); do
    for arm in explicit implicit; do run_case 769 "$t" 3 chain "$arm" scalar "$k"; done
  done
done
(cd "$out" && find cases -type f -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS)
