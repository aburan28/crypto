#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -lt 4 ]; then
  echo 'usage: reproduce.sh HELPER_RLIB NATIVE_LIB_DIR NEW_ABSOLUTE_OUTPUT_DIR DEPENDENCY_BUILD_DIR...' >&2
  exit 2
fi
task_helper=$1
task_native=$2
task_out=$3
shift 3
[ -f "$task_helper" ] && [ -d "$task_native" ]
case "$task_out" in /*) ;; *) echo 'output directory must be absolute' >&2; exit 2;; esac
for task_dir in "$@"; do [ -d "$task_dir" ]; done
mkdir "$task_out"
sha256sum -c research/summation_split_scaling_20261208/source-scaled.sha256 > "$task_out/source-hash-check.txt"
printf '%s  %s\n' ad35fa4cc0a5e1bd31bf2a3759ef57cf3261c4bdbcb1a5c049b50d52c634f22a "$task_helper" | sha256sum -c - > "$task_out/helper-hash-check.txt"
mapfile -t task_dirs < <(rg --files --no-ignore "$@" | rg '\.(rlib|so|a)$' | xargs -r -n1 dirname | sort -u)
task_search=()
for task_dir in "${task_dirs[@]}"; do task_search+=("-Ldependency=$task_dir" "-Lnative=$task_dir"); done
task_flags=(--edition=2021 -C opt-level=2 -C overflow-checks=yes --extern "crypto_lib=$task_helper" "-Lnative=$task_native" "${task_search[@]}")
rustc --version --verbose > "$task_out/rust-version.txt"
rustc "${task_flags[@]}" --test research/summation_split_scaling_20261208/unit.rs -o "$task_out/unit"
rustc "${task_flags[@]}" examples/split_domain_scaling_check.rs -o "$task_out/replay"
rustc "${task_flags[@]}" -A dead_code research/summation_split_scaling_20261208/algebraic.rs -o "$task_out/algebraic"
rustc --edition=2021 -C opt-level=2 research/summation_split_scaling_20261208/instrument.rs -o "$task_out/instrument"
"$task_out/instrument" "$task_out/instrumented"
SPLIT_COUNT_DIR="$task_out/instrumented" rustc "${task_flags[@]}" research/summation_split_scaling_20261208/count.rs -o "$task_out/count"
sha256sum "$task_out/unit" "$task_out/replay" "$task_out/algebraic" "$task_out/count" > "$task_out/binaries.sha256"
(ulimit -v 524288; RAYON_NUM_THREADS=1 nice -n 19 timeout 120s "$task_out/unit" --test-threads=1) > "$task_out/unit.out" 2> "$task_out/unit.log"
rg -q 'test result: ok\. 7 passed' "$task_out/unit.out"
(ulimit -v 524288; RAYON_NUM_THREADS=1 nice -n 19 timeout 120s "$task_out/replay") > "$task_out/replay.csv" 2> "$task_out/replay.log"
cmp research/summation_split_scaling_20261208/results/replay.csv "$task_out/replay.csv"
(ulimit -v 524288; RAYON_NUM_THREADS=1 nice -n 19 timeout 120s "$task_out/algebraic") > "$task_out/algebraic.csv" 2> "$task_out/algebraic.log"
cmp research/summation_split_scaling_20261208/results/algebraic.csv "$task_out/algebraic.csv"
set +e
(ulimit -v 524288; RAYON_NUM_THREADS=1 SUMMATION_SCALE_MUTATE=1 nice -n 19 timeout 120s "$task_out/algebraic") > "$task_out/mutation.out" 2> "$task_out/mutation.log"
task_status=$?
set -e
printf '%s\n' "$task_status" > "$task_out/mutation.status"
[ "$task_status" -eq 101 ]
rg -q 'Buchberger criterion' "$task_out/mutation.log"
(ulimit -v 524288; RAYON_NUM_THREADS=1 nice -n 19 timeout 120s "$task_out/count") > "$task_out/count.csv" 2> "$task_out/count.log"
cmp research/summation_split_scaling_20261208/results/count.csv "$task_out/count.csv"
printf 'Rust unit, differential, algebraic, mutation and operation-count checks passed\n'
