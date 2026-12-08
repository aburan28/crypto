#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ne 4 ]; then
  echo "usage: $0 HELPER_RLIB DEPENDENCY_BUILD_TREE NATIVE_LIB_DIR NEW_OUTPUT_DIR" >&2
  exit 2
fi
task_helper=$1
task_deps=$2
task_native=$3
task_out=$4
[ -f "$task_helper" ] && [ -d "$task_deps" ] && [ -d "$task_native" ]
case "$task_out" in /*) ;; *) echo 'output directory must be absolute' >&2; exit 2;; esac
mkdir "$task_out"
printf '%s  %s\n' 5dc4f8d72d30f69756283e54f41cde2189c83440f919f555b7baf796151bad3b examples/split_domain_helper_validation.rs | sha256sum -c - > "$task_out/source-hash-check.txt"
printf '%s  %s\n' ad35fa4cc0a5e1bd31bf2a3759ef57cf3261c4bdbcb1a5c049b50d52c634f22a "$task_helper" | sha256sum -c - > "$task_out/helper-hash-check.txt"
mapfile -t task_dirs < <(rg --files "$task_deps" | rg '\.(rlib|so|a)$' | xargs -r -n1 dirname | sort -u)
task_search=()
for task_dir in "${task_dirs[@]}"; do task_search+=("-Ldependency=$task_dir" "-Lnative=$task_dir"); done
rustc --version --verbose > "$task_out/rust-version.txt"
rustc --edition=2021 --crate-name split_domain_helper_validation -C opt-level=3 -C overflow-checks=yes examples/split_domain_helper_validation.rs --extern "crypto_lib=$task_helper" "-Lnative=$task_native" "${task_search[@]}" -o "$task_out/helper-validation"
sha256sum "$task_out/helper-validation" > "$task_out/binary.sha256"
nice -n 19 timeout 60s "$task_out/helper-validation" > "$task_out/check.out" 2> "$task_out/check.log"
printf '%s\n' 'primality_checks=100001 inverse_checks=90054 normalisation_checks=24576 fields=6 seed=c7298f3146da50b7' | cmp - "$task_out/check.out"
set +e
nice -n 19 timeout 60s "$task_out/helper-validation" --inject-normalisation-error > "$task_out/mutation.out" 2> "$task_out/mutation.log"
task_status=$?
set -e
printf '%s\n' "$task_status" > "$task_out/mutation.status"
[ "$task_status" -eq 101 ]
rg -q 'normalisation p=2' "$task_out/mutation.log"
printf 'helper check and mutation control passed\n'
