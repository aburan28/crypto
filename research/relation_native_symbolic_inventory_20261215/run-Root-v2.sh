#!/bin/sh
set -eu
study=research/relation_native_symbolic_inventory_20261215
old=/workspace/crypto-native-frontier
target=/dev/shm/relation-native-symbolic-inventory-Root-20261215-v2
mkdir "$study/root-admission-v2"
sha256sum -c "$study/SOURCE_ROOT_V2.sha256" > "$study/root-admission-v2/new-context-guards.txt"
sha256sum -c "$study/ROOT_SOURCE_SNAPSHOT_V2.sha256" > "$study/root-admission-v2/source-before.txt"
sha256sum -c "$study/ROOT_DEPENDENCY_GUARDS_V2.sha256" > "$study/root-admission-v2/dependencies-before.txt"
(cd "$old" && sha256sum -c research/relation_native_frontier_20261209/qualification-20261215/full-codegen/ADVICE_GUARDS.sha256) > "$study/root-admission-v2/advice-tool-guards.txt"
test -z "$(ls -A "$target/root-output")"
test "$(df -B1 --output=avail /workspace | tail -1)" -ge 1073741824
test "$(df -B1 --output=avail /dev/shm | tail -1)" -ge 1073741824
set +e
taskset -c 0 timeout --signal=TERM --kill-after=10 120 \
 prlimit --as=2147483648 --fsize=8388608 -- \
 /workspace/relation-native-fixed-cache-advice-20261209 \
 "$study/root-admission-v2/ADVICE_RESULT.json" \
 /workspace/relation-heap-root-build-20261209 \
 /workspace/relation-lazy-root-build-20261209 \
 /workspace/relation-p53-root-build-20261209 \
 /workspace/relation-native-fixed-root-build-20261209 \
 /workspace/relation-native-fixed-cold-root-build-20261209 \
 /workspace/relation-native-fixed-root512-build-20261209 \
 /workspace/relation-native-frontier-root-build-20261209 \
 /workspace/relation-native-frontier-check-build-20261209 \
 > "$study/root-admission-v2/advice.stdout" 2> "$study/root-admission-v2/advice.stderr"
advice_exit=$?
set -e
printf '%s\n' "$advice_exit" > "$study/root-admission-v2/advice.exit"
test "$advice_exit" -eq 0
jq -e '.predeclared_initial_condition_met == true and .advice_errors == 0 and .reduction_bytes >= 1073741824 and .after_memory_bytes <= 3221225472' \
 "$study/root-admission-v2/ADVICE_RESULT.json" > "$study/root-admission-v2/admission-jq.txt"
sha256sum -c "$study/SOURCE_ROOT_V2.sha256" > "$study/root-admission-v2/new-context-postadvice-guards.txt"
sha256sum -c "$study/ROOT_SOURCE_SNAPSHOT_V2.sha256" > "$study/root-admission-v2/source-postadvice.txt"
sha256sum -c "$study/ROOT_DEPENDENCY_GUARDS_V2.sha256" > "$study/root-admission-v2/dependencies-postadvice.txt"
test "$(cat /sys/fs/cgroup/memory.current)" -le 3221225472
export CARGO_MANIFEST_DIR="$target/source"
export CARGO_PKG_VERSION=0.1.0
export CRYPTO_BUILD_GIT_COMMIT=abde73acb606dab2fc27e70a1c0bc50a6e2e6381
export CRYPTO_BUILD_GIT_DIRTY=true
export CARGO_BUILD_JOBS=1 RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
taskset -c 0 "$target/helper-output/build-monitor" "$target" "$study/root-build-v2" "$study/ROOT_COMMAND_V2.nul"
sha256sum -c "$study/ROOT_SOURCE_SNAPSHOT_V2.sha256" > "$study/root-build-v2/source-after.txt"
sha256sum -c "$study/ROOT_DEPENDENCY_GUARDS_V2.sha256" > "$study/root-build-v2/dependencies-after.txt"
sha256sum -c "$study/SOURCE_ROOT_V2.sha256" > "$study/root-build-v2/context-after.txt"
