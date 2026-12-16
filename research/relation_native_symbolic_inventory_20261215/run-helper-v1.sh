#!/bin/sh
# Full std-only helper crate only; no Root or application-call qualification.
set -eu
study=research/relation_native_symbolic_inventory_20261215
target=/dev/shm/relation-native-symbolic-inventory-helper-20261215-v1
rustc=/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc
mkdir "$study/unit-v1"
sha256sum -c "$study/SOURCE_UNIT_V1.sha256" > "$study/unit-v1/source-before.txt"
df -B1 --output=target,avail /workspace /dev/shm > "$study/unit-v1/free-before.txt"
cat /sys/fs/cgroup/memory.current > "$study/unit-v1/memory-before.txt"
test "$(df -B1 --output=avail /workspace | tail -1)" -ge 1073741824
test "$(df -B1 --output=avail /dev/shm | tail -1)" -ge 1073741824
test "$(cat /sys/fs/cgroup/memory.current)" -lt 3221225472
mkdir "$target"
"$rustc" -vV > "$study/unit-v1/rustc-version.txt"
set +e
taskset -c 0 timeout --signal=TERM --kill-after=10 600 \
  prlimit --as=2147483648 --fsize=134217728 -- \
  "$rustc" --test --edition=2021 --crate-name relation_native_symbolic_inventory \
  -C opt-level=0 -C codegen-units=16 -C lto=off -C embed-bitcode=no \
  -C metadata=native_symbolic_inventory_unit_v1 \
  crates/relation-native-symbolic-inventory/src/lib.rs -o "$target/observer-tests" \
  > "$study/unit-v1/build.stdout" 2> "$study/unit-v1/build.stderr"
build_exit=$?
set -e
printf '%s\n' "$build_exit" > "$study/unit-v1/build.exit"
test "$build_exit" -eq 0
set +e
taskset -c 0 timeout --signal=TERM --kill-after=10 600 \
  prlimit --as=2147483648 --fsize=134217728 -- \
  "$target/observer-tests" --test-threads=1 \
  > "$study/unit-v1/tests.stdout" 2> "$study/unit-v1/tests.stderr"
test_exit=$?
set -e
printf '%s\n' "$test_exit" > "$study/unit-v1/tests.exit"
sha256sum -c "$study/SOURCE_UNIT_V1.sha256" > "$study/unit-v1/source-after.txt"
df -B1 --output=target,avail /workspace /dev/shm > "$study/unit-v1/free-after.txt"
cat /sys/fs/cgroup/memory.current > "$study/unit-v1/memory-after.txt"
test "$test_exit" -eq 0
test "$(df -B1 --output=avail /workspace | tail -1)" -ge 1073741824
