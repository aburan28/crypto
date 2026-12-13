#!/bin/bash
# Unoptimized full non-test production-library correctness build; no timing study.
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_heap_production_20261209
test ! -e "$s/raw/build.exit"
test ! -e "$s/raw/build.stdout"
sha256sum -c "$s/BUILD_SOURCE.sha256" > "$s/raw/build-preflight.stdout"
export CARGO_TARGET_DIR=/workspace/relation-heap-root-build-20261209
export RUSTC=/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc
export CARGO_PROFILE_RELEASE_OPT_LEVEL=0 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_PROFILE_RELEASE_INCREMENTAL=false
export CARGO_BUILD_JOBS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RUST_TEST_THREADS=1
mkdir -p "$CARGO_TARGET_DIR"
relation_disk_initial_bytes=$(du -sb "$CARGO_TARGET_DIR" | cut -f1)
printf 'target_bytes\tcgroup_memory_bytes\tpersistent_free_bytes\n' > "$s/raw/build.resource.tsv"
setsid taskset -c 0 timeout --signal=TERM --kill-after=10 900 prlimit --as=12884901888 --fsize=1073741824 -- /home/agent/.cargo/bin/cargo --config "$s/root256.toml" test --release --locked --offline --manifest-path "$s/harness/Cargo.toml" --tests --no-run -j1 > "$s/raw/build.stdout" 2> "$s/raw/build.stderr" &
relation_disk_pid=$!
printf '%s\n' "$relation_disk_pid" > "$s/raw/build.pid"
while kill -0 "$relation_disk_pid" 2>/dev/null; do
  taskset -c 0 python3 "$s/capture-compiler.py"
  relation_disk_bytes=$(du -sb "$CARGO_TARGET_DIR" | cut -f1)
  relation_disk_memory=$(cat /sys/fs/cgroup/memory.current)
  relation_disk_free=$(df -B1 --output=avail /workspace | tail -1 | tr -d ' ')
  printf '%s\t%s\t%s\n' "$relation_disk_bytes" "$relation_disk_memory" "$relation_disk_free" >> "$s/raw/build.resource.tsv"
  if test "$(( relation_disk_bytes - relation_disk_initial_bytes ))" -gt 6442450944 || test "$relation_disk_memory" -gt 15032385536 || test "$relation_disk_free" -lt 1073741824; then
    printf '{"refused":true,"target_bytes":%s,"cgroup_memory_bytes":%s,"persistent_free_bytes":%s}\n' "$relation_disk_bytes" "$relation_disk_memory" "$relation_disk_free" > "$s/raw/build.refusal.json"
    kill -TERM -- "-$relation_disk_pid" 2>/dev/null || true
    sleep 1
    kill -KILL -- "-$relation_disk_pid" 2>/dev/null || true
    break
  fi
  sleep 2
done
set +e
wait "$relation_disk_pid"
relation_disk_exit=$?
set -e
printf '%s\n' "$relation_disk_exit" > "$s/raw/build.exit"
sha256sum -c "$s/BUILD_SOURCE.sha256" > "$s/raw/build-postflight.stdout"
test "$relation_disk_exit" -eq 0
