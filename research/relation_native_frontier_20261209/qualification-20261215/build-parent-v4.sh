#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
s=research/relation_native_frontier_20261209/qualification-20261215
test ! -e "$s/raw/parent-build-v4.exit"
export CARGO_TARGET_DIR=/workspace/relation-frontier-call-parent-build-v4-20261215
export RUSTC=/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc
export CARGO_PROFILE_RELEASE_OPT_LEVEL=0 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_PROFILE_RELEASE_INCREMENTAL=false
export CARGO_BUILD_JOBS=1 RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for action in build unit; do
  set +e
  if test "$action" = build; then
    taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo build --release --locked --offline --manifest-path "$s/callers-v3/Cargo.toml" -j1 > "$s/raw/parent-build-v4.stdout" 2> "$s/raw/parent-build-v4.stderr"
  else
    taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo test --release --locked --offline --manifest-path "$s/callers-v3/Cargo.toml" -j1 -- --test-threads=1 > "$s/raw/parent-unit-v4.stdout" 2> "$s/raw/parent-unit-v4.stderr"
  fi
  relation_lazy_parent_exit=$?
  set -e
  printf '%s\n' "$relation_lazy_parent_exit" > "$s/raw/parent-$action-v4.exit"
  test "$relation_lazy_parent_exit" -eq 0
done
