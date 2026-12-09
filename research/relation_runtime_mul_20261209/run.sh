#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_runtime_mul_20261209
test ! -e "$s/raw/unit.exit"
sha256sum -c "$s/SOURCE.sha256" > "$s/raw/pre-source.stdout"
sha256sum -c "$s/INPUTS.sha256" > "$s/raw/pre-inputs.stdout"
export CARGO_TARGET_DIR=/workspace/relation-runtime-mul-build-20261209
export RUSTC=/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc
export CARGO_PROFILE_RELEASE_OPT_LEVEL=0 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_PROFILE_RELEASE_INCREMENTAL=false
export CARGO_BUILD_JOBS=1 RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for action in unit build replay; do
  set +e
  if test "$action" = unit; then
    taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo test --release --locked --offline --manifest-path "$s/candidate/Cargo.toml" --features count-field-ops --lib -j1 -- --test-threads=1 --nocapture > "$s/raw/unit.stdout" 2> "$s/raw/unit.stderr"
  elif test "$action" = build; then
    taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo build --release --locked --offline --manifest-path "$s/Cargo.toml" -j1 > "$s/raw/build.stdout" 2> "$s/raw/build.stderr"
  else
    sha256sum "$CARGO_TARGET_DIR/release/relation-runtime-mul-probe" > "$s/EXECUTABLE.sha256"
    taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- "$CARGO_TARGET_DIR/release/relation-runtime-mul-probe" "$s" "$s/OUTCOME.json" > "$s/raw/replay.stdout" 2> "$s/raw/replay.stderr"
  fi
  relation_runtime_exit=$?
  set -e
  printf '%s\n' "$relation_runtime_exit" > "$s/raw/$action.exit"
  test "$relation_runtime_exit" -eq 0
done
sha256sum -c "$s/SOURCE.sha256" > "$s/raw/post-source.stdout"
sha256sum -c "$s/INPUTS.sha256" > "$s/raw/post-inputs.stdout"
sha256sum -c "$s/EXECUTABLE.sha256" > "$s/raw/post-worker.stdout"
