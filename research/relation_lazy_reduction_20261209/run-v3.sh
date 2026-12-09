#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_lazy_reduction_20261209
test ! -e "$s/raw/v3-unit.exit"
sha256sum -c "$s/SOURCE_V3.sha256" > "$s/raw/v3-pre-source.stdout"
sha256sum -c "$s/INPUTS.sha256" > "$s/raw/v3-pre-input.stdout"
export CARGO_TARGET_DIR=/workspace/relation-lazy-checker-build-20261209
export RUSTC=/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc
export CARGO_PROFILE_RELEASE_OPT_LEVEL=0 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_PROFILE_RELEASE_INCREMENTAL=false
export CARGO_BUILD_JOBS=1 RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for action in unit build; do
  set +e
  if test "$action" = unit; then
    taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo test --release --locked --offline --manifest-path "$s/candidate-v2/Cargo.toml" --lib -j1 -- --test-threads=1 > "$s/raw/v3-unit.stdout" 2> "$s/raw/v3-unit.stderr"
  else
    taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo build --release --locked --offline --manifest-path "$s/v2/Cargo.toml" -j1 > "$s/raw/v3-build.stdout" 2> "$s/raw/v3-build.stderr"
  fi
  relation_lazy_code=$?
  set -e
  printf '%s\n' "$relation_lazy_code" > "$s/raw/v3-$action.exit"
  test "$relation_lazy_code" -eq 0
done
sha256sum "$CARGO_TARGET_DIR/release/relation-lazy-reduction-probe" > "$s/EXECUTABLE.sha256"
set +e
taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- "$CARGO_TARGET_DIR/release/relation-lazy-reduction-probe" "$s" "$s/OUTCOME.json" > "$s/raw/v3-replay.stdout" 2> "$s/raw/v3-replay.stderr"
relation_lazy_code=$?
set -e
printf '%s\n' "$relation_lazy_code" > "$s/raw/v3-replay.exit"
sha256sum -c "$s/SOURCE_V3.sha256" > "$s/raw/v3-post-source.stdout"
sha256sum -c "$s/INPUTS.sha256" > "$s/raw/v3-post-input.stdout"
test "$relation_lazy_code" -eq 0
