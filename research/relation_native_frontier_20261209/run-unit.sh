#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_native_frontier_20261209
test ! -e "$s/raw/unit-off.exit"
sha256sum -c "$s/UNIT_SOURCE.sha256" > "$s/raw/unit-pre-source.stdout"
export RUSTC=/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc
export CARGO_PROFILE_RELEASE_OPT_LEVEL=0 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_PROFILE_RELEASE_INCREMENTAL=false
export CARGO_BUILD_JOBS=1 RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for context in off on; do
  export CARGO_TARGET_DIR=/workspace/relation-native-frontier-unit-$context-20261209
  if test "$context" = off; then
    features=count-field-ops,p53-fold
  else
    features=count-field-ops,p53-fold,native-ordered-frontier
  fi
  set +e
  taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo test --release --locked --offline --manifest-path crates/certified-relations/Cargo.toml --features "$features" --lib -j1 -- --test-threads=1 --nocapture > "$s/raw/unit-$context.stdout" 2> "$s/raw/unit-$context.stderr"
  native_fixed_exit=$?
  set -e
  printf '%s\n' "$native_fixed_exit" > "$s/raw/unit-$context.exit"
  test "$native_fixed_exit" -eq 0
done
sha256sum -c "$s/UNIT_SOURCE.sha256" > "$s/raw/unit-post-source.stdout"
