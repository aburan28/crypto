#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_p53_production_20261209
test ! -e "$s/raw/producer-off-unit.exit"
sha256sum -c "$s/PRODUCER_SOURCE.sha256" > "$s/raw/producer-pre-source.stdout"
sha256sum -c "$s/PRODUCER_INPUTS.sha256" > "$s/raw/producer-pre-inputs.stdout"
export RUSTC=/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc
export CARGO_PROFILE_RELEASE_OPT_LEVEL=0 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_PROFILE_RELEASE_INCREMENTAL=false
export CARGO_BUILD_JOBS=1 RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for context in off on; do
  export CARGO_TARGET_DIR=/workspace/relation-p53-probe-$context-20261209
  if test "$context" = on; then
    unit_features=count-field-ops,p53-fold
  else
    unit_features=count-field-ops
  fi
  for action in unit build replay; do
    set +e
    if test "$action" = unit; then
      taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo test --release --locked --offline --manifest-path crates/certified-relations/Cargo.toml --features "$unit_features" --lib -j1 -- --test-threads=1 --nocapture > "$s/raw/producer-$context-unit.stdout" 2> "$s/raw/producer-$context-unit.stderr"
    elif test "$action" = build; then
      if test "$context" = on; then
        taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo build --release --locked --offline --manifest-path "$s/Cargo.toml" --features production-p53 -j1 > "$s/raw/producer-$context-build.stdout" 2> "$s/raw/producer-$context-build.stderr"
      else
        taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo build --release --locked --offline --manifest-path "$s/Cargo.toml" -j1 > "$s/raw/producer-$context-build.stdout" 2> "$s/raw/producer-$context-build.stderr"
      fi
    else
      sha256sum "$CARGO_TARGET_DIR/release/relation-p53-production-probe" > "$s/PRODUCER_EXECUTABLE_$context.sha256"
      taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- "$CARGO_TARGET_DIR/release/relation-p53-production-probe" "$s" "$s/PRODUCER_$context.json" > "$s/raw/producer-$context-replay.stdout" 2> "$s/raw/producer-$context-replay.stderr"
    fi
    relation_p53_exit=$?
    set -e
    printf '%s\n' "$relation_p53_exit" > "$s/raw/producer-$context-$action.exit"
    test "$relation_p53_exit" -eq 0
  done
  sha256sum -c "$s/PRODUCER_EXECUTABLE_$context.sha256" > "$s/raw/producer-$context-post-worker.stdout"
done
sha256sum -c "$s/PRODUCER_SOURCE.sha256" > "$s/raw/producer-post-source.stdout"
sha256sum -c "$s/PRODUCER_INPUTS.sha256" > "$s/raw/producer-post-inputs.stdout"
