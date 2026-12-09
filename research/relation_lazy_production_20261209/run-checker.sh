#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_lazy_production_20261209
test ! -e "$s/raw/checker-unit.exit"
sha256sum -c "$s/CHECKER_SOURCE.sha256" > "$s/raw/checker-pre-source.stdout"
sha256sum -c "$s/CHECKER_INPUTS.sha256" > "$s/raw/checker-pre-inputs.stdout"
export CARGO_TARGET_DIR=/workspace/relation-lazy-production-checker-build-20261209
export RUSTC=/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc
export CARGO_PROFILE_RELEASE_OPT_LEVEL=0 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_PROFILE_RELEASE_INCREMENTAL=false
export CARGO_BUILD_JOBS=1 RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for action in unit build; do
  set +e
  if test "$action" = unit; then
    taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo test --release --locked --offline --manifest-path crates/relation-replay-checker/Cargo.toml --lib -j1 -- --test-threads=1 > "$s/raw/checker-unit.stdout" 2> "$s/raw/checker-unit.stderr"
  else
    taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.cargo/bin/cargo build --release --locked --offline --manifest-path "$s/Cargo.toml" -j1 > "$s/raw/checker-build.stdout" 2> "$s/raw/checker-build.stderr"
  fi
  relation_lazy_code=$?
  set -e
  printf '%s\n' "$relation_lazy_code" > "$s/raw/checker-$action.exit"
  test "$relation_lazy_code" -eq 0
done
sha256sum "$CARGO_TARGET_DIR/release/relation-lazy-production-checker-probe" > "$s/CHECKER_WORKER.sha256"
set +e
taskset -c 0 timeout --signal=TERM --kill-after=10 600 prlimit --as=2147483648 --fsize=134217728 -- "$CARGO_TARGET_DIR/release/relation-lazy-production-checker-probe" "$s" "$s/CHECKER_OUTCOME.json" > "$s/raw/checker-run.stdout" 2> "$s/raw/checker-run.stderr"
relation_lazy_code=$?
set -e
printf '%s\n' "$relation_lazy_code" > "$s/raw/checker-run.exit"
sha256sum -c "$s/CHECKER_SOURCE.sha256" > "$s/raw/checker-post-source.stdout"
sha256sum -c "$s/CHECKER_INPUTS.sha256" > "$s/raw/checker-post-inputs.stdout"
sha256sum -c "$s/CHECKER_WORKER.sha256" > "$s/raw/checker-post-worker.stdout"
test "$relation_lazy_code" -eq 0
