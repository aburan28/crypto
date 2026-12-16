#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
s=research/relation_native_frontier_20261209/qualification-20261215
test "$(cat "$s/raw/caller-qualification.exit")" = 0
test ! -e "$s/ENTRY_REFUSALS.json"
test ! -e /workspace/relation-frontier-entry-refusals-20261215
sha256sum -c "$s/ENTRY_SOURCE.sha256" > "$s/raw/entry-source-pre.stdout"
sha256sum -c "$s/CALLER_WORKERS.sha256" > "$s/raw/entry-workers-pre.stdout"
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
set +e
taskset -c 0 timeout 120 prlimit --as=2147483648 --fsize=134217728 -- /home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc --edition=2021 -C opt-level=0 -C codegen-units=16 "$s/entry_refusals.rs" -o /workspace/relation-frontier-entry-refusals-20261215 > "$s/raw/entry-build.stdout" 2> "$s/raw/entry-build.stderr"
status=$?
set -e
printf '%s\n' "$status" > "$s/raw/entry-build.exit"
test "$status" -eq 0
chmod 0555 /workspace/relation-frontier-entry-refusals-20261215
sha256sum /workspace/relation-frontier-entry-refusals-20261215 > "$s/ENTRY_IMAGE.sha256"
set +e
taskset -c 0 timeout 120 prlimit --as=2147483648 --fsize=134217728 -- /workspace/relation-frontier-entry-refusals-20261215 /workspace/relation-frontier-call-workers-20261215 "$s/ENTRY_REFUSALS.json" > "$s/raw/entry-run.stdout" 2> "$s/raw/entry-run.stderr"
status=$?
set -e
printf '%s\n' "$status" > "$s/raw/entry-run.exit"
sha256sum -c "$s/ENTRY_IMAGE.sha256" > "$s/raw/entry-image-post.stdout"
sha256sum -c "$s/ENTRY_SOURCE.sha256" > "$s/raw/entry-source-post.stdout"
sha256sum -c "$s/CALLER_WORKERS.sha256" > "$s/raw/entry-workers-post.stdout"
test "$status" -eq 0
