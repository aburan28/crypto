#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
s=research/relation_native_frontier_20261209/qualification-20261215
test ! -e "$s/raw/caller-qualification.exit"
sha256sum -c "$s/CALLER_SOURCE.sha256" > "$s/raw/call-pre-source.stdout"
sha256sum -c "$s/CALLER_WORKERS.sha256" > "$s/raw/call-pre-workers.stdout"
sha256sum -c "$s/PRECALL_INPUTS.sha256" > "$s/raw/call-pre-inputs.stdout"
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
workers=/workspace/relation-frontier-call-workers-20261215
set +e
taskset -c 0 timeout --signal=TERM --kill-after=10 1200 prlimit --as=2147483648 --fsize=134217728 -- "$workers/parent" "$workers/tree" "$workers/heap" "$workers/lazy" research/relation_root_runtime_20261127/reference-inputs "$s/CALLER_PINS.json" /workspace/relation-frontier-call-qualification-20261215 > "$s/raw/caller-qualification.stdout" 2> "$s/raw/caller-qualification.stderr"
relation_lazy_call_exit=$?
set -e
printf '%s\n' "$relation_lazy_call_exit" > "$s/raw/caller-qualification.exit"
sha256sum -c "$s/CALLER_SOURCE.sha256" > "$s/raw/call-post-source.stdout"
sha256sum -c "$s/CALLER_WORKERS.sha256" > "$s/raw/call-post-workers.stdout"
sha256sum -c "$s/PRECALL_INPUTS.sha256" > "$s/raw/call-post-inputs.stdout"
test "$relation_lazy_call_exit" -eq 0
