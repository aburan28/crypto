#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_heap_production_20261209
test ! -e "$s/CHECKER_OUTCOME.json"
sha256sum -c "$s/CHECKER_SOURCE.sha256" > "$s/raw/checker-pre-source.stdout"
sha256sum -c "$s/CHECKER_WORKER.sha256" > "$s/raw/checker-pre-worker.stdout"
sha256sum -c "$s/CHECKER_INPUTS.sha256" > "$s/raw/checker-pre-inputs.stdout"
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
set +e
taskset -c 0 timeout --signal=TERM --kill-after=10 1200 prlimit --as=2147483648 --fsize=134217728 -- /workspace/relation-heap-production-checker-20261209 research/relation_heap_replay_20261127 "$s/CHECKER_OUTCOME.json" > "$s/raw/checker-run.stdout" 2> "$s/raw/checker-run.stderr"
relation_heap_checker_exit=$?
set -e
printf '%s\n' "$relation_heap_checker_exit" > "$s/raw/checker-run.exit"
sha256sum -c "$s/CHECKER_SOURCE.sha256" > "$s/raw/checker-post-source.stdout"
sha256sum -c "$s/CHECKER_WORKER.sha256" > "$s/raw/checker-post-worker.stdout"
sha256sum -c "$s/CHECKER_INPUTS.sha256" > "$s/raw/checker-post-inputs.stdout"
test "$relation_heap_checker_exit" -eq 0
