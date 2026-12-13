#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_heap_call_instrument_20261209
workers=/workspace/relation-heap-call-workers-20261209
test -e "$s/PRECALL.json"
test ! -e "$s/raw/qualify.exit"
sha256sum -c "$s/SOURCE.sha256" > "$s/raw/qualify-pre-source.stdout"
sha256sum -c "$s/WORKERS.sha256" > "$s/raw/qualify-pre-workers.stdout"
sha256sum -c "$s/INPUTS.sha256" > "$s/raw/qualify-pre-inputs.stdout"
postcheck() {
 sha256sum -c "$s/SOURCE.sha256" > "$s/raw/qualify-post-source.stdout"
 sha256sum -c "$s/WORKERS.sha256" > "$s/raw/qualify-post-workers.stdout"
 sha256sum -c "$s/INPUTS.sha256" > "$s/raw/qualify-post-inputs.stdout"
}
trap postcheck EXIT
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
test ! -e /workspace/relation-heap-call-qualification-20261209
set +e
taskset -c 0 timeout --signal=TERM --kill-after=10 1200 prlimit --as=2147483648 --fsize=134217728 -- "$workers/root-transport-qualify" "$workers/qualified-tree-worker" "$workers/heap-worker" research/relation_root_runtime_20261127/reference-inputs "$s/PINS.json" /workspace/relation-heap-call-qualification-20261209 > "$s/raw/qualify.stdout" 2> "$s/raw/qualify.stderr"
relation_heap_call_qualify_exit=$?
set -e
printf '%s\n' "$relation_heap_call_qualify_exit" > "$s/raw/qualify.exit"
test "$relation_heap_call_qualify_exit" -eq 0
