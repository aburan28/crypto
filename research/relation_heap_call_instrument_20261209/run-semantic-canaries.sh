#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_heap_call_instrument_20261209
workers=/workspace/relation-heap-call-workers-20261209
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for canary in clock duplicate; do
 result=/workspace/relation-heap-call-canary-$canary-20261209
 test ! -e "$result"
 test ! -e "$s/raw/canary-$canary.exit"
 set +e
 taskset -c 0 timeout --signal=TERM --kill-after=10 1200 prlimit --as=2147483648 --fsize=134217728 -- "$workers/root-supervised-fixture-compact" --mutate /workspace/relation-heap-call-synthetic-hypothetical20-v2-20261209 "$result" "$canary" > "$s/raw/mutate-$canary.stdout" 2> "$s/raw/mutate-$canary.stderr"
 relation_heap_call_mutate_exit=$?
 set -e
 printf '%s\n' "$relation_heap_call_mutate_exit" > "$s/raw/mutate-$canary.exit"
 test "$relation_heap_call_mutate_exit" -eq 0
 set +e
 taskset -c 0 timeout --signal=TERM --kill-after=10 1200 prlimit --as=2147483648 --fsize=134217728 -- "$workers/root-supervised-analyze" "$result" "$result/monitor.jsonl" "$result/prospective-pins.json" "$s/CANARY-$canary-ANALYSIS" > "$s/raw/canary-$canary.stdout" 2> "$s/raw/canary-$canary.stderr"
 relation_heap_call_canary_exit=$?
 set -e
 printf '%s\n' "$relation_heap_call_canary_exit" > "$s/raw/canary-$canary.exit"
 test "$relation_heap_call_canary_exit" -ne 0
done
sha256sum -c "$s/SOURCE.sha256" > "$s/raw/canary-post-source.stdout"
sha256sum -c "$s/COMPACT_SOURCE.sha256" > "$s/raw/canary-post-compact.stdout"
sha256sum -c "$s/WORKERS.sha256" > "$s/raw/canary-post-workers.stdout"
sha256sum -c "$s/PARENT_DEPENDENCIES.sha256" > "$s/raw/canary-post-parent.stdout"
