#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_heap_call_instrument_20261209
workers=/workspace/relation-heap-call-workers-20261209
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
sha256sum -c "$s/SOURCE.sha256" > "$s/raw/analyze-v3-pre-source.stdout"
sha256sum -c "$s/COMPACT_SOURCE.sha256" > "$s/raw/analyze-v3-pre-compact.stdout"
sha256sum -c "$s/WORKERS.sha256" > "$s/raw/analyze-v3-pre-workers.stdout"
for scenario in neutral hypothetical20; do
 result=/workspace/relation-heap-call-synthetic-$scenario-v2-20261209
 test ! -e "$s/SYNTHETIC-$scenario-ANALYSIS-v3"
 test ! -e "$s/raw/analyze-$scenario-v3.exit"
 set +e
 taskset -c 0 timeout --signal=TERM --kill-after=10 1200 prlimit --as=2147483648 --fsize=134217728 -- "$workers/root-supervised-analyze" "$result" "$result/monitor.jsonl" "$result/prospective-pins.json" "$s/SYNTHETIC-$scenario-ANALYSIS-v3" > "$s/raw/analyze-$scenario-v3.stdout" 2> "$s/raw/analyze-$scenario-v3.stderr"
 relation_heap_call_analyze_exit=$?
 set -e
 printf '%s\n' "$relation_heap_call_analyze_exit" > "$s/raw/analyze-$scenario-v3.exit"
 test "$relation_heap_call_analyze_exit" -eq 0
done
sha256sum -c "$s/SOURCE.sha256" > "$s/raw/analyze-v3-post-source.stdout"
sha256sum -c "$s/COMPACT_SOURCE.sha256" > "$s/raw/analyze-v3-post-compact.stdout"
sha256sum -c "$s/WORKERS.sha256" > "$s/raw/analyze-v3-post-workers.stdout"
