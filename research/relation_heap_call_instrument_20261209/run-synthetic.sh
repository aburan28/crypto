#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_heap_call_instrument_20261209
workers=/workspace/relation-heap-call-workers-20261209
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for scenario in neutral hypothetical20; do
 result=/workspace/relation-heap-call-synthetic-$scenario-20261209
 test ! -e "$result"
 test ! -e "$s/raw/fixture-$scenario.exit"
 set +e
 taskset -c 0 timeout --signal=TERM --kill-after=10 1200 prlimit --as=2147483648 --fsize=134217728 -- "$workers/root-supervised-fixture" /workspace/relation-heap-call-qualification-20261209 "$s/PINS.json" "$result" "$scenario" > "$s/raw/fixture-$scenario.stdout" 2> "$s/raw/fixture-$scenario.stderr"
 relation_heap_call_fixture_exit=$?
 set -e
 printf '%s\n' "$relation_heap_call_fixture_exit" > "$s/raw/fixture-$scenario.exit"
 test "$relation_heap_call_fixture_exit" -eq 0
 set +e
 taskset -c 0 timeout --signal=TERM --kill-after=10 1200 prlimit --as=2147483648 --fsize=134217728 -- "$workers/root-supervised-analyze" "$result" "$result/summary.json" "$result/prospective-pins.json" "$s/SYNTHETIC-$scenario-ANALYSIS.json" > "$s/raw/analyze-$scenario.stdout" 2> "$s/raw/analyze-$scenario.stderr"
 relation_heap_call_analyze_exit=$?
 set -e
 printf '%s\n' "$relation_heap_call_analyze_exit" > "$s/raw/analyze-$scenario.exit"
 test "$relation_heap_call_analyze_exit" -eq 0
done
