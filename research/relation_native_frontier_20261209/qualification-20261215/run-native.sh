#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
s=research/relation_native_frontier_20261209/qualification-20261215
test -e "$s/PRECALL.json"
test ! -e "$s/raw/native-original.exit"
sha256sum -c "$s/PRECALL_SOURCE.sha256" > "$s/raw/native-pre-source.stdout"
sha256sum -c "$s/PRECALL_WORKERS.sha256" > "$s/raw/native-pre-workers.stdout"
sha256sum -c "$s/PRECALL_INPUTS.sha256" > "$s/raw/native-pre-inputs.stdout"
postcheck() {
  sha256sum -c "$s/PRECALL_SOURCE.sha256" > "$s/raw/native-post-source.stdout"
  sha256sum -c "$s/PRECALL_WORKERS.sha256" > "$s/raw/native-post-workers.stdout"
  sha256sum -c "$s/PRECALL_INPUTS.sha256" > "$s/raw/native-post-inputs.stdout"
}
trap postcheck EXIT
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
workers=/workspace/relation-frontier-workers-20261215
for lane in original pairgraph heap lazy; do
  result=/workspace/relation-native-fixed-native-$lane-20261209
  test ! -e "$result"
  if test "$lane" = original; then export RELATION_ROOT_INTEGRATION_OUT="$result"
  elif test "$lane" = pairgraph; then export RELATION_PAIRGRAPH_OUT="$result"
  elif test "$lane" = heap; then export RELATION_HEAP_OUT="$result"
  else export RELATION_LAZY_OUT="$result"
  fi
  set +e
  taskset -c 0 timeout --signal=TERM --kill-after=10 1200 prlimit --as=2147483648 --fsize=134217728 -- "$workers/$lane" --test-threads=1 --nocapture > "$s/raw/native-$lane.stdout" 2> "$s/raw/native-$lane.stderr"
  relation_lazy_code=$?
  set -e
  printf '%s\n' "$relation_lazy_code" > "$s/raw/native-$lane.exit"
  test "$relation_lazy_code" -eq 0
done
refs=research/relation_root_runtime_20261127/reference-inputs
pins=research/relation_root_runtime_20261127/REFERENCE_PINS.json
for lane in original pairgraph heap lazy; do
  if test "$lane" = original; then auditor=baseline-audit
  elif test "$lane" = pairgraph; then auditor=pairgraph-audit
  elif test "$lane" = heap; then auditor=heap-audit
  else auditor=lazy-audit
  fi
  set +e
  taskset -c 0 timeout --signal=TERM --kill-after=10 1200 prlimit --as=2147483648 --fsize=134217728 -- "$workers/$auditor" "/workspace/relation-native-fixed-native-$lane-20261209" "$refs" "$pins" "$s/$lane-AUDIT.json" > "$s/raw/native-$lane-audit.stdout" 2> "$s/raw/native-$lane-audit.stderr"
  relation_lazy_code=$?
  set -e
  printf '%s\n' "$relation_lazy_code" > "$s/raw/native-$lane-audit.exit"
  test "$relation_lazy_code" -eq 0
done
