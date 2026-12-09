#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_native_filebacked_20261209
test -e "$s/PRECALL.json"
test ! -e "$s/raw/native-original.exit"
sha256sum -c "$s/PRECALL_SOURCE.sha256" > "$s/raw/native-pre-source.stdout"
sha256sum -c "$s/PRECALL_WORKERS.sha256" > "$s/raw/native-pre-workers.stdout"
sha256sum -c "$s/PRECALL_INPUTS.sha256" > "$s/raw/native-pre-inputs.stdout"
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for lane in original pairgraph; do
  if test "$lane" = original; then
    export RELATION_ROOT_INTEGRATION_OUT=/workspace/relation-gnu-native-original-20261209
    test ! -e "$RELATION_ROOT_INTEGRATION_OUT"
  else
    export RELATION_PAIRGRAPH_OUT=/workspace/relation-gnu-native-pairgraph-20261209
    test ! -e "$RELATION_PAIRGRAPH_OUT"
  fi
  set +e
  taskset -c 0 timeout --signal=TERM --kill-after=10 1200 prlimit --as=2147483648 --fsize=134217728 -- "/workspace/relation-workers-20261209/gnu-$lane" --test-threads=1 --nocapture > "$s/raw/native-$lane.stdout" 2> "$s/raw/native-$lane.stderr"
  relation_native_exit=$?
  set -e
  printf '%s\n' "$relation_native_exit" > "$s/raw/native-$lane.exit"
  test "$relation_native_exit" -eq 0
done
refs=research/relation_root_runtime_20261127/reference-inputs
pins=research/relation_root_runtime_20261127/REFERENCE_PINS.json
for lane in original pairgraph; do
  if test "$lane" = original; then
    auditor=/workspace/relation-workers-20261209/baseline-audit
  else
    auditor=/workspace/relation-workers-20261209/pairgraph-audit
  fi
  set +e
  taskset -c 0 timeout --signal=TERM --kill-after=10 1200 prlimit --as=2147483648 --fsize=134217728 -- "$auditor" "/workspace/relation-gnu-native-$lane-20261209" "$refs" "$pins" "$s/$lane-AUDIT.json" > "$s/raw/native-$lane-audit.stdout" 2> "$s/raw/native-$lane-audit.stderr"
  relation_native_exit=$?
  set -e
  printf '%s\n' "$relation_native_exit" > "$s/raw/native-$lane-audit.exit"
  test "$relation_native_exit" -eq 0
done
sha256sum -c "$s/PRECALL_SOURCE.sha256" > "$s/raw/native-post-source.stdout"
sha256sum -c "$s/PRECALL_WORKERS.sha256" > "$s/raw/native-post-workers.stdout"
sha256sum -c "$s/PRECALL_INPUTS.sha256" > "$s/raw/native-post-inputs.stdout"
