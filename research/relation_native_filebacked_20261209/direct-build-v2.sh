#!/bin/sh
# Compile unchanged native test sources against exact full-production sidecars.
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_native_filebacked_20261209
test "$(cat "$s/SPLIT_FIXTURE_PASS")" = passed
test ! -e "$s/raw/direct-v2-original.exit"
sha256sum -c "$s/BUILD_SOURCE.sha256" > "$s/raw/direct-v2-pre-source.stdout"
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for lane in original pairgraph; do
  set +e
  sh "$s/direct-v2-$lane-command.sh" > "$s/raw/direct-v2-$lane.stdout" 2> "$s/raw/direct-v2-$lane.stderr"
  relation_direct_exit=$?
  set -e
  printf '%s\n' "$relation_direct_exit" > "$s/raw/direct-v2-$lane.exit"
  test "$relation_direct_exit" -eq 0
done
sha256sum -c "$s/BUILD_SOURCE.sha256" > "$s/raw/direct-v2-post-source.stdout"
