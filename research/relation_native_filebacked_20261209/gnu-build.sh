#!/bin/sh
# Compile unchanged native test sources against exact full-production sidecars.
set -eu
cd "$(dirname "$0")/../.."
s=research/relation_native_filebacked_20261209
test "$(cat "$s/GNU_FIXTURE_PASS")" = passed
test ! -e "$s/raw/gnu-original.exit"
sha256sum -c "$s/BUILD_SOURCE.sha256" > "$s/raw/gnu-pre-source.stdout"
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for lane in original pairgraph; do
  set +e
  sh "$s/gnu-$lane-command.sh" > "$s/raw/gnu-$lane.stdout" 2> "$s/raw/gnu-$lane.stderr"
  relation_direct_exit=$?
  set -e
  printf '%s\n' "$relation_direct_exit" > "$s/raw/gnu-$lane.exit"
  test "$relation_direct_exit" -eq 0
done
sha256sum -c "$s/BUILD_SOURCE.sha256" > "$s/raw/gnu-post-source.stdout"
