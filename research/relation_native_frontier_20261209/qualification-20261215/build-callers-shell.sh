#!/usr/bin/env bash
# Thin orchestration of frozen literal compiler argv; no comparison clocks.
set -euo pipefail
cd "$(dirname "$0")/../../.."
s=research/relation_native_frontier_20261209/qualification-20261215
test ! -e /workspace/relation-frontier-call-native-build-20261215
sha256sum -c "$s/CALLER_BUILD_SOURCE_SHELL.sha256" > "$s/raw/caller-build-source-pre.stdout"
mkdir /workspace/relation-frontier-call-native-build-20261215
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for lane in tree heap lazy; do
  for suffix in '' '-unit'; do
    name="$lane$suffix"
    mapfile -t argv < <(jq -r --arg name "$name" '.commands[$name].argv[]' "$s/CALLER_COMMANDS.json")
    test "${#argv[@]}" -gt 20
    test ! -e "$s/raw/caller-$name-build.exit"
    set +e
    "${argv[@]}" > "$s/raw/caller-$name-build.stdout" 2> "$s/raw/caller-$name-build.stderr"
    status=$?
    set -e
    printf '%s\n' "$status" > "$s/raw/caller-$name-build.exit"
    test "$status" -eq 0
    if test -n "$suffix"; then
      output=$(jq -r --arg name "$name" '.commands[$name].output' "$s/CALLER_COMMANDS.json")
      set +e
      taskset -c 0 timeout 120 prlimit --as=2147483648 --fsize=134217728 -- "$output" --test-threads=1 > "$s/raw/caller-$name-run.stdout" 2> "$s/raw/caller-$name-run.stderr"
      status=$?
      set -e
      printf '%s\n' "$status" > "$s/raw/caller-$name-run.exit"
      test "$status" -eq 0
    fi
  done
done
sha256sum -c "$s/CALLER_BUILD_SOURCE_SHELL.sha256" > "$s/raw/caller-build-source-post.stdout"
