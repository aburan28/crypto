#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_round72_public_coverage_20261130
prior=research/p192_round72_tail_multipoint_20261130
test ! -e "$study/FROZEN_INPUTS.sha256"
test ! -e "$study/publication/frozen-executables.tar.gz"
test -x "$study/build/frozen-driver"
test -x "$study/build/frozen-timed_exec"
{
 awk '$2 ~ /^\// {print $2}' "$prior/FROZEN_INPUTS.sha256"
 printf '%s\n' "$study/coverage.cpp" "$study/build.sh" "$study/freeze.sh" "$study/run-local.sh" "$study/qualify.sh" "$study/PROTOCOL.md" "$study/SOURCE.typ" "$study/SOURCE.pdf" "$study/flow.dot" "$study/flow.svg" "$study/build/frozen-extractor.inc" "$study/build/frozen-driver" "$study/build/frozen-timed_exec" "$prior/extractor.cpp" "$prior/row_evaluator.inc" "$prior/experiments.inc" research/p192_fp5_velu_20261129/replay/replay.cpp research/p192_degree311_round72_endpoint_20261130/timed_exec.cpp research/cm-isogeny-attack-20261107/round52-p192/input.json research/cm-isogeny-attack-20261107/round54-p192/P192-shift.json research/cm-isogeny-attack-20261107/round57-p192/P192-degrees.json
} | sort -u > "$study/publication/frozen-paths.txt"
xargs -d '\n' sha256sum < "$study/publication/frozen-paths.txt" > "$study/FROZEN_INPUTS.sha256"
tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -cf - "$study/build/frozen-driver" "$study/build/frozen-timed_exec" "$study/build/frozen-extractor.inc" | gzip -n > "$study/publication/frozen-executables.tar.gz"
sha256sum "$study/publication/frozen-executables.tar.gz" > "$study/publication/EXECUTABLES.sha256"
sha256sum -c "$study/FROZEN_INPUTS.sha256"
