#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_fp5_poles_20261130
prior=research/p192_degree311_signed_extension_jet_20261130
test ! -e "$study/FROZEN_INPUTS.sha256"
test ! -e "$study/publication/frozen-executables.tar.gz"
test -x "$study/build/frozen-poles"
test -x "$study/build/frozen-timed_exec"
{
 awk '$2 ~ /^\// {print $2}' "$prior/FROZEN_INPUTS.sha256"
 printf '%s\n' "$study/poles.cpp" "$study/build.sh" "$study/build/frozen-dispatch.inc" "$study/freeze.sh" "$study/run-local.sh" "$study/qualify.sh" "$study/PROTOCOL.md" "$study/SOURCE.typ" "$study/SOURCE.pdf" "$study/flow.dot" "$study/flow.svg" "$study/build/frozen-poles" "$study/build/frozen-timed_exec" "$prior/dispatch.cpp" research/p192_degree311_quadratic_bridge_20261130/bridge.cpp research/p192_fp5_velu_20261129/replay/replay.cpp research/p192_fp5_velu_20261129/runs/local-20261129T1954Z/result.json research/p192_fp5_velu_20261129/basefield/local-20261129-a/result.json research/p192_degree311_round72_endpoint_20261130/timed_exec.cpp
} | sort -u > "$study/publication/frozen-paths.txt"
xargs -d '\n' sha256sum < "$study/publication/frozen-paths.txt" > "$study/FROZEN_INPUTS.sha256"
tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -cf - "$study/build/frozen-poles" "$study/build/frozen-timed_exec" "$study/build/frozen-dispatch.inc" | gzip -n > "$study/publication/frozen-executables.tar.gz"
sha256sum "$study/publication/frozen-executables.tar.gz" > "$study/publication/EXECUTABLES.sha256"
sha256sum -c "$study/FROZEN_INPUTS.sha256"
