#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_signed_extension_jet_20261130
prior=research/p192_degree311_quadratic_bridge_20261130
test ! -e "$study/FROZEN_INPUTS.sha256"
test ! -e "$study/publication/frozen-executables.tar.gz"
test -x "$study/build/frozen-dispatch"
test -x "$study/build/frozen-timed_exec"
{
 awk '$2 ~ /^\// || $2 ~ /(bridge.cpp|replay.cpp|result.json|P192-shift.json)$/ {print $2}' "$prior/FROZEN_INPUTS.sha256"
 printf '%s\n' "$study/dispatch.cpp" "$study/build.sh" "$study/freeze.sh" "$study/run-local.sh" "$study/qualify.sh" "$study/PROTOCOL.md" "$study/SOURCE.typ" "$study/SOURCE.pdf" "$study/flow.dot" "$study/flow.svg" "$study/build/frozen-dispatch" "$study/build/frozen-timed_exec" research/p192_degree311_round72_endpoint_20261130/timed_exec.cpp research/cm-isogeny-attack-20261107/round44-p192/carrier_dimension.py research/cm-isogeny-attack-20261107/round44-p192/certificate.json research/cm-isogeny-attack-20261107/round44-p192/carrier-dimension.json research/p192_degree311_carrier_assessment_20261128/DEGREE311-FOLLOWUP.md research/p192_degree311_basex_carrier_20261130/dispatch.cpp research/p192_fp5_velu_20261129/native/src/base_polynomial.rs research/p192_degree311_guarded_jet_20261130/dispatch.cpp research/p192_fp5_velu_20261129/resultant/flint_jet.hpp research/p192_fp5_velu_20261129/resultant/runner.cpp
} | sort -u > "$study/publication/frozen-paths.txt"
xargs -d '\n' sha256sum < "$study/publication/frozen-paths.txt" > "$study/FROZEN_INPUTS.sha256"
tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -cf - "$study/build/frozen-dispatch" "$study/build/frozen-timed_exec" | gzip -n > "$study/publication/frozen-executables.tar.gz"
sha256sum "$study/publication/frozen-executables.tar.gz" > "$study/publication/EXECUTABLES.sha256"
sha256sum -c "$study/FROZEN_INPUTS.sha256"
