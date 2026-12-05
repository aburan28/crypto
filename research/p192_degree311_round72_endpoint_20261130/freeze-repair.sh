#!/usr/bin/env bash
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
study=research/p192_degree311_round72_endpoint_20261130
test ! -e "$study/REPAIR_INPUTS.sha256"
test ! -e "$study/publication/repair-qualifier.gz"
test -x "$study/build/frozen-repair-bindings"
{
 awk '{print $2}' "$study/FROZEN_INPUTS.v2.sha256"
 printf '%s\n' "$study/FROZEN_INPUTS.v2.sha256" "$study/repair_bindings.cpp" "$study/build-repair.sh" "$study/freeze-repair.sh" "$study/REPAIR.md" "$study/run-repair.sh" "$study/build/frozen-repair-bindings" "$study/qualification/local-20261130-a/build/driver" "$study/publication/first-run.tar.gz" "$study/publication/first-qualification.tar.gz"
} | sort -u > "$study/publication/repair-frozen-paths.txt"
xargs -d '\n' sha256sum < "$study/publication/repair-frozen-paths.txt" > "$study/REPAIR_INPUTS.sha256"
gzip -n -c "$study/build/frozen-repair-bindings" > "$study/publication/repair-qualifier.gz"
sha256sum "$study/publication/repair-qualifier.gz" > "$study/publication/REPAIR_ARCHIVE.sha256"
sha256sum -c "$study/REPAIR_INPUTS.sha256"
