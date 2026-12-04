#!/usr/bin/env bash
# PDP-gate 2 phase 2 N_ref(t) table (PROTOCOL.md, "grow"): the exhaustive
# per-chart signed relation count per target over the full t range of each
# (p, m) cell, no F4. Scheduling only; every count comes from the native
# binary's independent reference enumerator and is cross-checked against the
# checker's brute force on the overlapping small-t case cells.
#
#   grow.sh <pdp_union_extract binary> <run dir>
set -euo pipefail
B=$(realpath "$1")
OUT=$2
mkdir -p "$OUT/grow"
OUT=$(realpath "$OUT")
{
  echo "# pdp-union-extract grow, PROTOCOL.md frozen 2026-12-04 (phase 2)"
  echo "# started_utc $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "# commit $(git rev-parse HEAD)"
  echo "# binary_sha256 $(sha256sum "$B" | cut -d' ' -f1)"
} >"$OUT/grow/grow.header"

# (p m tmin tmax) for every (p, m) cell of the protocol.
cells=(
  "12289 2 2 10"
  "769 3 2 7" "12289 3 2 7"
  "769 4 2 5" "12289 4 2 5"
)
for c in "${cells[@]}"; do
  # shellcheck disable=SC2086
  set -- $c
  p=$1 m=$2 tmin=$3 tmax=$4
  "$B" grow "$p" "$m" "$tmin" "$tmax" "$OUT/grow/grow_p${p}_m${m}.json"
done
(cd "$OUT/grow" && sha256sum -- *.json >SHA256SUMS)
echo "# finished_utc $(date -u +%Y-%m-%dT%H:%M:%SZ)" >>"$OUT/grow/grow.header"
echo "grow table complete"
