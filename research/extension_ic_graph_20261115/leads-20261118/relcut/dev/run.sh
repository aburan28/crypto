#!/usr/bin/env bash
# relcut dev run (DEV, not frozen; every result [pcc:unverified]): arm A = qsplit baseline,
# arm B = qsplit baseline + CROSSMUL=1, on l1c1-cost frozen p1009 inputs. Writes compare.json.
# Usage: run.sh IDX...   (e.g. run.sh 0 1).  Build first with build.sh.
set -euo pipefail
SP=/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad
D=$SP/relcut-dev; BIN=$D/relcut_prepare; SRC=$SP/l1c1-cost-run
FLAGS="RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1 FQKARA=1 QSPLIT=1 DEGSKIP=1"
for i in "$@"; do
  id=$(printf %04d "$i"); pub=$SRC/targets/p1009/public-$id/public.json
  cs=$(awk -F'\t' 'NR==2{print $4}' "$SRC/out/t$id/target.primary.tsv")
  for arm in A B; do
    dir=$D/q$arm$i; rm -rf "$dir"; mkdir -p "$dir"
    cm=""; [ "$arm" = B ] && cm="CROSSMUL=1"
    env $FLAGS $cm flock "$SP/heavy.lock" "$BIN" prepare "$pub" "$cs" "$dir" >"$dir/prepare.log" 2>&1 || echo "FAIL $id $arm"
  done
done
