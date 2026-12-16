#!/usr/bin/env bash
# Thin launcher for the two stages of PROTOCOL.md section 2.  It adds the memory
# cap of section 4, records wall time and peak memory, and changes no argument.
# Usage: bash run.sh stage1 | bash run.sh stage2   (from the repository root)
set -uo pipefail
stage="${1:?usage: run.sh stage1|stage2}"
here="$(cd "$(dirname "$0")" && pwd)"
out="$here/runs"
mkdir -p "$out"
bin=target/release/examples/pkm_symmetric_tower
case "$stage" in
  stage1) to=5400;  args="--p 786433 --m 3 --t-min 5 --t-max-m3 5 --random 2 --budget 1800 --arms symmetric" ;;
  stage2) to=16200; args="--p 786433 --m 3 --t-min 7 --t-max-m3 7 --random 2 --budget 7200 --arms symmetric" ;;
  *) echo "unknown stage" >&2; exit 2 ;;
esac
cap_kib=22000000
echo "start $(date -u +%Y-%m-%dT%H:%M:%SZ) stage=$stage timeout=$to cap_kib=$cap_kib threads=4" | tee "$out/$stage.meta"
echo "binary sha256 $(sha256sum "$bin" | cut -d' ' -f1)" | tee -a "$out/$stage.meta"
ulimit -v "$cap_kib"
start=$(date +%s)
RAYON_NUM_THREADS=4 /usr/bin/time -v -o "$out/$stage.time" timeout "$to" "$bin" $args \
  > "$out/$stage.rows.jsonl" 2> "$out/$stage.stderr.log"
rc=$?
end=$(date +%s)
echo "end $(date -u +%Y-%m-%dT%H:%M:%SZ) exit=$rc wall_s=$((end - start))" | tee -a "$out/$stage.meta"
grep -E "Maximum resident|Elapsed|User time|System time|Exit status" "$out/$stage.time" | tee -a "$out/$stage.meta"
exit $rc
