#!/usr/bin/env bash
# Frozen free-order screen from PROTOCOL.md. One fresh process per cell.
set -euo pipefail

if [[ $# != 3 ]]; then
  printf 'usage: %s COLD_BINARY RANK_BINARY NEW_OUTPUT_DIRECTORY\n' "$0" >&2
  exit 2
fi
binary=$1
rank_binary=$2
out=$3
if [[ ! -x "$binary" || ! -x "$rank_binary" || -e "$out" ]]; then
  printf 'binaries must be executable and output directory must not exist\n' >&2
  exit 2
fi
mkdir -p "$out/cap16000000/cases" "$out/cap64000000/cases"
printf 'source_sha\t%s\n' "$(git rev-parse HEAD)" > "$out/manifest.tsv"
printf 'cold_binary_sha256\t%s\n' "$(sha256sum "$binary" | cut -d' ' -f1)" >> "$out/manifest.tsv"
printf 'rank_binary_sha256\t%s\n' "$(sha256sum "$rank_binary" | cut -d' ' -f1)" >> "$out/manifest.tsv"
allowed=$(awk '/Cpus_allowed_list/ { print $2 }' /proc/self/status)
cpu=${allowed%%[-,]*}
printf 'cpu\t%s\n' "$cpu" >> "$out/manifest.tsv"
printf 'cap\tcase\texit_code\n' > "$out/flow.tsv"
export RAYON_NUM_THREADS=1

run_case() {
  local cap=$1 p=$2 order=$3 kind=$4 k=$5
  local id="p${p}-t3-m4-pairlift-${order}-${kind}-${k}"
  local code=0 start_ns end_ns
  start_ns=$(date +%s%N)
  timeout -s TERM -k 2s 60s \
    taskset -c "$cpu" prlimit --as=4294967296 -- \
    "$binary" "$p" 3 4 pairlift "$order" "$kind" "$k" "$cap" \
    > "$out/cap${cap}/cases/$id.json" 2> "$out/cap${cap}/cases/$id.stderr" || code=$?
  end_ns=$(date +%s%N)
  printf 'wall_ns=%s\npeak_rss_kib=%s\n' "$((end_ns - start_ns))" \
    'see JSON; unavailable on forced termination' > "$out/cap${cap}/cases/$id.resource"
  printf '%s\t%s\t%s\n' "$cap" "$id" "$code" >> "$out/flow.tsv"
}

for cap in 16000000 64000000; do
  for order in uuqq qquu uquq; do
    run_case "$cap" 769 "$order" cancel 0
  done
done
for order in uuqq qquu uquq; do
  run_case 16000000 769 "$order" scalar 0
  run_case 16000000 12289 "$order" cancel 0
done
chosen=$(python3 - "$out" <<'PY'
import csv
import json
import sys
from pathlib import Path

root = Path(sys.argv[1])
observations = []
chosen = None
flow = {row['case']: int(row['exit_code']) for row in csv.DictReader(
    (root / 'flow.tsv').open(), delimiter='\t')}
for cap in (16_000_000, 64_000_000):
    for order in ('uuqq', 'qquu', 'uquq'):
        path = root / f'cap{cap}/cases/p769-t3-m4-pairlift-{order}-cancel-0.json'
        try:
            x = json.loads(path.read_text())
            flags = x['stop_flags']
            qualifies = (flow.get(path.stem) == 0 and x['status'] == 'exact' and x['truth'] is True
                         and x['witness_ok'] is True and x['witness'] is not None
                         and x['pair_order'] == order and x['max_nnz_cap'] == cap
                         and x['solver']['budget_exceeded'] == 0
                         and flags['timed_out'] is False
                         and flags['oversize'] is False
                         and flags['pairs_above_bound'] == 0)
            observations.append({'cap': cap, 'order': order,
                                 'status': x['status'], 'qualifies': qualifies})
        except (KeyError, ValueError, OSError, TypeError) as e:
            observations.append({'cap': cap, 'order': order,
                                 'status': 'invalid_or_absent', 'qualifies': False,
                                 'detail': str(e)})
            qualifies = False
        if qualifies and chosen is None:
            chosen = (cap, order)
(root / 'decision.json').write_text(json.dumps({
    'schema': 'pdp-pair-order-highcap-decision/v1',
    'chosen_cap': chosen[0] if chosen else None,
    'chosen_order': chosen[1] if chosen else None,
    'screen': observations}, sort_keys=True) + '\n')
print(f'{chosen[0]} {chosen[1]}' if chosen else 'none')
PY
)
printf 'chosen\t%s\n' "$chosen" >> "$out/manifest.tsv"
if [[ "$chosen" != none ]]; then
  read -r cap order <<< "$chosen"
  for k in $(seq 1 64); do
    run_case "$cap" 769 "$order" rank "$k"
  done
  rank_code=0
  "$rank_binary" "$out/cap${cap}" "$cap" "$order" > "$out/rank.json" 2> "$out/rank.stderr" || rank_code=$?
  printf 'rank_exit_code\t%s\n' "$rank_code" >> "$out/manifest.tsv"
else
  printf '{"status":"not_triggered","reason":"no positive p769 screen F4 completion"}\n' > "$out/rank.json"
  : > "$out/rank.stderr"
  printf 'rank_exit_code\tnot_run\n' >> "$out/manifest.tsv"
fi
(
  cd "$out"
  find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS
)
