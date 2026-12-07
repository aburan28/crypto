#!/usr/bin/env bash
set -euo pipefail

record=$(python3 tools/benchrec.py init \
  --slug rootfind-p31-gpu-50x \
  --problem 'Matched real-p31 full-method rootfinding 50x qualification' \
  --curve 'urn:ec-record:1:sha256:5b6a1454af0bf9df676603721dccdc20bf257b307a905a1f4df9aaba431c74b6')
printf 'bench_record=%s\n' "$record"
python3 tools/benchrec.py run "$record" -- \
  bash research/rootfind_50x_20261204/run_pod.sh
