#!/usr/bin/env bash
# Negative control for check.py: single-fault mutations of the first 12 rows of results_full/run_p53.jsonl (full-census run) must be flagged.
# Usage: ./mutation_test.sh [CENSUS_JSONL]   (writes the mutated copies to a temporary directory)
set -u
cd "$(dirname "$0")"
CEN="${1:-/home/user/crypto/research/g3_affine_isogeny_points_20261202/data/census_main.jsonl}"
TMP="$(mktemp -d)"
for m in 1 2 3; do
  mkdir -p "$TMP/m$m"
  python3 -I - "$m" "$TMP/m$m" <<'PY'
import json, sys
m, out = int(sys.argv[1]), sys.argv[2]
rows = [json.loads(l) for l in open('results_full/run_p53.jsonl')][:12]
if m == 1: rows[0]['G'][3] = (rows[0]['G'][3] + 1) % 53          # quartic changed, recorded counts kept
if m == 2: rows[1]['label'] = 'twist' if rows[1]['label'] == 'jac' else 'jac'   # label flipped
if m == 3: rows[2]['NX'][2] += 6                                  # recorded N3 changed
open(out + '/run_p53.jsonl', 'w').write(''.join(json.dumps(r) + '\n' for r in rows))
PY
  echo "--- mutation $m"
  python3 -I check.py "$TMP/m$m" "$CEN" --n2-every 1000 2>&1 | grep -E "^rows|findings|^   p=|AssertionError"
done
rm -rf "$TMP"
