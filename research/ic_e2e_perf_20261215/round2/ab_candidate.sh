#!/usr/bin/env bash
# Baseline vs candidate A/B on the three rungs (rho off), interleaved
# rounds, perf stat: cycles, instructions, minor faults.  Walls come from
# the report JSONs afterwards.
#   usage: ab_candidate.sh <rounds> <rungs...>
set -u
WT=~/work/crypto-ic-e2e-perf-20261214
BASE=$WT/research/ic_e2e_perf_20261215/baseline/ic-77b62e9b1e
CAND=$WT/target/release/ic
ROUNDS=${1:-6}
shift
OUT=/tmp/opencode/ab-candidate
rm -rf "$OUT"; mkdir -p "$OUT"
echo -e "rung\tround\tarm\tload\tcycles\tinstructions\tminor_faults"
for rung in "$@"; do
  python3 -c "
import json
p = json.load(open('$WT/docs/ic/params/$rung.json'))
p['baseline'] = {'rho': False}
json.dump(p, open('/tmp/opencode/$rung-nrho.json','w'), indent=1)
"
  for round in $(seq 1 $ROUNDS); do
    for arm in base cand; do
      if [ "$arm" = "base" ]; then bin=$BASE; else bin=$CAND; fi
      d="$OUT/${rung}-r$round-$arm"
      load=$(cut -d' ' -f1 /proc/loadavg)
      perf stat -e cycles:u,instructions:u,minor-faults -x, -o "$d.stat" \
        "$bin" workflow --params /tmp/opencode/$rung-nrho.json --dir "$d" --out "$d.json" --json >"$d.stdout" 2>"$d.stderr"
      rc=$?
      if [ $rc -ne 0 ]; then echo -e "$rung\t$round\t$arm\t$load\tFAIL$rc\t\t"; continue; fi
      cyc=$(awk -F, '$3=="cycles:u"{print $1}' "$d.stat")
      ins=$(awk -F, '$3=="instructions:u"{print $1}' "$d.stat")
      flt=$(awk -F, '$3=="minor-faults"{print $1}' "$d.stat")
      echo -e "$rung\t$round\t$arm\t$load\t$cyc\t$ins\t$flt"
    done
  done
done
