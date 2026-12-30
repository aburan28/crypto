#!/usr/bin/env bash
# Plan C rerun launcher (AUDIT.md Plan C).  Frozen panel of PROTOCOL.md section 3.
# Two pinned threads only (shared 4-vCPU host, another agent is running).
set -u
SD="$(cd "$(dirname "$0")" && pwd)"
S=/tmp/claude-0/s/980096273447/scratchpad/reruns/C
V=$S/v2
RAW=$SD/raw
mkdir -p "$RAW"

run() { # cpu tag q seed i0 i1 arms
  local cpu=$1 tag=$2 q=$3 seed=$4 i0=$5 i1=$6 arms=$7
  taskset -c "$cpu" "$V" rho "$q" "$seed" "$i0" "$i1" "$arms" \
    >> "$RAW/${tag}_q${q}_s${seed}.jsonl" 2>> "$RAW/${tag}_q${q}_s${seed}.err"
}

lane_a() { # CPU 2: the expensive sizes
  for s in 1 2 3 4 5; do run 2 G2 32719 $s 0 20 plain,neg,lanesK16,lanesQ16; done
  for s in 1 2 3 4 5; do run 2 G2 16363 $s 0 20 plain,neg,lanesK16,lanesQ16; done
  for s in 1 2 3; do run 2 G3 16363 $s 0 20 lanesK8,lanesQ8,lanesQ32,lanesQ64; done
}

lane_b() { # CPU 3: everything else
  for s in 1 2 3 4 5; do run 3 G1 8191 $s 0 30 plain,neg,lanesK16,lanesQ16; done
  for s in 1 2 3 4 5; do run 3 G1 4051 $s 0 30 plain,neg,lanesK16,lanesQ16; done
  for s in 1 2 3 4 5; do run 3 G1 2011 $s 0 30 plain,neg,lanesK16,lanesQ16; done
  for s in 1 2 3 4 5; do run 3 G1  991 $s 0 30 plain,neg,lanesK16,lanesQ16; done
  for s in 1 2 3; do run 3 G3 4051 $s 0 20 lanesK8,lanesQ8,lanesQ32,lanesQ64; done
  for s in 1 2 3; do run 3 G3  991 $s 0 20 lanesK8,lanesQ8,lanesQ32,lanesQ64; done
  for s in 1 2 3 4 5; do run 3 G4 16363 $s 0 60 neg; done
  for s in 1 2 3 4 5; do run 3 G4  4051 $s 0 60 neg; done
  for s in 1 2 3 4 5; do run 3 G4   991 $s 0 60 neg; done
  for q in 991 2011 4051 8191; do for s in 1 2 3; do run 3 C1 $q $s 0 10 neg,lanesK1,lanesQ1; done; done
}

lane_a & A=$!
lane_b & B=$!
wait $A; wait $B
echo "run_C.sh finished: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
wc -l "$RAW"/*.jsonl | tail -1
