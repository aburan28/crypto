#!/bin/bash
# Frozen run script (PROTOCOL.md section 3). Run from this directory.
set -u
BIN=/tmp/claude-0/-home-user/399ffebe-249c-517d-8b4e-5c372f2544d0/scratchpad/r13a/genus_ladder
# P1 and P2 start together (P2's instance search is single-threaded and long); see PROTOCOL section 3.
nohup $BIN run --primes 4099,8209,16411,32771,65537,131101 --genera 2 --curves 3 --seeds 2 --arms Z \
   --quartic --quartic-alg --max-h 2 --qc 3.0 --threads 3 --rho-cap 5e9 --out p1.jsonl > p1.log 2>&1 &
nohup $BIN run --primes 262147 --genera 2 --curves 3 --seeds 2 --arms Z \
   --quartic --quartic-alg --max-h 2 --qc 3.0 --threads 4 --rho-cap 1 --out p2.jsonl > p2.log 2>&1 &
wait
# P3: clean wall rerun, after P1 and P2 are finished, one thread, nothing else running, rho skipped.
$BIN run --primes 4099,8209,16411,32771,65537 --genera 2 --curves 3 --seeds 1 --arms Z \
   --quartic --quartic-alg --max-h 2 --qc 3.0 --threads 1 --rho-cap 1 --out p3_clean.jsonl > p3.log 2>&1
