#!/bin/sh
# PROTOCOL.md section 3 (Panel B), curves from seeds_panelB.json. Run from the study directory, 1 thread, no other load.
set -e
B=/tmp/claude-0/-home-user/399ffebe-249c-517d-8b4e-5c372f2544d0/scratchpad/r14/genus_ladder
{ date -u +%FT%TZ; uptime; ps -eo pid,pcpu,etime,args --sort=-pcpu | head -12 | cut -c1-160; } > raw/ctx_panelB.txt
date -u +%FT%TZ > raw/panelB_start.txt
$B run --primes 262147 --genera 2 --arms - --curve-seeds 262147=1 \
  --quartic --quartic-arms 2lp-sfb-sge,2lp-sfb-sge-nofb --quartic-inhom 4 --quartic-sge 8,1.5,64 \
  --quartic-seeds 262147=92/103/113/155 \
  --qc 3.0 --max-h 1 --curves 4 --seeds 4 --rho-cap 1 --threads 1 --out raw/panelB.jsonl > raw/panelB_stdout.txt 2>&1
date -u +%FT%TZ > raw/panelB_end.txt
