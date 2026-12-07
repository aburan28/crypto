#!/bin/sh
# PROTOCOL.md section 3 (Panel A). Run from the study directory. One thread (the search uses 3).
set -e
B=/tmp/claude-0/-home-user/399ffebe-249c-517d-8b4e-5c372f2544d0/scratchpad/r14/genus_ladder
{ date -u +%FT%TZ; uptime; ps -eo pid,pcpu,etime,args --sort=-pcpu | head -12 | cut -c1-160; } > raw/ctx_panelA.txt
date -u +%FT%TZ > raw/panelA_start.txt
$B run --primes 4099,16411,65537 --genera 2 --arms - \
  --curve-seeds 4099=1,16411=1,65537=1 \
  --quartic --quartic-arms 2lp-sfb-sge,2lp-sfb-sge-nofb --quartic-inhom 4 --quartic-sge 8,1.5,64 \
  --quartic-seeds 4099=35/205/220/257/295,16411=93/158/252/366/382,65537=13/57/156/166/369 \
  --qc 3.0 --max-h 1 --curves 5 --seeds 4 --rho-cap 1 --threads 1 --out raw/panelA_main.jsonl > raw/panelA_main_stdout.txt 2>&1
$B run --primes 131101 --genera 2 --arms - --curve-seeds 131101=1 \
  --quartic --quartic-arms 2lp-sfb-sge,2lp-sfb-sge-nofb --quartic-inhom 4 --quartic-sge 8,1.5,64 \
  --quartic-seeds 131101=53/177/193/228/288 \
  --qc 3.0 --max-h 1 --curves 5 --seeds 4 --rho-cap 1 --threads 1 --out raw/panelA_131101.jsonl > raw/panelA_131101_stdout.txt 2>&1
date -u +%FT%TZ > raw/panelA_end.txt
