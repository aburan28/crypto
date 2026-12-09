#!/bin/sh
# PROTOCOL.md section 4: instance search at q = 262147, seeds 93.., 3 workers (3 threads), at most 4 h wall.
# Chunk c covers seeds 93+3c .. 95+3c; worker w takes chunks c with c mod 3 = w. --seeds 0: admission only, no solver runs.
# No new chunk starts after 3 h 50 min; a hard timeout stops everything at 4 h 00 min after start.
B=/tmp/claude-0/-home-user/399ffebe-249c-517d-8b4e-5c372f2544d0/scratchpad/r14/genus_ladder
mkdir -p raw/search
T0=$(date +%s)
{ date -u +%FT%TZ; uptime; ps -eo pid,pcpu,etime,args --sort=-pcpu | head -12 | cut -c1-160; } > raw/search/ctx_start.txt
echo $T0 > raw/search/start_epoch.txt; date -u +%FT%TZ > raw/search/start.txt
worker() {
  w=$1; c=$w
  while :; do
    now=$(date +%s)
    [ $now -ge $((T0+13800)) ] && break
    left=$((T0+14400-now))
    s1=$((93+3*c)); s2=$((s1+1)); s3=$((s1+2))
    echo "chunk $c seeds $s1/$s2/$s3 worker $w start $(date -u +%FT%TZ)" >> raw/search/chunks.log
    timeout $left $B run --primes 262147 --genera 2 --arms - --curve-seeds 262147=1 \
      --quartic --quartic-arms 2lp-sfb-sge-nofb --quartic-inhom 4 --quartic-sge 8,1.5,64 \
      --quartic-seeds 262147=$s1/$s2/$s3 --qc 3.0 --max-h 1 --curves 100 --seeds 0 --rho-cap 1 --threads 1 \
      --out raw/search/c$c.jsonl > raw/search/c$c.log 2>&1
    echo "chunk $c worker $w exit $? end $(date -u +%FT%TZ)" >> raw/search/chunks.log
    c=$((c+3))
  done
}
worker 0 & worker 1 & worker 2 &
wait
date -u +%FT%TZ > raw/search/end.txt
