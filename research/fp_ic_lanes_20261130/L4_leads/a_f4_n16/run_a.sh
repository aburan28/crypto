#!/bin/bash
# L4(a): X2 cells re-run with --trace, 1 rayon thread, memory watchdog at 5 GiB. Seeds = X2's (leads/a_f4_n16 + x2 meta).
B=/tmp/L4/target/release/examples/pkm_tower_pilot
O=/home/user/crypto/research/fp_ic_lanes_20261130/L4_leads/a_f4_n16/raw; mkdir -p $O; cd $O
export RAYON_NUM_THREADS=1
log() { echo "$(date -u +%FT%TZ) $*" >> $O/../run.log; }
run() { name=$1; seed=$2; kind=$3; t=$4; shift 4
  log "start $name"
  python3 ../watchdog.py $name 5 $B --engine tower --kinds $kind --m 4 --controls tower --t-min $t --max-t $t --max-t-m3 $t --max-t-m4 $t --p 2013265921 --planted 1 --random 0 --ladder-t none --budget 10800 --seed $seed --trace --out $O/$name.jsonl "$@"
  log "end $name exit=$(python3 -c "import json;d=json.load(open('$name.meta.json'));print(d['exit'],'killed' if d['killed_by_watchdog'] else '', d['wall_s'],'s peak',d['peak_rss_kib_polled'])")"; }
run kummer-m4-t2 2911054720644678891 kummer 2
run isogeny-m4-t2 11885266915187395824 isogeny 2 --aux-order mestre
run kummer-m4-t3 12601479950157459895 kummer 3
run isogeny-m4-t3 3751794922098494146 isogeny 3 --aux-order mestre
run kummer-m4-t4 267558799793857123 kummer 4
run isogeny-m4-t4 9093538930957291234 isogeny 4 --aux-order mestre
log done
