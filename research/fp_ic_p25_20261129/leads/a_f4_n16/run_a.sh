#!/bin/bash
# Lead (a): X2 N = 16 cells with raised limits, Kummer then isogeny, never concurrent.
B=/home/user/crypto/target/release/examples/pkm_tower_pilot
O=/home/user/crypto/research/fp_ic_p25_20261129/leads/a_f4_n16
CAP=15569256448   # 14.5 GiB
run() { name=$1; shift
  echo "== $name start $(date -u +%FT%TZ)" >> $O/run.log
  python3 $O/wrap.py $O/$name.meta.json prlimit --as=$CAP timeout 10800 $B "$@" --budget 10800 --out $O/$name.jsonl > $O/$name.stdout 2> $O/$name.stderr
  echo "== $name exit $? end $(date -u +%FT%TZ)" >> $O/run.log; }
run kummer-m4-t4 --engine tower --kinds kummer --m 4 --controls tower --t-min 4 --max-t 4 --max-t-m3 4 --max-t-m4 4 --p 2013265921 --planted 1 --random 0 --ladder-t none --seed 267558799793857123
while pgrep -x rustc >/dev/null || pgrep -x cargo >/dev/null; do echo "waiting for compilers $(date -u +%T)" >> $O/run.log; sleep 120; done
run isogeny-m4-t4 --engine tower --kinds isogeny --m 4 --controls tower --t-min 4 --max-t 4 --max-t-m3 4 --max-t-m4 4 --p 2013265921 --planted 1 --random 0 --ladder-t none --seed 9093538930957291234 --aux-order mestre
echo "== done $(date -u +%FT%TZ)" >> $O/run.log
