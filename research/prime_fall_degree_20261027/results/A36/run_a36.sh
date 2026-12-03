#!/usr/bin/env bash
# Amendment 36 cells, as registered. Output: one jsonl per ladder in /dev/shm/runs/a36/.
B=/dev/shm/target/release/examples/pkm_tower_pilot
O=/dev/shm/runs/a36; mkdir -p $O; cd $O
common="--p 2013265921 --ladder-t none --planted 0 --random 2 --engine dreg --controls tower --hky-cmax 14 --dreg-syz-max 8 --budget 1800 --hky-max-cols 2000000 --hky-max-entries 300000000"
run() { name=$1; shift; echo "$(date -u +%FT%TZ) start $name" >> progress.txt
  $B $common "$@" --out $name.jsonl > $name.out 2> $name.log; echo "$(date -u +%FT%TZ) end $name exit $?" >> progress.txt; }
run kummer-m2 --kinds kummer --m 2 --t-min 2 --max-t 12
run isogeny-m2 --kinds isogeny --m 2 --t-min 2 --max-t 10
run kummer-m3 --kinds kummer --m 3 --t-min 2 --max-t-m3 5
run kummer-m4 --kinds kummer --m 4 --t-min 2 --max-t-m4 4
run kummer-m5 --kinds kummer --m 5 --t-min 2 --max-t-m4 3
run kummer-m6 --kinds kummer --m 6 --t-min 2 --max-t-m4 2
echo "$(date -u +%FT%TZ) ALL DONE" >> progress.txt
