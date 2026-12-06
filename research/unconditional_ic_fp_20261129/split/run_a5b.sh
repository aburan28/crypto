#!/bin/sh
set -x
cd /home/user/crypto/research/unconditional_ic_fp_20261129/split
while pgrep -f "run_after.sh|run_chain.sh" >/dev/null; do sleep 30; done
echo '{"ladder": {"4": [12]}, "instances": 1, "deadline_s": 180, "max_degree_mult": 2, "max_degree_add": 16}' > capcheck.json
SPLIT_AB_MEM_GIB=12 python3 split_ab_f4.py capcheck.json capcheck_out.json > capcheck.log 2>&1
mv a5_long16.log a5_long16_OOM_crash.log 2>/dev/null
SPLIT_AB_MEM_GIB=12 python3 split_ab_f4.py a5_long16.json a5_long16_out.json > a5_long16.log 2>&1
echo A5B_DONE
