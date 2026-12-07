#!/bin/sh
# Serial chain so no two measurements share the CPU (see ../split/PROTOCOL.md, Amendment 5 note).
set -x
cd /home/user/crypto/research/unconditional_ic_fp_20261129/split
python3 split_ab_f4.py a5_rungs.json a5_rungs_out.json > a5_rungs.log 2>&1
cd ../f4_vs_msolve
python3 profile_ab.py profile.json profile_out.json > profile.log 2>&1
BIN=/home/user/crypto/target/release/examples/f4_profile_semaev
RAYON_NUM_THREADS=1 valgrind --tool=callgrind --callgrind-out-file=cg_f4.out $BIN gb cg_b13_i0.json > cg_f4.stdout 2> cg_f4.stderr
valgrind --tool=callgrind --callgrind-out-file=cg_ms.out msolve -f cg_b13_i0.ms -g 2 -t 1 -o /dev/null > cg_ms.stdout 2> cg_ms.stderr
cd ../split
python3 split_ab_f4.py a5_long16.json a5_long16_out.json > a5_long16.log 2>&1
echo CHAIN_DONE
