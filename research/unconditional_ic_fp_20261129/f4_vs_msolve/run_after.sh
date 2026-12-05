#!/bin/sh
# Runs after run_chain.sh finishes (no overlapping timing runs).
set -x
cd /home/user/crypto/research/unconditional_ic_fp_20261129/f4_vs_msolve
while pgrep -f run_chain.sh >/dev/null; do sleep 30; done
BIN=/home/user/crypto/target/release/examples/f4_profile_semaev
python3 - <<'PY'
import json, sys, subprocess, os, re
sys.path.insert(0,'../split')
from split_ab import instance
from split_ab_f4 import fast_terms
from profile_ab import system
out={}
for b in (13,14,15):
    inst=instance(b,3,0); X,polys=system(inst); p,k=inst['p'],inst['k']
    json.dump({"p":p,"n_vars":3,"polys":[fast_terms(X,q,p) for q in polys],"max_degree":2*k+16,"deadline_s":600},open(f'dbg_b{b}.json','w'))
    best=None
    for rep in range(2):
        r=subprocess.run(['/home/user/crypto/target/release/examples/f4_profile_semaev','solve',f'dbg_b{b}.json'],capture_output=True,text=True,env=dict(os.environ,RAYON_NUM_THREADS='1',F4_DEBUG='1'))
        steps=re.findall(r'f4 step \d+ ms: symbolic ([\d.]+) matrix ([\d.]+) reduce ([\d.]+) update ([\d.]+)',r.stderr)
        tot=[sum(float(s[i]) for s in steps)/1e3 for i in range(4)]
        wall=json.loads(r.stdout.strip().splitlines()[-1])['wall_s']
        rec=dict(steps=len(steps),symbolic_s=tot[0],matrix_s=tot[1],reduce_s=tot[2],update_s=tot[3],wall_s=wall)
        if best is None or wall<best['wall_s']: best=rec
    out[b]=best; print(b,best,flush=True)
json.dump(out,open('f4_debug_phases.json','w'),indent=1)
PY
RAYON_NUM_THREADS=1 valgrind --tool=cachegrind --cache-sim=yes --cachegrind-out-file=cache_f4.out $BIN solve cg_b13_i0.json > cache_f4.stdout 2> cache_f4.stderr
valgrind --tool=cachegrind --cache-sim=yes --cachegrind-out-file=cache_ms.out msolve -f cg_b13_i0.ms -g 2 -t 1 -o /dev/null > cache_ms.stdout 2> cache_ms.stderr
echo AFTER_DONE
