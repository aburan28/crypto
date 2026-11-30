#!/usr/bin/env python3
"""Matched rho reference per target: 8 panel seeds (same seed rule as
beat-rho-seed-panel-20261128), 1 thread. [pcc:unverified]"""
import json,subprocess,hashlib,os,sys
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from run_sweep import TARGETS,mul,G,ROOT
out=open(os.path.join(ROOT,'raw/rho_records.jsonl'),'w')
for k,d in enumerate(TARGETS):
    for i in range(8):
        sd=hex(int.from_bytes(hashlib.sha256(f'm31-rho-seed-panel-20261128:{i}'.encode()).digest()[:8],'big'))
        r=json.loads(subprocess.run(['/tmp/L2/t509/release/l2-rho',sd,str(d)],capture_output=True,text=True).stdout)
        ok=r['recovered_scalar']==d and mul(d,G)==tuple(r['public_target'])
        out.write(json.dumps(dict(target_idx=k,target=d,rho_seed=sd,verified=ok,group_adds=r['group_adds'],steps=r['steps'],walks=r['walks'],
          bin_sha=hashlib.sha256(open('/tmp/L2/t509/release/l2-rho','rb').read()).hexdigest()[:16]))+'\n')
