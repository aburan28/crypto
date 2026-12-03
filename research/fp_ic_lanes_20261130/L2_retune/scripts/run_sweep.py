#!/usr/bin/env python3
"""L2 re-tune sweep driver. 1 thread, fresh process per run, interleaved order
(deterministic sha256 permutation per cell), A/A repeat of the frozen B677.
Every solve is verified here by an independent Python [d]G == Q check.
All numbers [pcc:unverified]; CPU/wall are contended (4 vCPU shared)."""
import hashlib, json, os, subprocess, time, resource, gzip, sys
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.join(HERE,'..')
BIN='/tmp/L2'
p=2147483647;a=847514846;n=2147446831;G=(625037715,2100627251)
def add(P,Q):
    if P is None:return Q
    if Q is None:return P
    if P[0]==Q[0] and (P[1]+Q[1])%p==0:return None
    l=((3*P[0]*P[0]+a)*pow(2*P[1],-1,p) if P==Q else (Q[1]-P[1])*pow(Q[0]-P[0],-1,p))%p
    x=(l*l-P[0]-Q[0])%p;return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P):
    R=None
    while k:
        if k&1:R=add(R,P)
        P=add(P,P);k>>=1
    return R
H=lambda s:hashlib.sha256(s.encode()).digest()
TARGETS=[987654321]+[int.from_bytes(H(f'L2-retune-20261130:target:{k}')[:8],'big')%(n-1)+1 for k in range(1,11)]
REPS=3
def qseed(k,rep):
    if k==0 and rep==0: return '0x7033315f6d340101'
    return hex(int.from_bytes(H(f'L2-retune-20261130:qseed:{k}:{rep}')[:8],'big'))
# arm -> (binary FB dir, fixture)
ARMS={'b677':('509','b677'),'g677':('509','g677'),'g900':('732','g900'),'g1000':('832','g1000'),
      'g1100':('932','g1100'),'g1150':('982','g1150'),'g1180':('1012','g1180'),'g1200':('1032','g1200'),'g1400':('1232','g1400'),'h1200':('509_691','h1200'),'b677_aa':('509','b677')}
def run(arm,k,rep):
    fb,fx=ARMS[arm]; d=TARGETS[k]; sd=qseed(k,rep)
    cmd=[f'{BIN}/t{fb}/release/l2-mitm','40','12345678','1',os.path.join(ROOT,'fixtures',fx+'.csv'),str(d),sd]
    r0=resource.getrusage(resource.RUSAGE_CHILDREN); t0=time.perf_counter()
    out=subprocess.run(cmd,capture_output=True,text=True)
    t1=time.perf_counter(); r1=resource.getrusage(resource.RUSAGE_CHILDREN)
    rec=json.loads(out.stdout); full=out.stdout
    ok=rec['recovered_scalar']==d and mul(d,G)==tuple(rec['public_target'])
    cg=rec['charged_group_work']; cl=rec['classes_by_base_terms']
    B=rec['base_size']+rec['lp_pool_size']
    return dict(arm=arm,target_idx=k,target=d,rep=rep,qseed=sd,B=B,FB=rec['base_size'],LP=rec['lp_pool_size'],
      verified=bool(ok),queries=len(rec['queries']),pair_entries=rec['pair_entries'],
      probe_additions=rec['probe_additions'],group_additions=cg['group_additions'],
      fp_mult=cg['fp_multiplications'],fp_inv=cg['fp_inversions'],
      relation_rows=len(rec['relation_rows']),rank_rows=sum(cl[2:]),classes=cl,
      lp_rank=rec['lp_rank'],fb_rank=rec['factor_base_target_rank'],
      dense_rank_f3_over_3=rec['base_size']**3//3,
      graph_ms_sum=sum(q['graph_and_replay_ms'] for q in rec['queries']),
      cold_wall_ms=rec['cold_wall_ms'],stage_us=rec['stage_us'],
      proc_wall_ms=(t1-t0)*1e3,cpu_s=(r1.ru_utime-r0.ru_utime)+(r1.ru_stime-r0.ru_stime),
      vm_hwm_kb=rec['vm_hwm_kb'],bin_sha=hashlib.sha256(open(cmd[0],'rb').read()).hexdigest()[:16],
      fixture_sha=hashlib.sha256(open(cmd[4],'rb').read()).hexdigest()[:16],
      out_sha=hashlib.sha256(full.encode()).hexdigest()[:16],stderr_lines=out.stderr.count('\n'))
def perm(k,rep):
    arms=list(ARMS); return sorted(arms,key=lambda x:H(f'L2-order:{k}:{rep}:{x}'))
if __name__=='__main__':
    os.makedirs(os.path.join(ROOT,'raw'),exist_ok=True)
    recs=[]
    with open(os.path.join(ROOT,'raw/ic_records.jsonl'),'w') as f:
        for rep in range(REPS):
            for k in range(len(TARGETS)):
                for pos,arm in enumerate(perm(k,rep)):
                    r=run(arm,k,rep); r['order_pos']=pos; recs.append(r)
                    f.write(json.dumps(r)+'\n'); f.flush()
                    if not r['verified']: print('UNVERIFIED',arm,k,rep,file=sys.stderr)
    print(len(recs),'runs',sum(not r['verified'] for r in recs),'unverified')
