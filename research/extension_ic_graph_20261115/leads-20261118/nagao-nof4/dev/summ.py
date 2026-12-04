# summ.py BTAG PTAG [IDX...]: identity (P vs B vs frozen l1c1-cost-run arm-l1c1 counted det) and counted ratios. DEV.
import json,glob,os,sys,gzip
SP="/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad"; D=SP+"/nagao-nof4/runs"; SRC=SP+"/l1c1-cost-run/out"
bt,pt=sys.argv[1],sys.argv[2]
K=('chain_at_end','rows','scalar','accepted_at','tau','tau1','processed')
KX=('verified','full_rows','l1_rows','trace')
out=[]
for t in sorted(glob.glob(D+"/t*")):
    tid=os.path.basename(t); fb,fp=f"{t}/{bt}-l1c1.det.json",f"{t}/{pt}-l1c1.det.json"
    if not (os.path.exists(fb) and os.path.exists(fp)): continue
    b,p=json.load(open(fb)),json.load(open(fp))
    r=json.load(gzip.open(f"{SRC}/{tid}/arm-l1c1.primary.counted.det.json.gz"))
    req_bp=[k for k in K if json.dumps(b.get(k),sort_keys=True)!=json.dumps(p.get(k),sort_keys=True)]
    req_br=[k for k in K if json.dumps(b.get(k),sort_keys=True)!=json.dumps(r.get(k),sort_keys=True)]
    ext=[k for k in KX if b.get(k)!=p.get(k)]
    wb,wp=int(b['counted']['window_bitops']),int(p['counted']['window_bitops'])
    nb,np_=int(b['counted']['components']['nagao']['bitops']),int(p['counted']['components']['nagao']['bitops'])
    tb,tp=json.load(open(f"{t}/{bt}-l1c1.time.json")),json.load(open(f"{t}/{pt}-l1c1.time.json"))
    out.append(dict(target=tid,B_equals_frozen_required=not req_br,B_counted_equals_frozen=b['counted']==r['counted'],
        P_equals_B_required=not req_bp,diff_required=req_bp,diff_other=ext,processed=p['processed'],
        window_B=wb,window_P=wp,R_descent_window=round(wp/wb,5),nagao_B=nb,nagao_P=np_,R_nagao=round(np_/nb,5),
        cpu_B_ns=int(tb['thread_cpu_ns']),cpu_P_ns=int(tp['thread_cpu_ns']),trace_B=b.get('trace'),trace_P=p.get('trace')))
tot=dict(targets=len(out),all_required_identical=all(o['P_equals_B_required'] and o['B_equals_frozen_required'] for o in out),
  B_counted_equals_frozen_all=all(o['B_counted_equals_frozen'] for o in out),
  R_nagao_sum=round(sum(o['nagao_P'] for o in out)/sum(o['nagao_B'] for o in out),5),
  R_window_sum=round(sum(o['window_P'] for o in out)/sum(o['window_B'] for o in out),5),
  R_window_min=min(o['R_descent_window'] for o in out),R_window_max=max(o['R_descent_window'] for o in out),
  cpu_P_over_B_indicative=round(sum(o['cpu_P_ns'] for o in out)/sum(o['cpu_B_ns'] for o in out),3),pcc="unverified")
print(json.dumps(dict(summary=tot,per_target=out),indent=1))
