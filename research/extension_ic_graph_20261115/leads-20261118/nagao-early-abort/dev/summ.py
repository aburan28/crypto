# summ.py : A (unpatched dev build) vs B (NAGAO_KZ=1) over runs/t*/ ; identity + counted ratios + indicative CPU
import json,glob,os,statistics as S
D="/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad/wf-nagao/runs"
for arm in ("l1c1","base"):
    rows=[]
    for t in sorted(glob.glob(D+"/t*")):
        fa,fb,fr=f"{t}/A-{arm}.det.json",f"{t}/B-{arm}.det.json",f"{t}/ref-{arm}.det.json"
        if not (os.path.exists(fa) and os.path.exists(fb)): continue
        a,b=json.load(open(fa)),json.load(open(fb)); r=json.load(open(fr)) if os.path.exists(fr) else None
        K=('chain_at_end','rows','scalar','accepted_at','processed','tau','tau1','verified','full_rows','l1_rows')
        ident=all(a.get(k)==b.get(k) for k in K) and (r is None or all(a.get(k)==r.get(k) for k in K) and a['counted']==r['counted'])
        ta,tb=json.load(open(f"{t}/A-{arm}.time.json")),json.load(open(f"{t}/B-{arm}.time.json"))
        rows.append((os.path.basename(t),ident,int(a['counted']['window_bitops']),int(b['counted']['window_bitops']),
                     int(a['counted']['components']['nagao']['bitops']),int(b['counted']['components']['nagao']['bitops']),int(ta['thread_cpu_ns']),int(tb['thread_cpu_ns']),a['processed']))
    if not rows: continue
    print(f"arm {arm}: targets {len(rows)} all_identical {all(x[1] for x in rows)} residuals {sum(x[8] for x in rows)}")
    print("  R_window(sum) %.5f  R_nagao(sum) %.5f  per-target R_window mean %.5f min %.5f max %.5f"%(
        sum(x[3] for x in rows)/sum(x[2] for x in rows), sum(x[5] for x in rows)/sum(x[4] for x in rows),
        S.mean(x[3]/x[2] for x in rows), min(x[3]/x[2] for x in rows), max(x[3]/x[2] for x in rows)))
    print("  indicative thread CPU B/A (sum) %.3f (non-isolated host, single runs)"%(sum(x[7] for x in rows)/sum(x[6] for x in rows)))
    for x in rows: print("  ",x[0],"ident",x[1],"winA",x[2],"winB",x[3],"R %.5f"%(x[3]/x[2]))
