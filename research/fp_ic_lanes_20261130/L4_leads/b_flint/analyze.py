import json,statistics as st,collections,sys
rows=[json.loads(l) for l in open('rows.jsonl') if l.strip()]
rows=[r for r in rows if 'arm' in r]
g=collections.defaultdict(lambda:{'baseline':[], 'flint':[]})
sha=collections.defaultdict(set); ident=[]; ctl=collections.Counter()
for r in rows:
    k=(r['p'],r['d'],r['poly']); g[k][r['arm']].append(r)
    sha[(k,r['arm'])].add(r['roots_sha16']) if 'roots_sha16' in r else None
def q(v,f): v=sorted(v); return v[min(len(v)-1,int(f*(len(v)-1)+0.5))]
# identity: baseline rep0 sha == flint sha for all reps; baseline same_as_rep0
bad=0
for k,a in g.items():
    bs=a['baseline'][0]['roots_sha16']; fs={x['roots_sha16'] for x in a['flint']}
    if fs!={bs}: bad+=1; print('MISMATCH',k,bs,fs)
    if not all(x['same_as_rep0'] for x in a['baseline']): bad+=1; print('baseline varies',k)
    for arm in a:
        for x in a[arm]: ctl[(arm,k[2]=='neg',x['match'] if arm=='baseline' else x['match'])]+=1
print('cells',len(g),'identity failures',bad); print(dict(ctl))
out=['p,d,n_poly_cells,calls/arm,base_median_s,base_p10,base_p90,flint_median_s,flint_p10,flint_p90,flint_p99,flint_max,ratio_median']
tab=[]
for p in sorted({k[0] for k in g}):
  for d in (32,64,128,256):
    bv=[x['wall_s'] for t in ('0','1','2','3','4') for x in g[(p,d,t)]['baseline']]
    fv=[x['wall_s'] for t in ('0','1','2','3','4') for x in g[(p,d,t)]['flint']]
    row=(p,d,len(bv),len(fv),st.median(bv),q(bv,.1),q(bv,.9),st.median(fv),q(fv,.1),q(fv,.9),q(fv,.99),max(fv),st.median(fv)/st.median(bv))
    tab.append(row); out.append(','.join(f'{x:.6g}' if isinstance(x,float) else str(x) for x in row))
open('table.csv','w').write('\n'.join(out)+'\n'); print('\n'.join(out))
# A/A within flint: rep-to-rep spread (cv) per poly at d=256
for p in sorted({k[0] for k in g}):
    v=[x['wall_s'] for t in '01234' for x in g[(p,256,t)]['flint']]; print('flint d=256 p',p,'cv',st.pstdev(v)/st.mean(v))
json.dump(tab,open('table.json','w'))
