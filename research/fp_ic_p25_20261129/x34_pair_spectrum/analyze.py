import json, math, statistics as st
rows=[json.loads(l) for l in open('rows.jsonl')]
T={4:2.776,3:3.182}
def fit(xs,ys,df):
    n=len(xs);mx=sum(xs)/n;my=sum(ys)/n
    sxx=sum((x-mx)**2 for x in xs);s=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sxx
    ic=my-s*mx;sse=sum((y-ic-s*x)**2 for x,y in zip(xs,ys));se=math.sqrt(sse/(n-2)/sxx)
    return s,s-T[df]*se,s+T[df]*se,se
def cell(name): return [r for r in rows if r['cell']==name]
print("status:",{c:sorted(set((r['status'],r['solved']) .__str__() for r in cell(c))) for c in set(r['cell'] for r in rows)})
ref=[json.loads(l) for l in open('rows_ref.jsonl')] if False else cell('ref_B677')
tot=[r['additions_setup']+r['additions_probe'] for r in ref]
print("REF per-target total adds",tot,"mean",st.mean(tot),"Q",[r['queries'] for r in ref],"rows",[r['rows'] for r in ref])
print("ref t0 dev %",100*(tot[0]/10987751-1),"mean dev %",100*(st.mean(tot)/10987751-1))
print("rows/query ref",sum(r['rows'] for r in ref)/sum(r['queries'] for r in ref), "model",16*math.comb(677,4)/2147446831)
print("probe_to_thr+setup mean",st.mean(r['additions_setup']+r['additions_probe_to_threshold'] for r in ref))
print("Q if thr=707:",[next((i+1 for i,v in enumerate(r['rows_after_query']) if v>=707),None) for r in ref])
print("--- (a)")
xs=[];ys=[];wy=[]
for B in [128,256,512,1024,2048]:
    c=[r for r in cell('a_theta') if r['B']==B]
    D=c[0]['D']; q=sum(r['queries'] for r in c); pa=sum(r['additions_probe'] for r in c); lk=sum(r['lookups'] for r in c); w=sum(r['wall_probe_s'] for r in c)
    print(B,D,"queries/tgt",[r['queries'] for r in c],"adds/query",pa/q,"lookups/query",lk/q,"wall/query ms",1000*w/q,"retries",[r['rank_retries'] for r in c], "all ok",all(r['solved'] for r in c))
    xs.append(math.log(D));ys.append(math.log(pa/q));wy.append(math.log(w/q))
print("theta adds",fit(xs,ys,3)," theta wall",fit(xs,wy,3))
print("--- (b)")
base=None
for B in [677,900,1200,1500]:
    c=[r for r in cell('b_ladder') if r['B']==B]
    t=[r['additions_setup']+r['additions_probe'] for r in c]; q=[r['queries'] for r in c]
    tt=[r['additions_setup']+r['additions_probe_to_threshold'] if r['queries']>1 else 0 for r in c]
    m=st.mean(t); base=base or m
    print(B,"mean adds",m,"min-max",min(t),max(t),"Q",q,"ratio vs 677 (fewer)",base/m,"rows",st.mean(r['rows'] for r in c),"retries",sum(r['rank_retries'] for r in c),"solved",all(r['solved'] for r in c),"setup",c[0]['additions_setup'],"probe mean",st.mean(r['additions_probe'] for r in c))
print("--- A/A")
a=[(r['queries'],r['rows'],r['additions_probe'],r['lookups'],r['hits'],r['point_checks'],r['ring_mults'],r['planted_d']) for r in cell('b_ladder') if r['B']==677]
b=[(r['queries'],r['rows'],r['additions_probe'],r['lookups'],r['hits'],r['point_checks'],r['ring_mults'],r['planted_d']) for r in cell('b_AA_B677')]
print("A/A identical:",a==b,len(a),len(b))
print("--- (c)")
xs=[];ys=[];ys2=[]
for k in sorted(set(r['n'] for r in cell('c_prime_ladder'))):
    c=[r for r in cell('c_prime_ladder') if r['n']==k]
    t=[r['additions_setup']+r['additions_probe'] for r in c]
    print(k,"p",c[0]['p'],"B",c[0]['B'],"D",c[0]['D'],"Q",[r['queries'] for r in c],"mean adds",st.mean(t),"min-max",min(t),max(t),"solved",all(r['solved'] for r in c),"retries",sum(r['rank_retries'] for r in c),"seeds",c[0]['curve_seed'],"ab",c[0]['a'],c[0]['b'],"G",c[0]['G'])
    xs.append(math.log(k));ys.append(math.log(st.mean(t)));ys2.append(math.log(st.mean(r['additions_probe'] for r in c)))
print("slope total",fit(xs,ys,4),"slope probe-only",fit(xs,ys2,4))
print("--- neg")
for r in cell('neg_B32'): print(r['status'],r['rows'],r['rank'],r['ncols'],r['queries'],r['solved'])
print("total ring mults",sum(r['ring_mults'] for r in rows),"total wall probe+rank",sum(r['wall_probe_s']+r['wall_rank_s'] for r in rows))
