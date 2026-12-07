# analyze.py PROF.jsonl... : where the counted Nagao work goes, split by outcome
import json,sys,collections
tot=collections.Counter(); bycls=collections.defaultdict(collections.Counter); ncls=collections.Counter(); tags=collections.Counter(); misc=collections.Counter()
roots_hist=collections.Counter(); sols_hist=collections.Counter(); delta_hist=collections.Counter()
for f in sys.argv[1:]:
    for line in open(f):
        r=json.loads(line); n=int(r['nagao'])
        g=lambda k:int(r[k]) if r.get(k) else 0
        parts={'pre':g('pre'),'replay':g('replay'),'fallback_f4':g('fallback_f4'),'lin':g('lin'),'post':g('post')}
        parts['other']=n-sum(parts.values())
        for k,v in r['lin_stages'].items(): parts['lin.'+k]=int(v) if v else 0
        cls='decomp' if r['decs']>0 else ('nosols:'+r['status'] if r['sols']==0 else 'sols_fail')
        ncls[cls]+=1; tot['nagao']+=n
        for k,v in parts.items(): bycls[cls][k]+=v
        bycls[cls]['nagao']+=n
        for t in r['tags']: tags[t]+=1
        roots_hist[r['minpoly_roots']]+=1; sols_hist[r['sols']]+=1; delta_hist[r['delta']]+=1
print("residuals",sum(ncls.values()),dict(ncls))
print("total nagao bitops %.4g"%tot['nagao'])
for c,ctr in bycls.items():
    print("==",c,ncls[c],"share of nagao %.3f"%(ctr['nagao']/tot['nagao']), "per residual %.4g"%(ctr['nagao']/ncls[c]))
    for k in sorted(ctr):
        if k!='nagao': print("   %-16s %.3f"%(k,ctr[k]/ctr['nagao']))
print("solution tags",dict(tags)); print("minpoly F_p roots",sorted(roots_hist.items())); print("sols",sorted(sols_hist.items())); print("delta",sorted(delta_hist.items()))
