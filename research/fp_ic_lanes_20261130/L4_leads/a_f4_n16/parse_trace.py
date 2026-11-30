import re,json,glob,os,collections
rx=re.compile(r'tower step (\d+): degree (\d+), (\d+) critical \+ (\d+) tower pairs, (\d+) S-rows \+ (\d+) reducers \+ (\d+) promoted x (\d+) cols, nnz (\d+), residue (\d+) x (\d+).*?([\d.]+) ms.*?muladds (\d+), memory (\d+) MB \(peak (\d+) MB\)')
res={}
for f in sorted(glob.glob('raw/*.stderr')):
    name=os.path.basename(f)[:-7]; steps=[]
    for l in open(f):
        m=rx.search(l)
        if m:
            k,deg,cp,tp,sr,rd,pr,cols,nnz,rr,rc,ms,mad,mem,peak=m.groups()
            steps.append(dict(step=int(k),degree=int(deg),critical=int(cp),tower_pairs=int(tp),s_rows=int(sr),reducers=int(rd),cols=int(cols),nnz=int(nnz),residual_rows=int(rr),residual_cols=int(rc),ms=float(ms),muladds=int(mad),mem_mb=int(mem),peak_mb=int(peak)))
    meta=json.load(open(f[:-7]+'.meta.json'))
    res[name]=dict(meta=meta,steps=steps)
json.dump(res,open('steps.json','w'),indent=1)
print('cell, completed_steps, max_degree_completed, max_cols(step), max_nnz, peak_polled_GiB, wall_s, exit, killed')
for n,r in res.items():
    s=r['steps']; m=r['meta']
    print(n,len(s),max([x['degree'] for x in s] or [0]),max([x['cols'] for x in s] or [0]),max([x['nnz'] for x in s] or [0]),round(m['peak_rss_kib_polled']/2**20,2),m['wall_s'],m['exit'],m['killed_by_watchdog'])
    per=collections.OrderedDict()
    for x in s: per.setdefault(x['degree'],[]).append(x)
    print('   per degree (steps, max cols, max S-rows, max reducers, max nnz):',{d:(len(v),max(i['cols'] for i in v),max(i['s_rows'] for i in v),max(i['reducers'] for i in v),max(i['nnz'] for i in v)) for d,v in per.items()})
