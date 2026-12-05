import json,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S=json.load(open('a_f4_n16/steps.json'))
fig,ax=plt.subplots(1,3,figsize=(15,4.3))
# panel 1: degree vs N
a=ax[0]
x2={'kummer':{8:6,12:7},'isogeny':{8:6,12:7}}
cols={'kummer':'#1f77b4','isogeny':'#d95f02'}
for k,off in (('kummer',-0.15),('isogeny',0.15)):
    xs=sorted(x2[k]); a.plot([n+off for n in xs],[x2[k][n] for n in xs],'o-',color=cols[k],label=f'{k}: D (completed, X2/L4 identical)')
    st=S.get(f'{k}-m4-t4',{}).get('steps',[]); 
    if st:
        dm=max(s['degree'] for s in st); a.plot([16+off],[dm],'v',color=cols[k],mfc='none',ms=11,label=f'{k} N=16: max step degree completed ({dm}), killed at 5 GiB')
a.set_xlabel('N = 4t'); a.set_ylabel('solving degree D (m=4, p=2013265921)'); a.set_xticks([8,12,16]); a.set_title('F4 degree vs N [pcc:unverified]'); a.legend(fontsize=7); a.set_ylim(4,9)
# panel 2: cols per step
a=ax[1]
for n,r in S.items():
    if '-t1' in n or '-t2' in n: continue
    s=r['steps']; ls='-' if 'kummer' in n else '--'
    a.semilogy([x['step'] for x in s],[x['cols'] for x in s],ls,marker='.',label=n)
a.set_xlabel('F4 step'); a.set_ylabel('matrix columns'); a.set_title('matrix columns per step'); a.legend(fontsize=7)
a=ax[2]
for n,r in S.items():
    if '-t1' in n or '-t2' in n: continue
    s=r['steps']; ls='-' if 'kummer' in n else '--'
    a.semilogy([x['step'] for x in s],[x['nnz'] for x in s],ls,marker='.',label=n)
a.set_xlabel('F4 step'); a.set_ylabel('matrix nnz'); a.set_title('matrix nonzeros per step'); a.legend(fontsize=7)
plt.tight_layout(); plt.savefig('fig_f4_degree_vs_N.svg'); plt.savefig('fig_f4_degree_vs_N.png',dpi=130)
# figure b
import csv
rows=list(csv.DictReader(open('b_flint/table.csv')))
fig,a=plt.subplots(figsize=(6,4))
for p,c in (('2147483647','#1f77b4'),('2305843009213693951','#d95f02')):
    r=[x for x in rows if x['p']==p]; d=[int(x['d']) for x in r]
    a.loglog(d,[float(x['base_median_s']) for x in r],'o-',color=c,label=f'baseline p={p}'); a.loglog(d,[float(x['flint_median_s']) for x in r],'s--',color=c,label=f'FLINT p={p}')
a.set_xlabel('degree d'); a.set_ylabel('median wall per all-roots call (s)'); a.legend(fontsize=7); a.set_title('Root-finder: FLINT vs baseline [pcc:unverified]')
plt.tight_layout(); plt.savefig('fig_flint_vs_baseline.svg'); plt.savefig('fig_flint_vs_baseline.png',dpi=130)
