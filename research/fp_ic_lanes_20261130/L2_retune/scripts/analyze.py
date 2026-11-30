#!/usr/bin/env python3
"""Model + analysis + figure for L2 re-tune. [pcc:unverified]"""
import json,math,statistics as st,collections,os,random
HERE=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(HERE,'..')
n=2147446831
def Qm(B,margin=1.05):
    y=16*math.comb(B,4)/n; return max(1,math.ceil(margin*B/y))
def model(B,margin=1.05):
    q=Qm(B,margin); return 2*B*B+q*4*math.comb(B,2),q
def model_exact(B,margin=1.05):  # table 2B(B-1)=4C(B,2) entries, probes 4C(B,2) per query
    q=Qm(B,margin); return 4*math.comb(B,2)*(1+q),q
# --- model check vs ledger
chk={}
for B in (677,1200):
    t,q=model(B); chk[B]=dict(total=t,Q=q,y=16*math.comb(B,4)/n)
best=min(range(300,2500),key=lambda B:model(B)[0])
cont=min(range(300,2500),key=lambda B:model(B,1.05)[0]) 
recs=[json.loads(l) for l in open(os.path.join(R,'raw/ic_records.jsonl'))]
rho=[json.loads(l) for l in open(os.path.join(R,'raw/rho_records.jsonl'))]
assert all(r['verified'] for r in recs) and all(r['verified'] for r in rho)
arms=['b677','b677_aa','g677','g900','g1000','g1100','g1150','g1180','g1200','g1400','h1200']
cell={(r['arm'],r['target_idx'],r['rep']):r for r in recs}
cells=sorted({(r['target_idx'],r['rep']) for r in recs})
def col(arm,key): return [cell[(arm,k,rp)][key] for k,rp in cells]
S={}
for arm in arms:
    ga=col(arm,'group_additions'); q=col(arm,'queries'); cpu=col(arm,'cpu_s')
    ratio=[a/b for a,b in zip(ga,col('b677','group_additions'))]
    S[arm]=dict(B=cell[(arm,0,0)]['B'],FB=cell[(arm,0,0)]['FB'],n=len(ga),
      add_median=st.median(ga),add_mean=st.mean(ga),add_min=min(ga),add_max=max(ga),add_sd=st.pstdev(ga),
      q_median=st.median(q),q_min=min(q),q_max=max(q),q_hist=dict(collections.Counter(q)),
      ratio_to_b677_median=st.median(ratio),ratio_min=min(ratio),ratio_max=max(ratio),
      ratio_q25=sorted(ratio)[len(ratio)//4],ratio_q75=sorted(ratio)[3*len(ratio)//4],
      cpu_median=st.median(cpu),cpu_min=min(cpu),cpu_max=max(cpu),
      wall_median=st.median(col(arm,'proc_wall_ms')),
      probe_median=st.median(col(arm,'probe_additions')),
      fpmul_median=st.median(col(arm,'fp_mult')),
      rank_rows_median=st.median(col(arm,'rank_rows')),rows_median=st.median(col(arm,'relation_rows')),
      graph_ms_median=st.median(col(arm,'graph_ms_sum')),dense_f3_3=cell[(arm,0,0)]['dense_rank_f3_over_3'],
      model=model(S_B)[0] if (S_B:=cell[(arm,0,0)]['B']) else None, model_Q=model(S_B)[1],
      model_ratio_to_677=model(S_B)[0]/model(677)[0])
# bootstrap ratio of means (additions) over cells for CI
random.seed(20261130)
def boot(arm,ref='b677',N=4000):
    a=col(arm,'group_additions'); b=col(ref,'group_additions'); m=len(a); out=[]
    for _ in range(N):
        idx=[random.randrange(m) for _ in range(m)]
        out.append(sum(a[i] for i in idx)/sum(b[i] for i in idx))
    out.sort(); return out[int(.025*N)],out[int(.975*N)]
for arm in arms:
    S[arm]['ratio_of_means']=st.mean(col(arm,'group_additions'))/st.mean(col('b677','group_additions'))
    S[arm]['ratio_of_means_ci95']=boot(arm)
# A/A
KEYS=('group_additions','queries','probe_additions','fp_mult','fp_inv','relation_rows','rank_rows','lp_rank','fb_rank','classes')
aa=[all(cell[('b677_aa',k,rp)][x]==cell[('b677',k,rp)][x] for x in KEYS) for k,rp in cells]
aa_cpu=[cell[('b677_aa',k,rp)]['cpu_s']/cell[('b677',k,rp)]['cpu_s'] for k,rp in cells]
rho_med_all=st.median(r['group_adds'] for r in rho)
rho_by_t={k:st.median(r['group_adds'] for r in rho if r['target_idx']==k) for k in range(11)}
rho_tm=st.mean(rho_by_t.values())
# per-target gap: median over reps of IC adds vs that target's median rho
gap={}
for arm in arms:
    per=[st.median([cell[(arm,k,rp)]['group_additions'] for rp in range(3)])/rho_by_t[k] for k in range(11)]
    gap[arm]=dict(median_over_targets=st.median(per),min=min(per),max=max(per),
                  pooled=st.mean(col(arm,'group_additions'))/rho_med_all)
res=dict(model_check=chk,model_argmin_B=best,summary=S,aa_identical_all=all(aa),aa_cpu_ratio_median=st.median(aa_cpu),
  aa_cpu_ratio_min=min(aa_cpu),aa_cpu_ratio_max=max(aa_cpu),rho_median_all=rho_med_all,rho_mean_of_target_medians=rho_tm,
  rho_by_target=rho_by_t,rho_range=[min(r['group_adds'] for r in rho),max(r['group_adds'] for r in rho)],
  rho_ledger_single=45177,gap_to_rho=gap,n_cells=len(cells),n_targets=11,n_reps=3,
  model_curve=[(B,*model(B)) for B in range(500,2001,50)])
json.dump(res,open(os.path.join(R,'raw/analysis.json'),'w'),indent=1,default=str)
# per-B model with exact Q table for B grid
for arm in ['b677','g900','g1000','g1100','g1150','g1180','g1200','g1400']:
    s=S[arm]; print(arm,s['B'],'med',s['add_median'],'mean',round(s['add_mean']),'range',s['add_min'],s['add_max'],'Q',s['q_hist'],'modelQ',s['model_Q'],'model',s['model'],'ratio med',round(s['ratio_to_b677_median'],3),'[%.3f,%.3f]'%(s['ratio_min'],s['ratio_max']),'ROM %.3f'%s['ratio_of_means'],tuple(round(x,3) for x in s['ratio_of_means_ci95']),'cpu med %.3f'%s['cpu_median'])
for arm in ['b677_aa','g677','h1200']:
    s=S[arm];print(arm,s['add_median'],s['add_mean'],s['q_hist'],round(s['ratio_of_means'],3),round(s['cpu_median'],3))
print('model',chk,'argmin',best,'AA identical',all(aa),'aa cpu ratio',st.median(aa_cpu),min(aa_cpu),max(aa_cpu))
print('rho med',rho_med_all,'range',res['rho_range'],'tmeans',rho_tm)
for a,g in gap.items(): print(a,{k:round(v) for k,v in g.items()})
print([ (B,model(B)) for B in (677,900,1000,1100,1200,1400)])
stg={}
for arm in arms:
    keys=cell[(arm,0,0)]['stage_us'].keys()
    stg[arm]={k:st.median(cell[(arm,kk,rp)]['stage_us'][k] for kk,rp in cells) for k in keys}
res['stage_us_median']=stg; json.dump(res,open(os.path.join(R,'raw/analysis.json'),'w'),indent=1,default=str)
for arm in ['b677','g900','g1200','g1400','h1200']: print(arm,{k:round(v/1000,1) for k,v in stg[arm].items() if v>2000})
# figure
GA=['g677','g900','g1000','g1100','g1150','g1180','g1200','g1400']
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,axs=plt.subplots(1,2,figsize=(13,5),dpi=150)
import random as rr; rr.seed(1)
Bs=list(range(500,1801,2))
for ax,logy in zip(axs,(False,True)):
    ax.plot(Bs,[model(B)[0]/1e6 for B in Bs],color='#1f77b4',lw=1.2,label='model 2B²+Q·4C(B,2), 5% margin, integer Q')
    for a_ in GA:
        v=[x/1e6 for x in col(a_,'group_additions')]; B=S[a_]['B']
        ax.scatter([B+rr.uniform(-10,10) for _ in v],v,s=8,alpha=.3,color='#ff7f0e')
    ax.plot([S[a_]['B'] for a_ in GA],[S[a_]['add_median']/1e6 for a_ in GA],'o-',color='#d62728',ms=5,lw=1,label='measured median (33 cells each)')
    ax.scatter([677],[S['b677']['add_median']/1e6],marker='s',color='k',zorder=5,label='frozen B677 median')
    ax.scatter([1200],[S['h1200']['add_median']/1e6],marker='^',color='purple',zorder=5,label='exploratory FB509+LP691 (B=1200)')
    ax.axhline(rho_med_all/1e6,color='#2ca02c',ls='--',label=f'matched rho median {rho_med_all:,.0f} adds (88 runs)')
    ax.set_xlabel('B = FB + 168 LP'); ax.grid(alpha=.3,which='both')
    if logy: ax.set_yscale('log'); ax.set_title('log scale: gap to rho')
    else: ax.set_ylim(7,15); ax.set_xlim(550,1500); ax.set_title('linear zoom: model vs measured')
axs[0].set_ylabel('counted group additions (millions)'); axs[0].legend(fontsize=7)
fig.suptitle('Prime31 four-point pipeline: additions vs B, 1 thread [pcc:unverified]')
fig.tight_layout(); fig.savefig(os.path.join(R,'fig_additions_vs_B.png')); fig.savefig(os.path.join(R,'fig_additions_vs_B.svg'))
