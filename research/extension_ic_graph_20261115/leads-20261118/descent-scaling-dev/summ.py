import json,glob,math,statistics as st
R=[json.loads(l) for f in sorted(glob.glob('/tmp/claude-0/-home-user/53beab17-35e6-5dd9-bf91-c8753a71ee81/scratchpad/descent-dev/rows-*.jsonl')) for l in open(f)]
out=[]
for p in (383,661,1009,1511):
    rs=[r for r in R if r['p']==p]; ok=[r for r in rs if r.get('base_C')]
    def m(k): v=[r[k] for r in ok]; return st.mean(v),min(v),max(v)
    b=int(math.log2(p))+1
    row={'p':p,'b':b,'n':len(rs),'ok':len(ok),'rank':st.mean(r['rank'] for r in ok)}
    for a in ('base','l1c1'):
        row[a+'_resid']=m(a+'_processed'); row[a+'_C']=m(a+'_C')
        row[a+'_C_per_resid']=sum(r[a+'_C'] for r in ok)/sum(r[a+'_processed'] for r in ok)
        row[a+'_fmul_per_resid']=sum(r[a+'_fmul'] for r in ok)/sum(r[a+'_processed'] for r in ok)
    row['l1c1_learn_share']=sum(r['l1c1_learn'] for r in ok)/sum(r['l1c1_C'] for r in ok)
    row['prep_descent']=m('prep_descent'); row['prep_relations']=m('prep_relations'); row['prep_la']=m('prep_la')
    out.append(row)
for r in out:
    print(r['p'],'b=%d n=%d ok=%d rank=%.0f'%(r['b'],r['n'],r['ok'],r['rank']))
    for a in ('base','l1c1'):
        print('  %s resid mean %.0f [%d-%d]  C mean %.3g [%.3g-%.3g]  C/resid %.4g  fmul/resid %.4g'%((a,)+r[a+'_resid']+r[a+'_C']+(r[a+'_C_per_resid'],r[a+'_fmul_per_resid'])))
    print('  l1c1 learning-bound share %.3f; prep descent %.3g, relations %.3g, LA %.3g'%(r['l1c1_learn_share'],r['prep_descent'][0],r['prep_relations'][0],r['prep_la'][0]))
# exponents in l (l ~ p^6/4): slope of ln mean on ln p, /6
P=[r['p'] for r in out]
def sl(k,idx=0):
    xs=[math.log(p) for p in P]; ys=[math.log(r[k][idx] if isinstance(r[k],tuple) else r[k]) for r in out]
    mx,my=st.mean(xs),st.mean(ys); return sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)/6
for k in ('base_C','l1c1_C','base_resid','l1c1_resid','base_C_per_resid','l1c1_C_per_resid','base_fmul_per_resid','l1c1_fmul_per_resid','prep_relations','prep_la'):
    print('alpha_l(%s) = %.3f'%(k,sl(k)))
