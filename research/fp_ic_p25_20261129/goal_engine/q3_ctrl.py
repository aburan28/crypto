# negative control: replace the group law by a random function on pairs (no arithmetic structure), same collision enumeration
import random, math, sys
sys.argv=['x']
from q3_toy import *
rng=random.Random(7)
p=prime34(20_000_000); X=1500
a,b=670,16798
pts=factor_base(a,b,p,X)
from collections import defaultdict
S=defaultdict(list)
n=len(pts)
# random hash of the unordered pair of signed points, but consistent with negation symmetry (key up to pair-negation not imposed)
for i in range(n):
    for j in range(i+1,n):
        if pts[i][0]==pts[j][0]: continue
        S[rng.randrange(p)].append((i,j))
rel=relations(pts,S)
xs=sorted({q[0] for q in pts})
def stats(t1,t2):
    (x1,x2),(x3,x4)=t1,t2
    return {"s":x1+x2-x3-x4,"pr":x1*x2-x3*x4,"sq":x1*x1+x2*x2-x3*x3-x4*x4,"sum":x1+x2+x3+x4}
null=[stats(*[tuple(sorted(v)) for v in (rng.sample(xs,2),rng.sample(xs,2))]) for _ in range(200000)]
nul2=[]
for _ in range(200000):
    i,j,k,l=rng.sample(xs,4); nul2.append(stats(tuple(sorted((i,j))),tuple(sorted((k,l)))))
rs=[stats(*r) for r in rel]
for nm,nn in (("null=two disjoint random pairs",null),("null=4 distinct x",nul2)):
  out=[]
  for name in ("s","pr","sq","sum"):
    zm=max(z_of_chi(*chi2_mod([r[name] for r in rs],[x[name] for x in nn],q)) for q in (2,3,4,5,7,8,9,11,13,16))
    out.append(f"{name}:{zm:+.2f}")
  print("random-hash control n=%d"%len(rel),nm," ".join(out))
