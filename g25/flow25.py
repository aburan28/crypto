"""Signed residual fibers, exact two-input probabilities and finite cut bounds."""
from itertools import combinations,product
from collections import Counter
from fractions import Fraction as Q
from math import prod,log2
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g23'))
from graph23 import lift,components


def small():
    # Four-cycle. Incident variables at vertex i are x[i-1] and x[i].
    # Independent enumeration of every edge assignment before selection.
    r,w=7,3
    t=(2,4,3,1)
    assert (t[0]-t[1]+t[2]-t[3])%r==0
    eps=(1,-1,1,-1)
    def signed(z):
        return sum(a*b for a,b in zip(eps,z))
    counts=Counter(signed(z) for z in product(range(-1,2),repeat=4))
    W=3
    C=counts[0]
    assert C==max(counts.values()) and C*4>=W**3
    flows=[]
    demand=Counter()
    for x in product(range(r),repeat=4):
        d=tuple((t[i]-x[i-1]-x[i]+3)%r-3 for i in range(4))
        if max(map(abs,d))>1:
            continue
        if signed(d):
            continue
        flows.append(x)
        demand[d]+=1
    assert len(demand)==C and set(demand.values())=={r}
    edges=[(i,(i+1)%4) for i in range(4)]
    worst,terms=[],Q(0)
    for j in range(1,5):
        ratio=Q(0)
        for J in combinations(range(4),j):
            c=components(4,edges,set(J))
            hist=Counter(tuple(x[k] for k in J) for x in flows)
            bound=W**(4-c)*r**(4-j-4+c)
            assert max(hist.values())<=bound
            ratio=max(ratio,Q(max(hist.values()),bound))
            terms+=Q(r,W)**(c-1)/Q(w)**j
        worst.append(str(ratio))
    print('cycle residuals flows maximum fiber fractions',C,len(flows),worst)
    # An adverse arithmetic code. Use the weighted support of each affine
    # seed population to integrate over all four independently sampled pools.
    pop=Counter(sum(1<<x for x in range(r) if (a*x+b)%r<w)
                for a in range(1,r) for b in range(r))
    contains={x:[mask for mask in pop if mask>>x&1] for x in range(r)}
    seen=Counter()
    for x in flows:
        seen.update(product(*(contains[k] for k in x)))
    den=(r*(r-1))**4
    z1=z2=hit=0
    for code,value in seen.items():
        wt=prod(pop[v] for v in code)
        z1+=wt*value
        z2+=wt*value**2
        hit+=wt
    rho=Q(w,r)
    pair=Q(w*(w-1),r*(r-1))
    oracle=Counter(sum(a==b for a,b in zip(x,y)) for x in flows for y in flows)
    assert Q(z1,den)==len(flows)*rho**4
    assert Q(z2,den)==sum(n*rho**k*pair**(4-k) for k,n in oracle.items())
    assert Q(z2*den,z1**2)-1<=4*4*terms
    print('affine seeds mean second success',den,Q(z1,den),Q(z2,den),Q(hit,den))


def cuts():
    # Every restriction of a small signed graph with six boundary ports.
    # The growing graphs in the proof are governed by the separate cut lemma.
    V,E,B=lift(3,[(x,1-x) for x in (0,1)*3])
    assert components(len(V),E,set())==1
    W=5
    ways=Counter({0:1})
    for v in V:
        ways=Counter({s:sum(ways[s-k] for k in range(-2,3))
                      for s in range(min(ways)-2,max(ways)+3)})
    assert ways[0]==max(ways.values()) and ways[0]*len(V)>=W**(len(V)-1)
    hist=Counter()
    for j in range(1,len(E)+1):
        for J in combinations(range(len(E)),j):
            c=components(len(V),E,set(J))
            assert 3*(c-1)<=2*j+len(B)
            hist[j,c]+=1
    print('signed graph V E ports residual choices nonempty deletions',
          len(V),len(E),len(B),ways[0],sum(hist.values()))


def proxies():
    # Size and variance envelopes with r upper bounded by 2^b.
    for m in (3,5,9):
        for b in (256,4096,65536):
            V=(2*b*b-1)*(m+1)
            E=(m*V-m*(m-1))//2
            delta=min(int(b**0.9),b*(m-2)//(2*m*(m-1)))
            logN=6*log2(b)+2*b/m-2*delta
            logwords=logN+log2(6*b*(E+m-1))+delta+log2(9*m)
            assert (m-1)*logN>=b-1e-8
            logratio=log2(E)-6*log2(b)
            print('proxy m bits digit_bits log2_word_envelope gap_to_old_power first_tail',
                  m,b,delta,f'{logwords:.3f}',f'{2*b/m-logwords:.3f}',
                  f'{log2(4*V)+b*(m-1)+(b+1)*logratio:.3f}')


if __name__=='__main__':
    small()
    cuts()
    proxies()
