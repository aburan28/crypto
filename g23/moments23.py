"""Exact second moments using both hash populations and shared flow edges."""
from itertools import combinations, product
from fractions import Fraction as Q
from collections import Counter
from math import factorial, comb, prod
from graph23 import components


def oracle(triple):
    # K4 with directed edge order 01 02 12 03 13 23.
    r,H,K,w=11,17,8,8
    codes=[(5*i+3)%11 for i in range(r)]
    if triple:
        K=7
        codes[codes.index(10)]=14
    colors=[z%K for z in codes]
    assert max(Counter(colors).values())==2+int(triple)
    V=4
    E=[(0,1),(0,2),(1,2),(0,3),(1,3),(2,3)]
    demands=(1,2,3,5)
    flows=[]
    for x,y,z in product(range(r),repeat=3):
        v=(x,y,z,(1-x-y)%r,(2+x-z)%r,(3+y+z)%r)
        assert -sum(v[3:])%r==demands[-1]
        if len({colors[i] for i in v})==len(E):
            flows.append(v)
    assert flows
    vals={0:1}
    for k in range(K):
        slot=[i for i,c in enumerate(colors) if c==k]
        masses=Counter(sum(1<<i for i in slot if (a*codes[i]+b)%H<w)
                       for a in range(1,H) for b in range(H))
        vals={s|z:m*t for s,m in vals.items() for z,t in masses.items()}
    total=(H*(H-1))**K
    assert sum(vals.values())==total
    masks=[sum(1<<i for i in v) for v in flows]
    hist=Counter()
    for s,count in vals.items():
        hist[sum(s&z==z for z in masks)]+=count
    EX=sum(Q(n*count,total) for n,count in hist.items())
    EX2=sum(Q(n*n*count,total) for n,count in hist.items())
    rho,pair=Q(w,H),Q(w*(w-1),H*(H-1))
    assert EX==len(flows)*rho**6
    pairs=0
    same,cross=Counter(),Counter()
    for u,v in product(flows,repeat=2):
        union=set(u)|set(v)
        freq=Counter(colors[i] for i in union)
        assert max(freq.values())<=2
        p=prod(rho if z==1 else pair for z in freq.values())
        assert p<=rho**len(union)
        pairs+=p
        j=len(set(u)&set(v))
        (same if j==sum(a==b for a,b in zip(u,v)) else cross)[j]+=1
    assert EX2==pairs and sum(cross.values())>0
    # Directly compare the extremal fiber sizes on edge restrictions.
    full=[(x,y,z,(1-x-y)%r,(2+x-z)%r,(3+y+z)%r) for x,y,z in product(range(r),repeat=3)]
    bound=0
    for j in range(1,7):
        for J in combinations(range(6),j):
            c=components(V,E,set(J))
            hist2=Counter(tuple(v[i] for i in J) for v in full)
            assert set(hist2.values())=={r**(6-j-V+c)}
            bound += Q(comb(6,j)*factorial(j)*r**(c-1),1)/(r*rho)**j
    assert EX2-EX**2 <= (len(full)*rho**6)**2*bound
    print('seed arrays sets admissible_flows',total,len(vals),len(flows))
    print('EX EX2 zero_mass',EX,EX2,Q(hist[0],total))
    print('aligned and cross matches',sorted(same.items()),sorted(cross.items()))


if __name__=='__main__':
    oracle(False)
    oracle(True)
