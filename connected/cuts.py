"""Exhaustive boundary measurements and a finite probability certificate."""
from itertools import combinations,product
from math import comb,log2,isqrt
from collections import Counter
from rolling import Curve,Joint,Rolling,normalized
from random import Random


def masks(B,k):
    for I in combinations(range(B),k):
        yield sum(1<<i for i in I)


def partial(W,r):
    sums=[0]
    for w in W:
        sums += [(x+w)%r for x in sums]
    return sums


def cut_sizes(W,r,t):
    # Full cut lattice, without fixing the order or choosing the split first.
    B=len(W)
    allbits=(1<<B)-1
    images=[None]*(1<<B)
    images[0]={0}
    for m in range(1,allbits+1):
        low=m&-m
        s=images[m^low]
        x=W[low.bit_length()-1]
        images[m]=s|{(i+x)%r for i in s}
    live=[sum((t-z)%r in images[allbits^m] for z in s) for m,s in enumerate(images)]
    return images,live


def independent_cut_check(W,r,t):
    B=len(W)
    images,live=cut_sizes(W,r,t)
    sums=partial(W,r)
    rows=[z for z,x in enumerate(sums) if x==t]
    # Every viable partial sum defines a distinct nonempty residual function.
    for I in range(1<<B):
        residuals={a:set() for a in range(1<<B) if a&I==a}
        for x in rows:
            residuals[x&I].add(x^ (x&I))
        unique={tuple(sorted(x)) for x in residuals.values() if x}
        assert len(unique)==live[I]
        assert all(not (set(x)&set(y)) for x,y in combinations(unique,2))
        assert images[I]=={sums[x] for x in residuals}


def exhaustive():
    for r,B in ((3,4),(5,3)):
        count=0
        for W in product(range(r),repeat=B):
            for t in range(r):
                independent_cut_check(W,r,t)
                count+=1<<B
        print('residual checks',r,B,count)


def best_order(W,r,t):
    images,live=cut_sizes(W,r,t)
    # Forward + backward insertion count for every full order by subset DP.
    B=len(W)
    allbits=(1<<B)-1
    costs=[0]*(1<<B)
    for i in range(1,1<<B):
        costs[i]=min(costs[i^(1<<j)]+len(images[i^(1<<j)]) for j in range(B) if i>>j&1)
    k=B//2
    sizes=list(masks(B,k))
    return (min(costs[i]+costs[allbits^i] for i in sizes),
            min(len(images[i]) for i in sizes),max(len(images[i]) for i in sizes),
            min(live[i] for i in sizes),max(live[i] for i in sizes))


def adaptive(E,trials):
    B=E.r.bit_length()
    rng=Random(729+E.r)
    indices={p:i for i,p in enumerate(E.points)}
    obs=[]
    for j in range(trials):
        seeds=[(rng.choice(E.points),rng.choice(E.points)) for _ in range((B+1)//2)]
        net=Joint(E,seeds,(2 if B%2 else 1,)+(2,)*(B//2))
        W,t=normalized(net)
        a=best_order([indices[w] for w in W],E.r,indices[t])
        flat=Rolling(net)
        assert a[0]<=flat.probes
        obs.append((flat.probes,*a))
    print('all orders p',E.p,'trials',trials,'B',B,'mean fixed, best, min/max half, min/max live',
          *(round(sum(x)/trials,4) for x in zip(*obs)))


def probabilities():
    for B in (128,256,512,1024,4096):
        # Conservative r lower bound 2^(B-1). Uniform over all half sets.
        k=(B+1)//2
        rank=6
        log_rank=log2(comb(B,k))+rank*(k*log2(3)-B+1)
        d=B//8
        log_sparse=log2(sum(comb(B,i)*2**i for i in range(1,d+1)))-B+1
        print('B',B,'log2 rank fail',round(log_rank,3),'sparse fail',round(log_sparse,3),
              'lost fraction bound',f'{(3**(rank-1)-1)/2**(d+1):.4g}')


if __name__=='__main__':
    exhaustive()
    adaptive(Curve(1279,3,8,1291),24)
    adaptive(Curve(2017,3,2,2027),24)
    probabilities()
