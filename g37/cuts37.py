"""Cuts unrelated to the addition tree and initial scalar moments on affine slots."""
from itertools import product,combinations
from functools import lru_cache
from random import Random
import numpy as np
from projective37 import lift_grid,add,affine_point,power,fixture
from rank37 import rank
from hankel37 import moments,eliminate
from panel30 import key,draw,nextprime


@lru_cache(None)
def trees(n):
    if n==1:
        return (None,)
    return tuple((x,y) for a in range(1,n) for x,y in product(trees(a),trees(n-a)))


def edges(t,i=0):
    if t is None:
        return [(i,i+1)]
    left=edges(t[0],i)
    right=edges(t[1],left[-1][1])
    return left+right+[(i,right[-1][1])]


def partitions():
    tests=0
    for n in range(3,9):
        for t in trees(n):
            lo,hi=next((a,b) for a,b in edges(t) if n<=3*(b-a)<=2*n)
            inside=set(range(lo,hi))
            outside=set(range(n))-inside
            for size in range((n+2)//3,2*n//3+1):
                for A in combinations(range(n),size):
                    S=set(A)
                    assert 6*max(min(len(inside&S),len(outside-S)),min(len(inside-S),len(outside&S)))>=n
                    tests+=1
    print('tree and cut pairs',tests)


def panel(start):
    E=fixture(start,a=59)
    p=E.p
    rng=Random(3710000+p)
    P=nextprime(2*p+1)
    code={key(E,x):x for x in E.points}
    entries=[]
    slots=[]
    # Condition on size four for this diagnostic only. Retain a first-slot
    # affine mask of width floor(P/2) on a larger first pool.
    for j in range(6):
        while True:
            pool=list(draw(E,P,code,rng,16 if j==0 else 8))
            if not j:
                a,b=rng.randrange(1,P),rng.randrange(P)
                pool=[v for v in pool if (a*v[1]+b)%P<P//2]
            if len(pool)==4:
                break
        k=len(entries)
        entries.extend(pool)
        slots.append(range(k,k+4))
    u=E.points[17]
    grid=lift_grid(E,entries,slots)
    Z=add(grid,affine_point(E.neg(u)),p,E.a,E.c)[2]
    cases=[s for s in combinations(range(6),3) if 0 in s]
    print('p a c r cut_count',p,E.a,E.c,E.r,len(cases))
    for e in (1,2,4,8,16,p-1):
        mat=power(Z,e,p)
        if e==p-1:
            mat=1-mat
        R=[rank(mat.transpose(s+tuple(j for j in range(6) if j not in s)).reshape(64,64),p)
           for s in cases]
        print('exponent (indicator last) min max',e,min(R),max(R))
    weights=[{},{}]
    for idx,I in enumerate(product(*slots)):
        V=u
        for i in I:
            V=E.plus(V,E.neg(entries[i][0]))
        assert (V is None)==bool(mat.flat[idx])
        if V is not None:
            for A,w in zip(weights,(1,entries[I[0]][1])):
                A[V[0]]=(A.get(V[0],0)+w)%p
    centers=[q for q in range(p) if pow((q**3+E.a*q+E.c)%p,(p-1)//2,p)==p-1]
    for A in weights:
        A={x:w for x,w in A.items() if w}
        D=12
        assert D<=len(A)<=p-D+1
        # Leading Hankel ranks on every permitted center. All terms in each
        # sequence are summed before the scalar rank calculation.
        ranks=[]
        for q in centers:
            s=moments(q,p,A,2*D-1)
            ranks.append(eliminate([s[i:i+D] for i in range(D)],p)[0])
        print('p support centers Hankel_size min max deficient',p,len(A),len(centers),D,
              min(ranks),max(ranks),sum(k<D for k in ranks))
    E.plus.cache_clear()


if __name__=='__main__':
    partitions()
    panel(601)
    panel(947)
