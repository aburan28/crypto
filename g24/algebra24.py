"""Exhaust minimum useful supports, directions and small uniform experiments."""
from itertools import combinations, product, permutations
from collections import Counter
from math import prod
from fractions import Fraction as Q
from pathlib import Path
import sys
from support24 import stats,rows,lower
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g22'))
from incidence import rank


def direct(M,H,n,q,r):
    # Every coefficient vector up to normalizing its first nonzero entry.
    k=len(M)
    counts=Counter()
    span=set()
    for i in range(k):
        for v in product(range(r),repeat=k-1-i):
            a=(1,)+v
            if any(sum(x*y for x,y in zip(a,col))%r for col in zip(*M[i:])):
                continue
            p=tuple(sum(x*y for x,y in zip(a,col))%r for col in zip(*H[i:]))
            d=sum(bool(x) for x in a)
            counts[d,any(p)]+=1
            span.add(p)
    return min((d for d,u in counts if u),default=0),rank(sorted(span),r),counts


def det(A):
    # Exact integer Laplace expansion.
    if not A:
        return 1
    return sum((-1)**j*x*det([a[:j]+a[j+1:] for a in A[1:]])
               for j,x in enumerate(A[0]) if x)


def exhaustive():
    r=5
    hist=Counter()
    for image in permutations(range(r)):
        # Invert the color structure by placing permuted group points at slots.
        for q in (2,3):
            for T in combinations(range(1,r),q):
                M,H=rows(image,[c%3 for c in range(r)],T,r)
                d,g,counts=direct(M,H,r,q,r)
                h,y,up=stats(M,H,r,q,r)
                assert y==g and h==rank(M,r)
                if d:
                    assert lower(T,r)<=d<=up
                else:
                    assert not up
                hist[q,d]+=1
    print('order five all assignments q and exact minimum (0 absent)',sorted(hist.items()))
    # Larger signed incidence, with a direct subset search.
    r=7
    total=Counter()
    branching=Counter()
    for q in (2,3):
        for T in permutations(range(1,r),q):
            M,H=rows(list(range(r)),[i%3 for i in range(r)],T,r)
            k=len(M)
            h,g,up=stats(M,H,r,q,r)
            if not g:
                assert rank([a+b for a,b in zip(M,H)],r)==h
                total[q,0]+=1
                continue
            for d in range(2,up+1):
                J=next((J for J in combinations(range(k),d)
                        if rank([M[j]+H[j] for j in J],r)>rank([M[j] for j in J],r)),None)
                if J:
                    break
            assert J and d>=lower(T,r)
            A=[M[j] for j in J]
            assert rank(A,r)==d-1
            B=next([tuple(a[t] for t in I) for a in A] for I in combinations(range(r),d-1)
                   if rank([tuple(a[t] for t in I) for a in A],r)==d-1)
            u=[(-1)**j*det(B[:j]+B[j+1:]) for j in range(d)]
            assert all(x%r for x in u)
            assert max(x*x for x in u)<=3**(d-1)
            assert not any(sum(x*y for x,y in zip(u,c))%r for c in zip(*A))
            p=[sum(x*y for x,y in zip(u,c))%r for c in zip(*(H[j] for j in J))]
            assert any(p) and sum(x*y for x,y in zip(T,p))%r==0
            assert q==2 or sum(p)%r==0
            deg=[sum(bool(x) for x in col) for col in zip(*A)]
            excess=sum(k-2 for k in deg if k)
            branch=sum(k>2 for k in deg)
            assert not 1 in deg and excess>=0
            radius=min(max(min(k*x%r,-k*x%r) for x in u) for k in range(1,r))
            assert radius<=3**excess
            branching[d,branch]+=1
            total[q,d]+=1
    print('minimum length and branching columns',sorted(branching.items()))
    print('order seven distinct tags q and exact minimum (0 absent)',sorted(total.items()))


def uniform():
    # A four-row 3-uniform balanced trade on six positions. The two
    # signs in the dependence have different tag distributions.
    M=[(1,1,1,0,0,0),(0,0,0,1,1,1),(1,1,0,1,0,0),(0,0,1,0,1,1)]
    H=[(1,0,0),(1,0,0),(0,1,0),(0,0,1)]
    r=7
    assert rank(M,r)==3 and rank([a+b for a,b in zip(M,H)],r)==4
    for law in ('independent','injection'):
        sample=product(range(r),repeat=6) if law=='independent' else permutations(range(r),6)
        hits=n=0
        for v in sample:
            n+=1
            sums=[sum(x*y for x,y in zip(v,a))%r for a in M]
            hits+=int(sums[0]==sums[1])
        p=Q(hits,n*r**3)
        assert p<=Q(1,r**4)*Q(r**6,prod(range(r-5,r+1)))
        if law=='independent':
            assert p==Q(1,r**4)
        print('uniform trade',law,n,hits,p)


def triples():
    # Full hash population on three points of one arithmetic bucket.
    r=101
    w=11
    c=(1,4,7)
    hist=Counter(tuple((a*x+b)%r<w for x in c) for a in range(1,r) for b in range(r))
    pr=Q(hist[True,True,True],r*(r-1))
    pair=Q(sum(v for (x,y,z),v in hist.items() if x and y),r*(r-1))
    assert pair==Q(w*(w-1),r*(r-1)) and pr>Q(w,r)**3
    print('joint pair triple triple_inflation',pair,pr,pr/Q(w,r)**3)


if __name__=='__main__':
    exhaustive()
    uniform()
    triples()
