"""Finite incidence graphs and cut checks, with no group coordinate search."""
from itertools import combinations, product


def lift(m, match):
    # Each color (j,k) is a bijection from + centers to - centers.
    # Delete the last + star. Base leaf signs oppose their centers.
    n = len(match[0])
    assert len(match)==m*(m-1) and all(sorted(p)==list(range(n)) for p in match)
    vertices = [(side,i,j) for side in (0,1) for i in range(n-side) for j in range(m+1)]
    ids = {v:i for i,v in enumerate(vertices)}
    # side 0 has a negative center (j=m) with positive leaves.
    edges = []
    for h,(side,i,j) in enumerate(vertices):
        if j<m:
            edges.append((h,ids[side,i,m],j,0))
    ports = []
    for j,k in product(range(m),range(1,m)):
        p=match[j*(m-1)+k-1]
        for i in range(n-1):
            edges.append((ids[1,i,j],ids[0,p[i],j],j,k))
        ports.append((ids[0,p[-1],j],j,k))
    # At every node, each incident port is a distinct weight position.
    slots = [[] for v in vertices]
    for u,v,j,k in edges:
        slots[u].append(k)
        slots[v].append(j if k==0 else k)
    for u,j,k in ports:
        slots[u].append(k)
    assert all(sorted(z)==list(range(m)) for z in slots)
    return vertices,edges,ports


def signs(V,a,w,r):
    m = len(a)
    scales=[]
    for side,i,j in V:
        scale = 1 if j==m else w[j]*pow(a[0],-1,r)
        scales.append(scale*(1 if (side==0)==(j<m) else -1)%r)
    return scales


def components(n,edges,deleted):
    par = list(range(n))

    def root(x):
        while x!=par[x]:
            par[x]=par[par[x]]
            x=par[x]
        return x

    for i,(u,v,*_) in enumerate(edges):
        if i not in deleted:
            par[root(u)] = root(v)
    return len({root(i) for i in range(n)})


def spectrum(V,E,B):
    n=len(V)
    out=[]
    for h in range(len(E)+1):
        out.append(max(components(n,E,set(J))-1 for J in combinations(range(len(E)),h)))
    augmented=E+[(u,n) for u,j,k in B]
    assert all(components(n+1,augmented,set(J))==1 for J in combinations(range(len(augmented)),2))
    return out


def check():
    # All 64 two-star covers for triples. The finite graphs are smaller
    # than the existence proof's lifts, with possible parallel edges.
    good={}
    for bits in product(range(2),repeat=6):
        V,E,B=lift(3,[(x,1-x) for x in bits])
        if components(len(V),E,set())!=1:
            continue
        if not all(components(len(V),E,{i})==1 for i in range(len(E))):
            continue
        aug=E+[(u,len(V)) for u,j,k in B]
        if any(components(len(V)+1,aug,set(J))>1 for J in combinations(range(len(aug)),2)):
            continue
        good[bits]=V,E,B
    print('two-star covers eligible',len(good))
    V,E,B=good[(0,1)*3]
    print('vertices edges boundary',len(V),len(E),len(B))
    from fractions import Fraction as Q
    worst=spectrum(V,E,B)
    print('max components minus one by deletions',worst)
    print('threshold exponent',max(Q(v,h) for h,v in enumerate(worst) if h))
    # Check all small cuts in a simple quotient on seven stars.
    match=[[(i+j)%7 for i in range(7)] for j in range(6)]
    V,E,B=lift(3,match)
    assert len({p[0] for p in B})==6
    cut2=[]
    for J in combinations(range(len(E)),2):
        if components(len(V),E,set(J))>1:
            cut2.append(J)
    assert len(cut2)==len(B)
    for h in (1,2,3):
        assert all(3*(components(len(V),E,set(J))-1)<=2*h for J in combinations(range(len(E)),h))
    print('seven-star vertices edges cut_pairs',len(V),len(E),len(cut2))


if __name__=='__main__':
    check()
