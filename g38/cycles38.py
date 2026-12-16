"""Exhaustive small incidence tests and two explicit unit-row rectangles."""
from itertools import product,combinations
from collections import Counter
from random import Random


def rank(rows,p):
    piv={}
    for row in rows:
        v=[x%p for x in row]
        for i,x in enumerate(v):
            if not x:
                continue
            if i not in piv:
                piv[i]=[a*pow(x,-1,p)%p for a in v]
                break
            v[:]=[(a-x*b)%p for a,b in zip(v,piv[i])]
    return len(piv)


def rectangle(step):
    p=1009
    rng=Random(38038+step)
    pad=[3,5,7]
    Y=77
    half=[111,141,221,271,351,351+step,461,461+step]
    X=[(v-Y-sum(pad))%p for v in half]
    base=(sum(X[:4])+X[4]+X[6])%p
    T=[base,(base+(step or 1))%p,(base+2*(step or 1))%p]
    Z=[(base-v)%p for v in half]
    labels=dict(enumerate(pad+[Y]+X+Z))
    rows=[]
    poolsets=[set() for _ in range(10)]
    for i,v in enumerate(half+[(base-Y)%p]):
        z=12+i if i<8 else 3
        h=5*(i%2)
        while True:
            H=rng.sample(range(p),4)
            H.append((v-sum(H))%p)
            if len(set(H+[labels[z]]))==6 and not set(H).intersection(labels.values()):
                break
        ids=list(range(len(labels),len(labels)+5))
        labels.update(zip(ids,H))
        for k,l in enumerate(ids):
            poolsets[k+h].add(l)
        if i<8:
            rows.append(([4+i,3,z,0,1,2],0))
        rows.append(([z,*ids],0))
    assert all(poolsets)
    for a,b in product(range(2),repeat=2):
        rows.append(([4,5,6,7,8+a,10+b],a+b if step else 0))
    n=len(labels)
    M=[]
    for I,i in rows:
        assert len(I)==len({labels[k] for k in I})==6
        assert sum(labels[k] for k in I)%p==T[i]
        M.append([int(k in I) for k in range(n)]+[int(k==i) for k in range(3)])
    a=rank([v[:n] for v in M],p)
    g=rank(M,p)-a
    alt=[sum(c*t for c,t in zip([1,-1,-1,1],col))%p for col in zip(*M[-4:])]
    assert not any(alt[:n]) and alt[n:]==([1,p-2,1] if step else [0]*3)
    assert g==bool(step)
    for drop in range(4):
        smaller=M[:len(M)-4+drop]+M[len(M)-3+drop:]
        assert rank(smaller,p)==rank([v[:n] for v in smaller],p)
    print('rectangle step targets literal point_rank g alternating_tag',step,T,len(rows),a,g,alt[n:])


def obstruction():
    # Every assignment of one of two latent indices and two tags on K2,2.
    p=3
    labels=list(product(range(2),repeat=2))
    sets=list(product(range(p),repeat=4))
    B=[(1-i,i,1-j,j) for i,j in labels]
    closure={tuple(sum(x*y for x,y in zip(row,z))%p for row in B) for z in sets}
    assert len(closure)==p**3
    hist=Counter()
    for records in product(labels,repeat=4):
        F=[(1-a,a,t-1,-t) for a,t in records]
        delta=rank([b+f for b,f in zip(B,F)],p)-rank(B,p)
        alt=[(a-b-c+d)%p for a,b,c,d in zip(*F)]
        assert delta==int(any(alt))
        hits=0
        for x in sets:
            u=tuple(-sum(c*y for c,y in zip(row,x))%p for row in F)
            hits+=u in closure
            if u in closure:
                assert not sum(c*y for c,y in zip(alt,x))%p
        assert hits==p**(4-delta)
        hist[delta,hits]+=1
    print('rectangles (excess,consistent) histogram',sorted(hist.items()))


def spanners():
    # Exhaustively vary graph and chosen half entries. Use balanced edge labels
    # and test chronological deletion against full augmented rank.
    p=11
    edges=list(product(range(3),repeat=2))
    records={e:tuple(int(k in {e[0],e[1]+3}) for k in range(6)) for e in edges}
    hist=Counter()
    for mask in range(1<<9):
        keep=set()
        all_rows=[]
        small=[]
        for k,(x,y) in enumerate(edges):
            if not mask>>k&1:
                continue
            v=records[x,y]+(x+y,1)
            all_rows.append(v)
            if any((i,y) in keep and (i,j) in keep and (x,j) in keep for i,j in edges):
                continue
            keep.add((x,y))
            small.append(v)
        assert rank(all_rows,p)==rank(small,p)
        assert not any({(x,y),(x,b),(a,y),(a,b)}<=keep
                       for x,a in combinations(range(3),2) for y,b in combinations(range(3),2))
        hist[len(all_rows)-len(small)]+=1
    print('K33 subgraphs discarded histogram',sorted(hist.items()))


def merging():
    # Two signed targets that are opposite. A deliberately duplicated pair.
    p=7
    a=[[1,1,0,0,1,0],[0,0,1,1,0,-1]]
    b=[[1,1,1,0],[1,1,0,-1]]
    for M,g in [(a,0),(b,1)]:
        assert rank(M,p)-rank([v[:-2] for v in M],p)==g
    # Reusing a column with a different definition produces the leaf difference.
    leaves=[[1,1,1,0,0],[1,0,0,1,1]]
    assert rank(leaves,p)==2 and rank([leaves[0],leaves[0]],p)==1
    assert sum([2,3])%7==sum([1,4])%7
    print('signed merge g 0 1, identical and different definition ranks 1 2')


if __name__=='__main__':
    obstruction()
    spanners()
    rectangle(0)
    rectangle(30)
    merging()
