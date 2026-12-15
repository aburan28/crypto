"""Independent polynomial and numerical checks of moving-center determinants."""
from itertools import product,combinations
from math import prod
from collections import Counter


def eliminate(A,p):
    if not A:
        return 0,1
    a=[list(row) for row in A]
    n=len(a)
    r=0
    det=1
    for j in range(len(a[0])):
        pivot=next((i for i in range(r,n) if a[i][j]),None)
        if pivot is None:
            continue
        if pivot!=r:
            a[r],a[pivot]=a[pivot],a[r]
            det=-det
        det=det*a[r][j]%p
        v=pow(a[r][j],-1,p)
        row=[x*v%p for x in a[r]]
        for i in range(r+1,n):
            t=a[i][j]
            if t:
                a[i]=[(x-t*y)%p for x,y in zip(a[i],row)]
        r+=1
    return r,det if r==n else 0


def complexity(seq,p):
    for d in range(len(seq)+1):
        A=[seq[i:i+d+1] for i in range(len(seq)-d)]
        if eliminate(A,p)[0]==eliminate([row[:-1] for row in A],p)[0]:
            return d
    raise AssertionError


def moments(q,p,A,L):
    out=[0]*L
    for x,v in A.items():
        g=pow(q-x,-1,p)
        z=v
        for j in range(L):
            z=z*g%p
            out[j]+=z
    return [z%p for z in out]


def numerator(A,h,p):
    # Cauchy-Binet numerator as a coefficient array. No evaluation points needed.
    f=[0]*(1+(2*h-1)*(len(A)-h))
    for I in combinations(A,h):
        d=prod(A[x] for x in I)*prod((x-y)**2 for x,y in combinations(I,2))
        poly=[d%p]
        for v in A.keys()-set(I):
            for _ in range(2*h-1):
                poly=[(u-v*w)%p for u,w in zip([0]+poly,poly+[0])]
        f=[(x+y)%p for x,y in zip(f,poly,strict=True)]
    while f and not f[-1]:
        f.pop()
    return f


def evaluate(poly,z,p):
    x=0
    for c in reversed(poly):
        x=(x*z+c)%p
    return x


def multiplicity(f,q,p):
    v=0
    while f and not evaluate(f,q,p):
        t=f.copy()
        for j in range(len(t)-2,-1,-1):
            t[j]=(t[j]+q*t[j+1])%p
        assert t[0]==0
        v+=1
        f=t[1:]
    return v


def exhaustive(p):
    count=Counter()
    for weights in product((0,1,p-1),repeat=p):
        A={i:x for i,x in enumerate(weights) if x}
        m=len(A)
        if not m or m==p:
            continue
        count['spectra']+=1
        for h in range(1,min(m,p+1-m)+1):
            f=numerator(A,h,p)
            assert f and len(f)-1<=(2*h-1)*(m-h)
            count['polynomials']+=1
            total=0
            for q in set(range(p))-A.keys():
                L=2*h-1
                seq=moments(q,p,A,L)
                rank,det=eliminate([seq[j:j+h] for j in range(h)],p)
                den=prod(pow(q-x,L,p) for x in A)%p
                assert evaluate(f,q,p)==det*den%p
                d=complexity(seq,p)
                order=multiplicity(f,q,p)
                total+=order
                assert d>=h or order>=(h-d)**2
                count['centers']+=1
                count['singular']+=rank<h
                count['short']+=d<h
                count['double_defect']+=d<=h-2
            assert total<=len(f)-1
    assert not numerator({x:1 for x in range(p)},2,p)
    print('p',p,dict(sorted(count.items())),'full_field_minordet_zero',True)


def controls():
    p=17
    # Full multiplicative support at center zero gives a long zero prefix.
    A={i:1 for i in range(1,p)}
    seq=moments(0,p,A,p-1)
    assert seq==[0]*(p-2)+[p-1]
    # Seven inputs, with multiplicity canceled at one position.
    p=7
    signed=[(1,1),(1,-1),(2,3),(3,-1),(4,2),(5,3),(6,-1)]
    A={x:sum(c for y,c in signed if y==x)%p for x,c in signed}
    seq=moments(0,p,A,12)
    assert complexity(seq,p)==5
    D=[pow(-x,-1,p) for x in A if A[x]]
    H=[1]
    for x in D:
        H=[(u-x*v)%p for u,v in zip(H+[0],[0]+H)]
    assert all(sum(v*seq[i-j] for j,v in enumerate(H))%p==0 for i in range(5,len(seq)))
    print('late nonzero, canceled support and reconstructed recurrence passed')


if __name__=='__main__':
    for p in (5,7):
        exhaustive(p)
    controls()
