"""Tiny quotient factorization checks over arbitrary translated sets."""
from collections import Counter
from itertools import combinations,combinations_with_replacement,product


def mul(A,B,p):
    c=[0]*(len(A)+len(B)-1)
    for i,x in enumerate(A):
        for j,y in enumerate(B):
            c[i+j]=(c[i+j]+x*y)%p
    return c


def polynomial(roots,p):
    f=[1]
    for x in roots:
        f=mul(f,[-x,1],p)
    return f


def rank(rows,p):
    base={}
    for row in rows:
        u=list(row)
        for j,x in enumerate(u):
            if not x:
                continue
            if j not in base:
                base[j]=[v*pow(x,-1,p)%p for v in u]
                break
            u=[(a-x*b)%p for a,b in zip(u,base[j],strict=True)]
    return len(base)


def full():
    p,r=7,5
    sets=[t for k in range(1,r+1) for t in combinations(range(r),k)]
    cnt=Counter()
    for U,B in product(sets,repeat=2):
        H=[{(u-b)%r for b in B} for u in U]
        total=set.union(*H)
        occ=Counter(x for T in H for x in T)
        C=sum(z*(z-1) for z in occ.values())
        for D in [()]+sets:
            rows=[[int(i in T and i not in D) for i in range(r)] for T in H]
            free=rank(rows,p)
            assert (free==0)==total.issubset(D)
            assert len(D)>=(len(U)-free)*len(B)-C
            cnt['all']+=1
            cnt['factor']+=free==0
            cnt['dependent_missing']+=0<free<sum(any(row) for row in rows)
    assert cnt['dependent_missing']>0
    print('cyclic quotient tests',dict(sorted(cnt.items())))


def small_degree():
    # Three translates of a two-point list. Measure remainders at all
    # multisets on the 7 grid values and one off-grid value.
    r,p=7,11
    k,n=3,2
    tests=cases=sharp=loss=0
    for U in ((0,2,4),(0,1,4)):
        sets=[{u,(u+1)%r} for u in U]
        C=sum(len(A&B) for i,A in enumerate(sets) for j,B in enumerate(sets) if i!=j)
        for d in range(5):
            for nodes in combinations_with_replacement(range(r+1),d):
                F=polynomial(nodes,p)
                for L in range(1,10):
                    # Rank of remaining traces on all multiples of F.
                    rows=[[sum(pow(x,j,p)*sum(v*pow(x,i,p) for i,v in enumerate(F))
                               for x in T)%p for j in range(max(0,L-d))] for T in sets]
                    h=rank(rows,p)
                    tests+=1
                    if h<k and d+(h+1)*n<=L:
                        cases+=1
                        assert d>=(k-h)*n-C
                        sharp+=d==(k-h)*n-C and not C
                    elif h<k and d<(k-h)*n-C:
                        loss+=1
    assert sharp and loss
    print('bounded degree tests, covered, tight disjoint, outside inequality',tests,cases,sharp,loss)


def pairing():
    # For a squarefree quotient the ring trace is the ordinary trace
    # of multiplication. Use basis reduction independently of evaluation.
    p=7
    def trace(F,A):
        n=len(F)-1
        result=0
        for i in range(n):
            B=[0]*i+list(A)+[0]*n
            for j in range(len(B)-1,n-1,-1):
                top=B[j]
                for k,z in enumerate(F):
                    B[j-n+k]=(B[j-n+k]-top*z)%p
            result+=B[i]
        return result%p
    tests=0
    for n in (1,2,3):
        for H in combinations(range(p),n):
            F=polynomial(H,p)
            for A in product(range(p),repeat=n):
                assert trace(F,A)==sum(y*pow(x,j,p) for x in H for j,y in enumerate(A))%p
                tests+=1
    F=polynomial([2]*p,p)
    assert trace(F,[1])==0
    assert trace(polynomial([2],p),[1])==1
    print('squarefree ring traces, multiplicity-p cancellation',tests,True)


if __name__=='__main__':
    full()
    small_degree()
    pairing()
