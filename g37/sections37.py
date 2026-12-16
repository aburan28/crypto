"""Positive-power recurrences and extraction of one index by even and odd sections."""
from itertools import combinations
from math import gcd
from hankel37 import complexity


def mul(a,b,p):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]=(c[i+j]+x*y)%p
    return c


def rational(atoms,p):
    P,Q=[],[1]
    for x,w in atoms.items():
        A=mul(P,[1,-x],p) if P else [0]*len(Q)
        P=[(u+w*v)%p for u,v in zip(A,Q,strict=True)]
        Q=mul(Q,[1,-x],p)
    return P,Q


def extract(atoms,n,p):
    P,Q=rational(atoms,p)
    while n:
        R=[(-v if j%2 else v)%p for j,v in enumerate(Q)]
        P=mul(P,R,p)[n%2::2]
        Q=mul(Q,R,p)[::2]
        n//=2
    assert Q[0]==1
    return P[0]


def checks(p):
    sections=compressed=tests=0
    for m in range(1,min(5,p)):
        for supp in combinations(range(1,p),m):
            weights={x:(x*x+2)%p or 1 for x in supp}
            count={x:1 for x in supp}
            for A in (weights,count):
                assert extract(A,p-1,p)==sum(A.values())%p
                tests+=1
                for d in range(1,p+3):
                    n,a=divmod(p-1,d)
                    grouped={}
                    for g,w in A.items():
                        y=pow(g,d,p)
                        grouped[y]=(grouped.get(y,0)+w)%p
                        assert pow(g,a,p)==pow(y,-n,p)
                    D={y:w*pow(y,-n,p)%p for y,w in grouped.items() if w}
                    if A is count:
                        assert len(D)*gcd(d,p-1)>=len(supp)
                    seq=[sum(w*pow(g,a+d*i,p) for g,w in A.items())%p
                         for i in range(2*m)]
                    assert seq==[sum(w*pow(y,i,p) for y,w in D.items())%p
                                 for i in range(2*m)]
                    assert complexity(seq,p)==len(D)
                    compressed+=len(D)<len(grouped)
                    sections+=1
    print('prime rational_extractions sections cancellations',p,tests,sections,compressed)


if __name__=='__main__':
    for p in (5,7,11):
        checks(p)
    for p in (601,947):
        paths=[]
        for j in range(1,p.bit_length()+1):
            d=2**j
            rank=len({pow(g,d,p) for g in range(1,p)})
            assert rank==(p-1)//gcd(d,p-1)
            paths.append(rank)
        print('full support binary degrees',p,*paths)
