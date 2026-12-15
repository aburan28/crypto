"""Cofactor test for circuits with a small number of active target labels."""
from itertools import combinations,product
from math import comb,isqrt
from fibers import patterns,rank,netrank


def det(a):
    if not a:
        return 1
    return sum(((-1)**i)*v*det([row[:i]+row[i+1:] for row in a[1:]])
               for i,v in enumerate(a[0]) if v)


def cofactor_check(m,n,r):
    D = m*n
    # Quotient by global sign. Check opposite duplicates separately.
    allrows = list(patterns([n]*m,True))
    vals = [v for v in allrows if next(x for x in v if x)==1]
    tested = circuits = 0
    max_norm = 0
    for q in range(2,min(5,D+1)+1):
        bodies = list(combinations(vals,q))
        if q==2:
            bodies.append((vals[0],tuple(-x for x in vals[0])))
        for M in bodies:
            if rank(M,r) != q-1:
                continue
            for J in combinations(range(D),q-1):
                A = [[row[i] for i in J] for row in M]
                c = [(-1)**j * det(A[:j]+A[j+1:]) for j in range(q)]
                if any(x%r for x in c):
                    break
            assert any(x%r for x in c)
            assert all(sum(a*b for a,b in zip(col,c))%r==0 for col in zip(*M))
            if not all(x%r for x in c):
                continue
            circuits += 1
            max_norm = max(max_norm,max(map(abs,c)))
            assert all(x*x<=m**(q-1) for x in c)
            for tags in product(range(2),repeat=q):
                u = [sum(x for x,y in zip(c,tags) if y==i) for i in range(2)]
                assert any(x%r for x in u) == bool(netrank(M,tags,2,r))
                assert all(x*x<=q*q*m**(q-1) for x in u)
                tested += 1
    print('m n r',m,n,r,'circuits',circuits,'two-tag tests',tested,'max abs cofactor',max_norm)


def certificate(B,m,q,s):
    t = m << ((B+m-1)//m)
    C = isqrt(q*q*m**(q-1))
    x = sum(comb(t,j)*(2*C)**j for j in range(1,s+1))
    e = x.bit_length()-(B-1)
    assert e < 0 and (x << -e) < 1 << (B-1)
    print('B m q s',B,m,q,s,'C',C,'log2 probability upper',e)


if __name__ == '__main__':
    cofactor_check(2,2,5)
    cofactor_check(3,1,7)
    cofactor_check(4,1,5)
    certificate(256,4,8,3)
    certificate(256,8,8,4)
    certificate(4096,8,24,7)
