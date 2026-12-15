"""Check a succinct APS distribution by exact finite field counting."""
from itertools import product
from fractions import Fraction as F
from math import comb


def check(r,m,n):
    rows=[]
    for js in product(range(n),repeat=m):
        for tail in product((-1,1),repeat=m-1):
            rows.append(tuple(z%r for sign,j in zip((1,)+tail,js) for z in (sign,sign*j)))
    N=2**(m-1)*n**m
    assert len(rows)==len(set(rows))==N
    assert all(w[0]==1 for w in rows)
    # Count all point vectors. Rather than a quadratic loop over seeds,
    # exploit independence of b and X, with separate marginal counts for each row pair.
    singles=[0]*N
    double=[[0]*N for _ in rows]
    for x in product(range(r),repeat=2*m):
        selected=[i for i,w in enumerate(rows) if sum(v*z for v,z in zip(x,w))%r==0]
        for i in selected:
            singles[i]+=1
            for j in selected:
                double[i][j]+=1
    total=r**(2*m)
    mu=F(sum(a*(total-a) for a in singles),total**2)
    cross=F(sum(d*(total-singles[i]-singles[j]+d)
                for i,line in enumerate(double) for j,d in enumerate(line) if i!=j),total**2)
    q=F(r-1,r*r)
    assert mu==N*q and cross==N*(N-1)*q*q
    assert all(r*x==total for x in singles)
    assert all(double[i][j]*r*r==total for i in range(N) for j in range(i))
    print('affine',r,m,n,'seeds',total,'rows',N,'mean',mu,'factorial2',cross)


if __name__=='__main__':
    for triple in ((3,4,2),(5,3,3),(7,2,5)):
        check(*triple)
    # Fixed width bits needed to distinguish arbitrary subsets, at field-size scale only.
    for n in (16,128,4096):
        print('subset',n,'bits',(comb(2**256,n)-1).bit_length())
