"""Exact small endpoint laws, repeated-candidate bounds and functional tests."""
from collections import Counter
from fractions import Fraction as Fr
from itertools import product,combinations
import numpy as np


def coupled():
    # All possible compressed code points after an occupied width-one filter.
    for m in (3,4):
        r,P=5,7
        code=(0,1,2,4,6)
        F=np.array(list(product(range(r),repeat=r)),dtype=np.int16)
        slices=[]
        for y in range(r):
            T=[prefix+((y-sum(prefix))%r,) for prefix in product(range(r),repeat=m-1)]
            assert len(T)==r**(m-1)
            # Every m-1 marginal is uniform, all m have fixed sum.
            for j in range(m):
                assert len({u[:j]+u[j+1:] for u in T})==len(T)
            assert all(sum(v)%r==y for v in T)
            slices.append(F[:,np.array(T)].sum(axis=2)%r)
        # Check every slope on every block of one slice.
        total=0
        for X in T:
            for slopes in product(range(1,P),repeat=m):
                for a,x in zip(slopes,X):
                    b=-a*code[x]%P
                    assert (-b*pow(a,-1,P))%P==code[x]
                total+=1
        print('m slice_size independent_acceptance checked_slope_encodings',m,len(T),Fr(1,r),total)
        counts=np.array([[(t==i).sum(axis=1) for i in range(r)] for t in slices])
        for q in (2,3):
            tags=[(j,s) for j in range(q) for s in ((1,-1) if q==2 else (1,))]
            good={tuple((a*(i+1)+b)%r for i in range(q)) for a in range(r)
                  for b in (range(r) if q==3 else [0])}
            cases=0
            least=len(T)
            for z in product(range(r),repeat=q):
                errors=np.array([len(T)-counts[s*(j+1)%r,s*z[j]%r] for j,s in tags])
                if z not in good:
                    current=int(errors.max(axis=0).min())
                    assert current*16>len(T)
                    cases+=len(F)
                    least=min(least,current)
                else:
                    assert (errors.max(axis=0)==0).any()
            print('m q wrong_functions_and_tags min_worst_slice_failures',m,q,cases,least)


def raw():
    # m=3, both widths. Enumerate every unrestricted tuple, counting bad
    # joins averaged over residuals. Formal points can repeat across rows.
    for r in (5,7,11):
        for h in (1,2):
            bad=allcount=0
            for I in product(range(r),repeat=2*h):
                if h==1:
                    x=(1-sum(I))%r
                    rows=[(*I,x)]
                else:
                    x=(sum(I)-1)%r
                    y=(1-sum(I[:2]))%r
                    z=(1-sum(I[2:]))%r
                    rows=[(*I[:2],y),(*I[2:],z),(x,y,z)]
                assert all(sum(row)%r==1 for row in rows)
                allcount+=1
                bad+=any(len(set(row))!=3 for row in rows)
            assert bad*r<=allcount*3*(2*h-1)
            print('r h raw_tuples bad',r,h,allcount,bad)
    # Exact coverage law on an uneven order-three code in F_5.
    r,P,w=3,5,3
    code=[0,2,4]
    pools=[tuple(x for x,c in enumerate(code) if (a*c+b)%P<w)
           for a in range(1,P) for b in range(P)]
    for l in (2,4):
        freq=Counter()
        for slots in product(pools,repeat=l):
            count=Counter(sum(I)%r for I in product(*slots))
            freq.update(count[i] for i in range(r))
        n=sum(freq.values())
        N=Fr(r*w,P)
        mu=N**l/r
        var=sum((k-mu)**2*v for k,v in freq.items())/n
        assert Fr(sum(k*v for k,v in freq.items()),n)==mu
        assert var/mu**2<=1/mu+(1+1/N)**l-1
        print('slots cases missing mean variance',l,n,freq[0],mu,var)


if __name__=='__main__':
    coupled()
    raw()
