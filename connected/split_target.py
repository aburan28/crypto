"""Cut tests for the reusable verifier, including layouts chosen after seeing inputs."""
from itertools import combinations,product
from math import ceil,log2,comb,isqrt
from collections import Counter
from cuts import masks,partial
from rolling import Curve,code


def split_test(E,B):
    # All ways of distributing BOTH the address and a compact group target.
    r=E.r
    labels=[code(E,P) for P in E.points]
    H=E.bits+1
    k=B//2
    half=(H+1)//2
    totals=Counter()
    worst=0
    cases=0
    # Conditioning on the complementary address bits is implicit by binning.
    for W in product(range(r),repeat=B):
        sums=partial(W,r)
        largest=0
        for I,F in product(masks(B,k),masks(H,half)):
            bins=Counter((z&~I,labels[s]&F) for z,s in enumerate(sums))
            high=max(bins.values())
            largest=max(high,largest)
            # Direct maximum distinct values in a fixed row subproblem.
            distinct=max(len({labels[s]&F for z,s in enumerate(sums) if z&~I==u})
                         for u in {z&~I for z in range(1<<B)})
            assert distinct*high>=2**k
            cases+=1
        worst=max(largest,worst)
        totals[largest]+=1
    assert worst==2**k # zero weights really can collapse the entire rank.
    print('exhaustive W/cut choices',cases,'worst fiber frequencies',sorted(totals.items()))


def bound(B,H):
    # Vary k bits. At least ceil(H/2) target bits on the opposite side.
    # Exact union bound based on the number of ordered independent tuples.
    k=B//3
    f=(H+1)//2
    q=H-f
    for t in range(1,k+1):
        # C(B,k) 2^(B-k) C(H,f) 2^(k t) (2^q/r)^(t-1).
        L=log2(comb(B,k))+B-k+log2(comb(H,f))+k*t+(q-B+1)*(t-1)
        if L<=-B/8:
            print('B',B,'H',H,'vary',k,'rank test',t,
                  'cut bits >=',k-t+1,'log2 fail <=',round(L,3))
            return
    print('B',B,'bound vacuous')


if __name__=='__main__':
    split_test(Curve(7,1,1,5),4)
    for B in (64,128,256,512,1024,4096):
        bound(B,B+1)
