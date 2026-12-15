"""Exhaust isolation on words, role equations, and compressed projections."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g22'))
from incidence import rank


def isolate():
    P=67
    smallest=Q(1)
    count=empty=ties=0
    for H in range(1,9):
        w=P//(2*H)
        masks=Counter()
        for a,b in product(range(P),repeat=2):
            masks[sum(1<<x for x in range(8) if (a*x+b)%P<w)]+=1
        for S in range(256):
            if S.bit_count()>H:
                continue
            count+=1
            alone=Counter()
            output=Counter()
            for mask,n in masks.items():
                t=mask&S
                if not t:
                    empty+=n
                    continue
                # Repeated hidden solutions of the first word do not alter
                # the three prefix questions.
                x=0
                for k in (2,1,0):
                    if not any(t>>i&1 for i in range(x,x+2**k)):
                        x+=2**k
                assert t>>x&1 and x==(t&-t).bit_length()-1
                output[x]+=n
                if t.bit_count()==1:
                    alone[x]+=n
                else:
                    ties+=n
            for i in range(8):
                if S>>i&1:
                    assert output[i]>=alone[i] and 8*H*alone[i]>=P**2
                    smallest=min(smallest,Q(H*alone[i],P**2))
    print('hash set_cases coefficient_trials empty ties min_scaled_singleton',
          count,count*P**2,empty,ties,smallest)


def roles():
    # All triples of maps F3 -> F3. Zero is permitted as a slice value
    # for this standalone functional-equation test.
    r=3
    hist=Counter()
    affine=0
    for f,g,h in product(list(product(range(r),repeat=r)),repeat=3):
        vals=[Counter((f[x]+g[y]+h[(t-x-y)%r])%r
                      for x,y in product(range(r),repeat=2)) for t in range(r)]
        err=9-max(vals[0].values())
        hist[err]+=1
        if err==0:
            a=(f[1]-f[0])%r
            assert all((s[i]-s[0])%r==a*i%r for s in (f,g,h) for i in range(r))
            assert all(vals[t][(a*t+f[0]+g[0]+h[0])%r]==9 for t in range(r))
            affine+=1
    assert affine==3**4
    print('role_triples error_counts_on_slice_zero',sum(hist.values()),sorted(hist.items()))


def proj(A,r,q):
    return rank(A,r)-rank([v[:-q] for v in A],r)


def bundles():
    # One separated tuple. Its anchors sum to 1 over F101.
    r=101
    for q in (2,3):
        controls=[]
        for i in range(q):
            for sig in ((1,-1) if q==2 else (1,)):
                d=sig*(i+1)-1
                x,y,z=[(-1 if d<0 else 1)*(abs(d)&(1<<k)) for k in range(3)]
                label=tuple(sig*int(j==i) for j in range(q))
                controls.append([(1,1,1,*s,*label)
                                 for s in ((x,y,z),(x-1,y+1,z),(x-1,y,z+1))])
        counts=Counter()
        for k in range(len(controls)+1):
            for subset in combinations(controls,k):
                rows=[row for c in subset for row in c]
                A=[row[:3]+row[6:] for row in rows]
                full=proj(rows,r,q)
                one=proj([c[0] for c in subset],r,q)
                drop=proj(A,r,q)
                # Independent brute-force evaluation of the compressed
                # nullspace modulo the unavoidable tag space. Its quotient
                # has dimension one, represented by z=e_last.
                fail=[]
                for C,L in product(range(r),repeat=2):
                    fail.append(sum((C+sum(c[0][3:6])*L-c[0][-1])%r!=0 for c in subset))
                # Unequal slopes violate every nonempty bundle.
                assert full==int(min(fail)>0) and one<=full<=drop
                counts[k,full,one,drop,min(fail)]+=1
        print('q subsets by (size,g,first_only,anchor_only,min_fail)',q,sorted(counts.items()))
        assert any(f>a for _,f,a,_,_ in counts)
        assert any(f<d for _,f,_,d,_ in counts)


if __name__=='__main__':
    isolate()
    roles()
    bundles()
