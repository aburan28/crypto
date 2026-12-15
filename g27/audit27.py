"""Prefix rank and exact coefficient checks on abstract small groups."""
from collections import Counter
from itertools import permutations,product
from fractions import Fraction as Q
from math import log2,ceil
from panel27 import Rank,prime,nextprime
from incidence import rank


def prefixes():
    # The four anchors sum to 131. Both signs of the first two
    # targets fit [-15,15]. All shifts preserve distinct points.
    r=257
    anchors=(1,65,129,193)
    I=tuple(range(4))
    for q in (2,3):
        targets=(131,130,129)[:q]
        options=[(k,s) for k in range(q) for s in ((1,-1) if q==2 else (1,))]
        totals=Counter()
        for size in range(len(options)+1):
            for order in permutations(options,size):
                totals['orders']+=1
                A=[]
                B=Rank(4,r)
                hit=False
                for k,sign in order:
                    d=(targets[k]*sign-sum(anchors)+128)%r-128
                    assert abs(d)<16
                    for j in (0,0,1,2,3):
                        shifts=tuple((-1 if d<0 else 1)*(abs(d)&(1<<i))
                                     +(i==j)-(i==0) for i in I)
                        assert (sum(anchors)+sum(shifts))%r==targets[k]*sign%r
                        u=(1,)*4+shifts+tuple(sign*int(i==k) for i in range(q))
                        A.append(tuple(v%r for v in u))
                        result=B.insert((I,shifts,k,sign))
                        h=rank([row[:8] for row in A],r)
                        g=rank(A,r)-h
                        assert g==int(result is not None) and h==len(B.basis)
                        totals['prefixes']+=1
                        if result:
                            hit=True
                            totals['hits']+=1
                            expr,target=result
                            assert len(expr)<=9
                            original=[0]*(8+q)
                            for (_,dig,t,sig),a in expr.items():
                                row=(1,)*4+dig+tuple(sig*int(i==t) for i in range(q))
                                for z,c in enumerate(row):
                                    original[z]+=c*a
                            assert {i:x%r for i,x in enumerate(original) if x%r}==target
                            break
                    if hit:
                        break
        print('q ordered_subsets prefixes verified_first_stops',q,
              totals['orders'],totals['prefixes'],totals['hits'])


def conditional():
    # Conditional second coefficients after exposing the target tuple.
    # For a direction selected using only targets, failure is exactly 1/r.
    # Selecting the direction after seeing the second coefficients
    # defeats this general lemma when the orthogonal space has dimension two.
    r=7
    for n in (2,3):
        good=adaptive=cases=0
        for T in permutations(range(1,r),n):
            def dot(x,y):
                return sum(a*b for a,b in zip(x,y,strict=True))%r
            directions=[a for a in product(range(r),repeat=n) if any(a) and not dot(a,T)]
            valid=[a for a in directions if n==2 or not sum(a)%r]
            w=valid[sum(T)%len(valid)]
            for s in product(range(r),repeat=n):
                cases+=1
                good+=int(dot(s,w)==0)
                adaptive+=int(any(dot(s,a)==0 for a in directions))
        assert good*r==cases
        print('q cases public_direction_zero unrestricted_adaptive_zero',n,cases,good,adaptive)
        assert (adaptive==cases)==(n==3)


def budgets():
    # Uniform upper envelopes. The normalizations below are proxies,
    # not implementation times for tensor contraction.
    print('b t m log2_U_proxy log2_decision_exponent_arg density_gap_log2')
    for b in (256,1024,65536,2**32,2**64,2**256,2**4096):
        L=b.bit_length()-1
        t=nextprime(max(3,ceil(L**0.25)))
        m=t+1
        assert prime(t) and m<=b//8
        E=t*t*m
        V=2*t*t+t
        K=t*m*m
        alpha=Q(V-1,E)
        W=2**(m+1)-1
        assert alpha-Q(2,m)==Q(m-2,m*(m-1)**2)
        assert 16+(W**2).bit_length()<=b-1
        assert V<2*m*m and K<=m**3
        if b.bit_length()<=257:
            logU=log2(K)+16*L+float(alpha)*(b-log2(W))
            gap=float(alpha-Q(2,m))*(b-log2(W))-16*L
            proxy=f'{logU:.4g}'
            deficit=f'{gap:.4g}'
        else:
            proxy='large'
            deficit='large'
        z=log2(m)+L-0.5*log2(log2(m)+L)
        print(b if L<=32 else '2^'+str(L),t,m,proxy,f'{z:.3f}',deficit)
    checks=0
    unresolved=[]
    for b in (256,512,2048,8192):
        for t in range(3,b//8):
            if not prime(t):
                continue
            m=t+1
            assert Q(2*t-1,t*t)<=Q(5,9)
            assert Q(2*t-1,t*t)*m<3
            # Use 2^(b-1) as a lower bound on r, and ignore the
            # helpful W factor. Flag small inputs outside the guarantee.
            if 16*(b.bit_length()-1)+Q(2*t-1,t*t)*b>=b-1:
                unresolved.append((b,t))

            checks+=1
    assert unresolved==[(256,3)]
    print('finite_ceiling_checks exceptions',checks,unresolved)


if __name__=='__main__':
    prefixes()
    conditional()
    budgets()
