"""G12 independent checks. Exhaustive or deterministic, no secret inputs."""
from itertools import product,combinations
from collections import Counter
from math import prod,isqrt
from fractions import Fraction as F
import network as net
from feedback import policy
from size import optimize
from local import closure
from children import features
from shifts import profile,check


def geometry():
    # Independently enumerate ordered positive address compositions, slice sizes,
    # all possible incidence lists and integer degree padding.
    def compositions(n):
        for x in range(1,2**(n-1)):
            cuts=[0]+[i for i in range(1,n) if (x>>(i-1))&1]+[n]
            yield [b-a for a,b in zip(cuts,cuts[1:])]
    count=0
    for b in (4,6,8,10):
        H=2*b+1
        for J in (H,5*H):
            best=None
            for words in compositions(b):
                m=len(words)
                for v in range(1,H+1):
                    chunks=[min(v,H-i) for i in range(0,H,v)]
                    degrees=[len(chunks)+1]
                    E=(m-1)*J
                    for k in words:
                        E+=k
                        for z in chunks:
                            E+=k+z
                            degrees.append(k+z)
                    price=E
                    while price**9<max(degrees)**10:
                        price+=1
                    best=min(best or price,price)
                    count+=1
            assert best==optimize(b,b,J)[0]
    print('independent size cases',count)


def policy_check():
    r=5
    pairs=list(product(range(r),repeat=2))
    targets=Counter(tuple(sorted({(-a-b)%r for a in A for b in B}))
                    for A in pairs for B in pairs)
    tested=0
    for c,T in product(range(r),targets):
        # Direct decision tree over actual D tuples. Ignore useless constant cuts.
        scores={x:{(t-y)%r for y in (0,c)} for x,t in enumerate(T)}
        def tree(cases,depth):
            candidate=max(sum(bool(set(d)&s) for d in cases) for s in scores.values())
            if depth and candidate<len(cases):
                for j in (0,1):
                    for t in range(1,r):
                        left=[d for d in cases if d[j]<t]
                        right=[d for d in cases if d[j]>=t]
                        if left and right:
                            candidate=max(candidate,tree(left,depth-1)+tree(right,depth-1))
            return candidate
        assert tree(pairs,2)==policy(r,(0,c),T,1,2)
        tested+=1
    print('independent policy states',tested)


def local_check():
    # Independent bit-pattern intersections, testing erroneous outputs only.
    E=net.Curve(7,1,1,5)
    for d in (1,2,3):
        total=0
        for u,v in product(range(5),repeat=2):
            graph=[format(j,'02b')+format(E.enc[(u+j*v)%5],'07b') for j in range(4)]
            for j,y in product(range(4),E.enc):
                z=format(j,'02b')+format(y,'07b')
                if all(any(all(z[k]==x[k] for k in I) for x in graph)
                       for I in combinations(range(9),d)):
                    total+=1
        assert closure(E.enc,2,7,d)==F(total,500)


def interface_check():
    # Same selected signed word under both encodings. Enumerate every
    # independent denominator vector for a held-out small curve of order 17.
    E=net.Curve(13,2,4,17)
    sizes=(3,4)
    bl=net.layout(sizes)
    words=list(product(range(4),range(8)))
    winners=set()
    # Hold out a structured slice of the seed space including the origin.
    for u,v in product(range(E.r),repeat=2):
        seeds=[(E.points[u],E.points[v]),(E.points[v],E.points[u])]
        oracle={(j,k+4*(e<0)) for j,k,e in product(range(3),range(4),(-1,1))
                if (u+j*v+e*(v+k*u))%17==0}
        for mode in ('expanded','sliced'):
            hits={w for w in words if net.accepts(E,seeds,bl,w,mode,2)}
            assert hits==oracle
            if hits:
                winners.add(net.prefix_search(hits,[2,3]))
    for j,k in winners:
        ok=sum((a+j*b+(-1 if k>=4 else 1)*(c+k%4*d))%17!=0
               for a,b,c,d in product(range(17),repeat=4))
        assert ok==16*17**3
    print('held-out word tests',len(words)*17**2,'selected rows',len(winners))


def holdout():
    E=net.Curve(3329,3,17,3407)
    features(E)
    r,p=E.r,E.p
    for w in (15,58,416):
        H=[P[0]//w if P else None for P in E.points]
        m=profile(H)
        # Derive all candidate difference points directly, never subtract indices.
        bytag={}
        for P,h in zip(E.points,H):
            bytag.setdefault(h,[]).append(P)
        # Use fresh inverses for differences to avoid caching an entire pair table.
        sums=Counter(net.Curve.plus.__wrapped__(E,P,E.neg(Q))
                     for g in bytag.values() for P,Q in product(g,repeat=2))
        assert m==[sums[P] for P in E.points]
        T=set(range(1,59))
        A,beta,ell=check(m,T,T,p,w,2)
        # Independently form the smoothed collision rectangle in G x F_p.
        # Compute the actual triple count on a thin helper to limit memory.
        V=[0,1]
        U=[0,1,2]
        D=set(range(1-w,w))
        largeT={a+b for a in T for b in U}
        largeD={(a+b)%p for a in D for b in V}
        # Short-support, periodic interval sums count x values in largeD.
        assert len(largeD)==2*w
        import bisect
        intervals=[]
        for i in range(r):
            xs=sorted(E.points[(i-j)%r][0] for j in largeT if (i-j)%r)
            intervals.append(xs)
        joint=0
        for i,x in enumerate(E.points):
            if x is None:
                continue
            for a,z in product(U,V):
                # x+z-y is in [1-w,w] modulo p
                row=intervals[(i+a)%r]
                left,right=(x[0]+z-w)%p,(x[0]+z+w-1)%p
                joint+=bisect.bisect_right(row,right)-bisect.bisect_left(row,left)+(left>right)*len(row)
        assert joint>=A*r*len(U)*len(V)
        excess=max(0,joint*p-r*len(U)*len(V)*len(largeT)*len(largeD))
        assert excess**2 <= (16*p*p)**2*len(U)*len(V)*len(largeT)*len(largeD)
        print('holdout',w,'actual mass',A,'beta',beta,'smoothed incidence',joint,'enlargement',ell)


if __name__=='__main__':
    geometry()
    policy_check()
    local_check()
    interface_check()
    holdout()
