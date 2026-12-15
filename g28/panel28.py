"""Held-out unshifted image words, exact and relaxed prefix queries."""
from collections import Counter,defaultdict
from itertools import combinations,product
from math import isqrt
from pathlib import Path
from random import Random
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g22'))
from incidence import Curve,key


def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))


def nextprime(n):
    while not prime(n):
        n+=1
    return n


def fixture(start):
    p=nextprime(start)
    roots=Counter(y*y%p for y in range(p))
    for c in range(1,p):
        r=1+sum(roots[(x**3+17*x+c)%p] for x in range(p))
        if (4*17**3+27*c*c)%p and prime(r) and r not in (p,p+1):
            print('fixture p a c r seed',p,17,c,r,2800000+p)
            return Curve(p,17,c,r)
    raise ValueError


def check_pair(p,a,P,Q,events):
    if P is None:
        events['left_identity']+=1
        return Q
    if Q is None:
        events['right_identity']+=1
        return P
    x,y=P
    u,v=Q
    if x!=u:
        events['chord']+=1
        s=(v-y)*pow((u-x)%p,p-2,p)%p
    elif (y+v)%p==0:
        events['order_two' if not y else 'inverse']+=1
        return None
    else:
        events['double']+=1
        assert y==v and y
        s=(3*x*x+a)*pow(2*y,p-2,p)%p
    w=(s*s-x-u)%p
    return w,(s*(x-w)-y)%p


def panel(E,c,m,rng,events):
    p,r=E.p,E.r
    P=nextprime(2*p+1)
    codes={key(E,x):x for x in E.points}
    assert len(codes)==r
    roots={(y*y%p,y%2):y for y in range(p)}
    invalid=object()
    def decode(i):
        if i==2*p:
            return None
        x,odd=divmod(i,2)
        if x>=p:
            return invalid
        y=roots.get(((x**3+17*x+c)%p,odd))
        return (x,y) if y is not None else invalid
    assert all(decode(i)==codes.get(i,invalid) for i in range(P))
    for W in [None,*E.points[1:]]:
        for V in (None,W,E.neg(W),E.points[1]):
            assert check_pair(p,17,W,V,events)==E.plus(W,V)
    for trial in range(12):
        N=((8,20) if m==4 else (4,8))[trial%2]
        w=(N*P+r-1)//r
        k=(w-1).bit_length()
        l=m*k
        pools=[]
        for j in range(m):
            a,h=rng.randrange(1,P),rng.randrange(P)
            bucket=[]
            for y in range(2**k):
                if y>=w:
                    continue
                code=(y-h)*pow(a,-1,P)%P
                x=decode(code)
                if x is not invalid:
                    bucket.append((y,x))
            assert set(bucket)=={((a*i+h)%P,x) for i,x in codes.items() if (a*i+h)%P<w}
            pools.append(bucket)
        target=rng.choice(E.points[1:])
        def half(groups):
            ans=[]
            for choices in product(*groups):
                val=0
                s=None
                for y,x in choices:
                    val=(val<<k)+y
                    s=E.plus(s,x)
                ans.append((val,s))
            return ans
        left,right=half(pools[:m//2]),half(pools[m//2:])
        join=defaultdict(list)
        for y,x in right:
            join[x].append(y)
        true=set()
        for y,x in left:
            for z in join[E.plus(target,E.neg(x))]:
                true.add((y<<(l//2))+z)
        # Independently reconstruct every returned word, including the sum.
        repeat=0
        for y in true:
            s=None
            used=set()
            for j,g in enumerate(pools):
                x=dict(g)[(y>>((m-1-j)*k))%(2**k)]
                s=check_pair(p,17,s,x,events)
                used.add(x)
            repeat+=len(used)<m
            assert s==target
        # Distances use full visible strings. Radius two is a toy diagnostic.
        near=set()
        dist=l+1
        for y,z in combinations(true,2):
            d=(y^z).bit_count()
            dist=min(dist,d)
            if d<=2:
                near.update((y,z))
        good=true-near
        for u,v in combinations(range(l),2):
            mask=(1<<u)+(1<<v)
            assert len({y&~mask for y in good})==len(good)
        H=max(1,2*len(true))
        M=2147483647
        assert max(2**l,8*H)<M
        exact=single=first=relaxed_nonempty=checks=0
        for _ in range(64):
            a,h=rng.randrange(M),rng.randrange(M)
            def selected(y):
                return (a*y+h)%M<M//(2*H)
            T=sorted(y for y in true if selected(y))
            exact+=bool(T)
            single+=len(T)==1
            # Exercise the same yes/no prefix descent for every exact query.
            if T:
                x=0
                for j in range(l-1,-1,-1):
                    if not any(x<=y<x+(1<<j) for y in T):
                        x+=1<<j
                assert x==T[0]
            z=None
            for (i,_),(j,_) in product(left,right):
                checks+=1
                y=(i<<(l//2))+j
                if selected(y):
                    z=y
                    break
            relaxed_nonempty+=z is not None
            first+=int(z in true)
            assert not T or z is not None and z<=T[0]
        c0=Counter(trials=1,valid=len(left)*len(right),true=len(true),
                   blank=int(not true),repeated=repeat,near=len(near),
                   exact=exact,single=single,relaxed=relaxed_nonempty,first=first,checks=checks)
        print(m,trial,N,w,l,dist if dist<=l else '-',*(c0[k] for k in fields))
        yield c0


fields='trials valid true blank repeated near exact single relaxed first checks'.split()
if __name__=='__main__':
    events=Counter()
    # A separate nonsingular toy curve y²=x³+x over F5 has a point of order two.
    assert check_pair(5,1,(0,0),(0,0),events) is None
    assert prime(2147483647)
    for lower in (10007,16001):
        E=fixture(lower)
        G=E.points[1]
        c=(G[1]**2-G[0]**3-17*G[0])%E.p
        rng=Random(2800000+E.p)
        print('m build N w l min_distance',*fields)
        for m in (4,6):
            total=Counter()
            for row in panel(E,c,m,rng,events):
                total.update(row)
            print('sum',m,*(total[k] for k in fields))
        E.plus.cache_clear()
    print('branches',sorted(events.items()))
