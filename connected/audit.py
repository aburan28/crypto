"""Independent cross-checks on order-3, order-5 groups and a held-out group."""
from math import comb,prod
from itertools import product,permutations
from random import Random
from rolling import Curve,Joint,Rolling,normalized,code,width
from cuts import masks,partial,best_order
from test_joint import truth


def independent(W,r,t):
    # Explicitly evaluate all index strings, without using the rolling recurrence.
    B=len(W)
    rows=[z for z in range(1<<B) if sum(v for i,v in enumerate(W) if z>>i&1)%r==t]
    k=B//2
    cost=10**9
    for order in permutations(range(B)):
        bill=0
        for side in (order[:k],order[k:][::-1]):
            for l in range(len(side)):
                bill+=len({sum(W[i]*b for i,b in zip(side[:l],choice))%r
                           for choice in product(range(2),repeat=l)})
        cost=min(cost,bill)
    assert cost==best_order(W,r,t)[0]
    return len(rows)


def arithmetic(B):
    # Repeat logarithmic tests as exact integer inequalities.
    k=(B+1)//2
    r0=2**(B-1)
    assert comb(B,k)*3**(6*k)*2**61 < r0**6
    assert sum(comb(B,i)*2**i for i in range(1,1+B//8))*2**87 < r0
    assert 242*10**8 < 3*2**(1+B//8)
    H=B+1
    a=B//3
    f=(H+1)//2
    t=20
    bound=comb(B,a)*comb(H,f)*2**(B-a+a*t+(H-f)*(t-1))
    assert bound*2**58 < r0**(t-1)
    print('B=256 integer checks: rank <2^-61, sparse <2^-87, loss <3e-8, split <2^-58')


def holdout():
    E=Curve(3329,3,17,3407)
    r=E.r
    B=r.bit_length()
    rng=Random(82284)
    codes={P:i for i,P in enumerate(E.points)}
    hist={}
    total=cost=adaptive=0
    for rep in range(20):
        sizes=(1,)+(2,)*(B//2)
        f=[rng.randrange(r) for _ in range(2*len(sizes))]
        net=Joint(E,[(E.points[i],E.points[j]) for i,j in zip(f[::2],f[1::2])],sizes)
        order=list(range(B))
        rng.shuffle(order)
        g=Rolling(net,order)
        rows=truth(sizes,f,r)
        assert {net.decode(z) for z in g.addresses()}==rows
        assert net.exact_count()==g.count()==len(rows)
        W,t=normalized(net)
        weights=[codes[P] for P in W]
        # Check the minimum-state property at every layer using
        # independent full-address completions.
        valid=[z for z in range(1<<B) if net.decode(z) in rows]
        for i in range(B+1):
            S=sum(1<<j for j in order[:i])
            residual={}
            for z in valid:
                residual.setdefault(z&S,set()).add(z&~S)
            sz=len(set(map(frozenset,residual.values())))
            assert g.sizes[i]==sz
        opt=best_order(weights,r,codes[t])
        assert opt[0]<=g.probes
        adaptive+=opt[0]
        cost+=g.probes
        hist[g.degree]=hist.get(g.degree,0)+1
        total+=len(rows)
    print('held out',E.p,'trials 20, rows',total,'front',cost,'best',adaptive,
          'degrees',sorted(hist.items()))


def collapsed():
    E=Curve(7,1,1,5)
    for T in (None,E.points[1]):
        net=Joint(E,[(T,None)]+[(None,None)]*3,(1,2,2,2))
        g=Rolling(net)
        assert g.count()==(1<<net.B if T is None else 0)
        assert g.degree==1
    print('zero-weight exceptions: empty and universal passed')


if __name__=='__main__':
    arithmetic(256)
    collapsed()
    for r in (3,5):
        for w in product(range(r),repeat=4):
            independent(w,r,0)
        print('adaptive DP checked',r**4,'weight vectors against all 24 orders')
    holdout()
