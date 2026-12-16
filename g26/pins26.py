"""Exhaustive small graph tests of the standardized squared marginal."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product


def components(n,edges,fixed):
    groups=[1<<v for v in range(n)]
    for i,(u,v) in enumerate(edges):
        if not fixed>>i&1:
            union=groups[u]|groups[v]
            if groups[u]!=groups[v]:
                for k in range(n):
                    if (union>>k)&1:
                        groups[k]=union
    return len(set(groups))


def audit(edges,V):
    incident=[sum(1<<i for i,e in enumerate(edges) if v in e) for v in range(V+1)]
    assert [x.bit_count() for x in incident]==[3]*V+[6]
    counts=Counter()
    for fixed in range(1<<len(edges)):
        h=fixed.bit_count()
        pins=sum(fixed&iv==iv for iv in incident[:-1])
        isolated=int(fixed&incident[-1]==incident[-1])
        c=components(V+1,edges,fixed)
        if c>1:
            assert 3*(c+isolated)<=2*h
        if pins:
            assert c>=2
            assert 3*(c-2+isolated)<=2*(h-3)
            counts[isolated]+=pins
            if 3*(c-2+isolated)==2*(h-3):
                counts['tight']+=pins
    assert counts[0]+counts[1]==V*2**(len(edges)-3)
    print('graph V M masks pins root_isolated sharp',V,len(edges),1<<len(edges),
          counts[0]+counts[1],counts[1],counts['tight'])
    return incident


def small():
    # Three leaves, negative center and root. Double ports on each
    # leaf are deliberately allowed here to test just the pin bound.
    edges=[(x,y) for x in range(3) for y in (3,4,4)]
    iv=audit(edges,4)
    r,w,W=5,3,3
    T0,tau=3,1
    flows=[]
    for a in product(range(r),repeat=9):
        if (sum(a)-sum(a[::3])-3*T0+tau)%r:
            continue
        d=tuple((T0-sum(a[k:k+3])+2)%5-2 for k in range(0,9,3))
        e=(tau-sum(a[::3])+2)%5-2
        if max(map(abs,d+(e,)))<=1 and sum(d)==e:
            flows.append(a)
    C=sum(sum(x[:3])==x[3] for x in product(range(-1,2),repeat=4))
    assert len(flows)==C*r**5
    # Enumerate all affine tests on one field to obtain both probabilities.
    pop=[{x for x in range(r) if (a*x+b)%r<w} for a in range(1,r) for b in range(r)]
    rho=Q(sum(0 in u for u in pop),len(pop))
    pair=Q(sum({1,3}<=u for u in pop),len(pop))
    assert rho==Q(w,r) and pair==Q(w*(w-1),r*(r-1))
    print('balanced residuals full flows retention pair',C,len(flows),rho,pair)
    for v in range(4):
        joint={}
        auxiliary={}
        for fixed in range(512):
            if fixed&iv[v]!=iv[v]:
                continue
            I=[k for k in range(9) if fixed>>k&1]
            hist=Counter(tuple(a[k] for k in I) for a in flows)
            c=components(5,edges,fixed)
            root=int(fixed&iv[-1]==iv[-1])
            bound=W**(4-c+root)*r**(9-len(I)-5+c)
            assert max(hist.values())<=bound
            joint[fixed]=sum(n*n for n in hist.values())
            auxiliary[fixed]=Q(bound,len(flows))/rho**len(I)
        # Invert subset sums to count exact matches of ordered pairs.
        exact={}
        for k in sorted(joint,reverse=True):
            exact[k]=joint[k]-sum(z for h,z in exact.items() if h&k==k)
            assert exact[k]>=0
        assert exact[511]==len(flows) and sum(exact.values())==joint[iv[v]]
        answer=sum(n*rho**k.bit_count()*pair**(9-k.bit_count())
                   for k,n in exact.items())/(len(flows)*rho**9)**2
        assert answer<=sum(auxiliary.values())
        print('v exact_mask_counts normalized_second_moment upper',v,
              sum(bool(n) for n in exact.values()),answer,sum(auxiliary.values()))
    # The bound W²/r <= 1 is asymptotic. At this size test only the
    # fiber estimate with the extra W for an isolated root.
    assert W**2>r


def separate():
    # Subdivide K4 at all six edges and attach a root at all subdivisions.
    # Every positive vertex has ONE port. Enumerate all pinned deletions.
    from itertools import combinations
    edges=[(i+4,k) for i,e in enumerate(combinations(range(4),2)) for k in (*e,10)]
    audit(edges,10)


if __name__=='__main__':
    small()
    separate()
