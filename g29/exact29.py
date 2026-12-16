"""All small affine populations and finite rank-prefix checks."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import product


def prefixes():
    r,P,w,k=3,5,3,2
    # Vary the prescribed uneven coding and the affine permutations.
    code=(0,2,3)
    images=[tuple((a*x+c)%P for x in code) for a in range(1,P) for c in range(P)]
    accepted=[[(x,y) for x,y in enumerate(f) if y<w] for f in images]
    hist=[Counter() for _ in range(3)]
    cells=Counter()
    n=cases=0
    for seed in product(accepted,repeat=4):
        rows=defaultdict(list)
        for ax,bx,cx,dx in product(*seed):
            target=(ax[0]+bx[0]+cx[0]+dx[0])%r
            rows[target,ax[1],bx[1]].append((cx[1],dx[1]))
        cases+=r
        for key,suffix in rows.items():
            n+=len(suffix)
            for e in range(k+1):
                h=Counter(x>>e for x,y in suffix)
                assert len(suffix)==sum(h.values())
                hist[e].update(h.values())
        for e in range(3):
            cells[e]+=r*len(seed[0])*len(seed[1])*2**(k-e)
    assert Q(n,cases)==Q(r**3*w**4,P**4)
    print('cases words mean',cases,n,Q(n,cases))
    for e,c in enumerate(hist):
        pairs=sum(x*(x-1)*v for x,v in c.items())
        groups=Counter(y>>e for y in range(w))
        # Both changed suffix coordinates must change, with one
        # of the r-1 nonzero differences and its opposite.
        expected=Q((r-1)*sum(x*(x-1) for x in groups.values())*(w-1),w*(P-1)**2)
        assert Q(pairs,n)==expected
        upper=Q(2**e,r)*(1+Q(w*r,P))
        assert expected<=upper
        assert sum(x*v for x,v in c.items())==n
        print('low_bits empty singleton multi spoiled pair_ratio upper',
              e,cells[e]-sum(c.values()),c[1],sum(c.values())-c[1],
              n-c[1],expected,upper)


def slopes():
    # Every subset of four visible words, including empty, collisions,
    # zero slopes and wraparound at the edge of the interval.
    M=37
    words=(0,2,7,15)
    total=singles=lost=0
    for mask in range(16):
        T=[x for j,x in enumerate(words) if mask>>j&1]
        w=M//(4*max(1,len(T)))
        safety=Counter()
        for a in range(M):
            safe={x for x in T if all(min((a*(x-z))%M,(a*(z-x))%M)>=w
                                       for z in T if z!=x)}
            safety.update(safe)
            for c in range(M):
                kept=[x for x in T if (a*x+c)%M<w]
                total+=1
                singles+=len(kept)==1
                if len(kept)>1:
                    assert not safe.intersection(kept)
                    lost+=1
        assert all(safety[x]*2>=M for x in T)
    print('slope cases singleton multiple',total,singles,lost)
    # Reusing zero as the sole slope can make isolation impossible.
    assert all(sum((0*x+c)%M<1 for x in words)!=1 for c in range(M))


if __name__=='__main__':
    prefixes()
    slopes()
