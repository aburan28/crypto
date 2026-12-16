"""Exact moments of the whole fiber, overlaps and net events on toy groups."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial, prod
from common import Curve, Pool, controls, key, mask, netrank, overlap, rank, weights


def arrays(codes,colors,H,w,K):
    law = {0:1}
    for k in range(K):
        slot = [i for i,z in enumerate(colors) if z==k]
        local = Counter(sum(1<<i for i in slot if (a*codes[i]+b)%H<w)
                        for a in range(1,H) for b in range(H))
        law = {s|t:v*u for s,v in law.items() for t,u in local.items()}
    assert sum(law.values())==(H*(H-1))**K
    return law


def public(fixed):
    E = Curve(5,2,1,7)
    r,H,w,K,m = E.r,17,5,4,3
    codes = [key(E,x) for x in E.points]
    colors = [z%K for z in codes]
    law = arrays(codes,colors,H,w,K)
    total = sum(law.values())
    stats = Counter()
    for s,count in law.items():
        pts = [i for i in range(r) if s>>i&1]
        table = Pool(E,pts,[colors[i] for i in pts],m,2,fixed)
        groups = [table.fibers.get(y,[]) for y in E.points]
        within = [rank(A,r) for A in groups]
        for i,A in enumerate(groups):
            stats['rows'] += count*len(A)
            stats['K2'] += count*len(A)**2
            stats['H'] += count*overlap(A)
            for j in range(i,r):
                C = groups[j]
                mult = count*(1+(i!=j))
                D = rank(A+C,r)<len(A+C)
                if D:
                    net = netrank(A+C,[0]*len(A)+[1]*len(C),2,r)>0
                    stats['net' if net else 'neutral'] += mult
                    stats['within_rank_defect'] += mult*(within[i]<len(A) or within[j]<len(C))
                    if not overlap(A) and not overlap(C):
                        a,b = (set().union(*(set(h for h,v in enumerate(row) if v) for row in pool))
                               for pool in (A,C))
                        assert len(a&b)>=2
                        stats['outside'] += mult
    # Independent point-index oracle, computing joint inclusion without
    # enumerating any restricted lists. Include same-support collisions.
    full = {}
    for c in controls(m,2):
        a = weights(m,2,c)
        if fixed and a!=(1,2,3):
            continue
        for t in permutations(range(r),m):
            if len({colors[i] for i in t})==m:
                v = tuple(a[t.index(i)] if i in t else 0 for i in range(r))
                full[v] = (frozenset(t),sum(x*j for j,x in enumerate(v))%r)
    rho = Q(w,H)
    p2 = Q(w*(w-1),H*(H-1))
    pair = shared = same = 0
    for (v,(s,y)),(u,(t,z)) in product(full.items(),repeat=2):
        if y!=z:
            continue
        occ = Counter(colors[i] for i in s|t)
        assert max(occ.values())<=2
        p = prod(rho if j==1 else p2 for j in occ.values())
        pair += p
        if u!=v:
            shared += p*len(s&t)**2
            same += (s==t)
    assert stats['rows']==total*len(full)*rho**m
    assert stats['K2']==pair*total and stats['H']==shared*total
    L = rho*r
    x = L**m*(1 if fixed else 2)/r
    eta = [comb(m,j)**2*factorial(j)/L**j for j in range(m+1)]
    assert pair/r <= x+x*x*sum(eta)
    assert shared/r <= x*x*sum(j*j*v for j,v in enumerate(eta))
    print('fixed' if fixed else 'chain','seed_arrays x two_targets',total*r*r,
          'full rows same-support equal ordered pairs',len(full),same)
    print('single K K2 H',Q(stats['rows'],r*total),pair/r,shared/r)
    print('net neutral_only within_rank_defect no_within_overlap_defect',
          *(Q(stats[k],r*r*total) for k in ('net','neutral','within_rank_defect','outside')))


def adverse():
    # For every possible prehash on the collapsed injective code, evaluate
    # all admissible unordered three-point supports.
    r,K,H = 7,4,29
    codes = [K*i for i in range(r)]
    assert len({c%K for c in codes})==1
    counts = Counter()
    for a in range(1,H):
        for b in range(H):
            colors = [(a*c+b)%H%K for c in codes]
            sets = [t for t in combinations(range(r),3) if len({colors[i] for i in t})==3]
            counts[len(sets)] += 1
    assert sum(counts.values()) == H*(H-1)
    print('collapsed code distinct triples 0 prehashed unordered triples',sorted(counts.items()))
    # Three specified inputs in one bucket in arithmetic progression.
    # Use K=256, low bits all zero, and a prime larger than the codes.
    H,w = 1031,10
    assert all(H%j for j in range(2,33))
    codes = [0,256,512]
    hits = [sum((a*x+b)%H<w for x in codes) for a in range(1,H) for b in range(w)]
    p = Q(hits.count(3),H*(H-1))
    assert p > Q(w,H)**3
    print('H w triple product inflation',H,w,p,Q(w,H)**3,p/Q(w,H)**3)


if __name__ == '__main__':
    public(True)
    public(False)
    adverse()
