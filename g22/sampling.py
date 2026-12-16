"""Check conditional laws, overlap counts and isolation without an iid row model."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial
from incidence import Curve, key, toy_table, CHAIN, dimensions, FIXED


def transfer():
    E=Curve(5,2,1,7)
    codes=[key(E,P) for P in E.points]
    colors=[z%4 for z in codes]
    P,w=17,4
    # The same affine permutations on the fixed code set in every relabeling.
    coeff=((2,0),(3,0),(5,1),(7,0))
    selected=[i for i,x in enumerate(codes) if (coeff[colors[i]][0]*x+coeff[colors[i]][1])%P<w]
    n=len(selected)
    assert 3<=n<7
    counts=Counter()
    stats=Counter()
    for perm in permutations(range(E.r)):
        pts=tuple(perm[i] for i in selected)
        counts[pts]+=1
        b=toy_table(pts,[colors[i] for i in selected],7,(1,2),CHAIN)
        stats[dimensions(b,n,7)['net']]+=1
    assert set(counts.values())=={factorial(7-n)}
    assert len(counts)*factorial(7-n)==factorial(7)
    print('permuted compressed code chosen positions',selected,'distinct lists',len(counts),
          'multiplicity',factorial(7-n),'net histogram',sorted(stats.items()))


def janson():
    # Ordered solutions for two and three slots on a split of the universe.
    r=11
    checked=0
    for k in (2,3):
        for U in ((1,),(1,3),(0,2,4,6)):
            tuples=[a for a in permutations(range(r),k)
                    if sum(x*y for x,y in enumerate(a,1))%r in U]
            assert len(tuples)<=len(U)*r**(k-1)
            # After assigning colors a value can occur at one slot only.
            for shift in (0,1):
                rows=[a for a in tuples if all((v+shift)%k==j for j,v in enumerate(a))]
                overlaps=Counter(len(set(a)&set(b)) for a,b in permutations(rows,2))
                assert not overlaps[k]
                for h in range(1,k):
                    assert overlaps[h]<=comb(k,h)*len(U)**2*r**(2*k-2-h)
                edge=[sum(1<<x for x in row) for row in rows]
                # Direct enumeration of independent Bernoulli activation, p=1/2.
                hits=[sum((e&s)==e for e in edge) for s in range(1<<r)]
                assert Q(sum(hits),1<<r)==Q(len(edge),2**k)
                assert Q(sum(v*(v-1) for v in hits),1<<r)==sum(Q(z,2**(2*k-h)) for h,z in overlaps.items())
                checked+=1
    print('colored residual sum cases',checked)


def isolation():
    r=11
    goals=(1,2)
    for family in (FIXED,CHAIN):
        # Condition on including a specified point. For Bernoulli subsets
        # of all others compare the isolation mass with Harris' product.
        world=range(r)
        edges={frozenset(i for i,v in enumerate(a) if v)
               for block in toy_table(list(world),list(world),r,goals,family) for a in block}
        for i in world:
            incident=[sum(1<<x for x in e if x!=i) for e in edges if i in e]
            count=sum(not any((s&u)==u for u in incident) for s in range(1<<r))
            assert Q(count,1<<r)>=Q(3,4)**len(incident)
        # Compare direct isolation to the one-swap variance bound on a slice.
        n=4 if family==FIXED else 3
        samples=list(combinations(world,n))
        def Z(P):
            return n-len(set().union(*(e for e in edges if e<=P)))
        z = {frozenset(P):Z(set(P)) for P in samples}
        mean=Q(sum(z.values()),len(z))
        var=sum((x-mean)**2 for x in z.values())/len(z)
        swaps=sum((v-z[(P-{i})|{j}])**2 for P,v in z.items() for i in P for j in set(world)-P)
        step=Q(swaps,len(z)*n*(r-n))
        assert var<=n*step
        print('types',len(family),'samples',len(z),'mean var mean_swap',mean,var,step)


def unique():
    # Count exactly how often a comparison sample has no nonempty small
    # support without a singleton intersection.
    r=17
    stats=Counter()
    for P in combinations(range(r),5):
        b=toy_table(P,range(5),r,(1,2),FIXED)
        rows=b[0]+b[1]
        any_small=False
        for k in (1,2,3):
            for s in combinations(range(5),k):
                if not any(sum(bool(v[i]) for i in s)==1 for v in rows):
                    any_small=True
        z=dimensions(b,5,r)
        if not any_small:
            for s in combinations(range(5),3):
                from incidence import rank
                assert rank([tuple(v[i] for i in s) for v in rows],r)==3
        stats[any_small,z['invisible']==0]+=1
    print('small obstruction, full column rank',sorted(stats.items()))


if __name__=='__main__':
    transfer()
    janson()
    isolation()
    unique()
