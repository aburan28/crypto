"""Directly enumerate within-block functionals and tag projections."""
from collections import Counter
from itertools import combinations, permutations, product
from incidence import dimensions, CHAIN, FIXED, toy_table, netrank
from panel22 import modular_rank


def dot(x,y,r):
    return sum(u*v for u,v in zip(x,y,strict=True))%r


def check():
    # Exhaust all masks of three coordinates in the toy order-five group.
    r,n=5,3
    stats = Counter()
    for P in combinations(range(r),n):
        for family in (FIXED,CHAIN):
            full = toy_table(P,range(n),r,range(r),family)
            for y in range(r):
                expected = set()
                for a in family:
                    for v in permutations(a):
                        if dot(P,v,r)==y:
                            expected.add(v)
                assert set(full[y])==expected
            for goals in combinations(range(r),2):
                b = [full[y] for y in goals]
                z = dimensions(b,n,r)
                assert z==dimensions(b,n,r,modular_rank)
                # Evaluate every label vector on every row directly.
                values = set()
                count = zero = 0
                for c in product(range(r),repeat=n):
                    pools = [{dot(c,a,r) for a in block} for block in b if block]
                    if any(len(p)>1 for p in pools):
                        continue
                    count += 1
                    v = tuple(next(iter(p)) for p in pools)
                    values.add(v)
                    zero += not any(v)
                assert count==r**z['ann'] and zero==r**z['invisible']
                assert len(values)==r**z['evaldim']
                rows,tags = [],[]
                for j,block in enumerate(b):
                    rows.extend(block)
                    tags.extend([j]*len(block))
                assert z['net']==netrank(rows,tags,len(goals),r)
                if family==FIXED:
                    # A single nonempty identity tag is exceptional only if
                    # its rows have no fixed nonzero total.
                    assert z['net']==0
                else:
                    stats['mixed_hit'] += bool(z['net'])
                stats['examples'] += 1
                stats['missing'] += z['active']<2
    print('labels',sorted(stats.items()))


def direct():
    # All possible coefficient vectors on the available rows. Include
    # repeated target values, empty tags and cancellations.
    r,n=5,3
    stats = Counter()
    for P in combinations(range(r),n):
        full = toy_table(P,range(n),r,range(r),FIXED)
        for g in product(range(r),repeat=3):
            blocks = [full[y] for y in g]
            z = dimensions(blocks,n,r)
            reachable = {(0,)*(n+3)}
            for j,b in enumerate(blocks):
                for v in b:
                    a = v+tuple(int(i==j) for i in range(3))
                    reachable = {tuple((x+c*y)%r for x,y in zip(row,a))
                                 for row in reachable for c in range(r)}
            tags = {u[n:] for u in reachable if not any(u[:n])}
            assert len(tags)==r**z['net']
            assert all(dot(g,t,r)==0 and sum(t)%r==0 for t in tags)
            stats[z['net']] += 1
    print('projection dimension counts',sorted(stats.items()))


def adverse():
    r=13
    goal_count = 0
    for P in combinations(range(r),5):
        # Exhaust two distinct nonzero fixed-weight tags with plenty of rows.
        b = toy_table(P,range(5),r,(1,2),FIXED)
        z = dimensions(b,5,r)
        if min(map(len,b))>0 and z['rows']>5:
            assert not z['net']
            goal_count += 1
    print('fixed two tag overfull failures',goal_count)
    # Same list, using only one low-bit bucket kills every witness.
    points = list(range(8))
    codes = [i*256 for i in points]
    assert max(codes)<2053 and len(set(codes))==len(points)
    assert all(2053%j for j in range(2,46))
    for colors in ([c%256 for c in codes],list(range(8))):
        z=dimensions(toy_table(points,colors,r,(1,2),CHAIN),8,r)
        print('occupied',len(set(colors)),'chain',z)
        assert bool(z['net']) == (len(set(colors))>1)


if __name__=='__main__':
    check()
    direct()
    adverse()
