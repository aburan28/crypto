"""Exhaustive one-orientation calculation on an abstract additive group."""
from itertools import product
from collections import Counter, defaultdict
from fractions import Fraction as F


def partitions(r, keys=(0,)):
    if len(keys)==r:
        yield keys
    else:
        for i in range(max(keys)+2):
            yield from partitions(r,keys+(i,))


def experiment(r=5,n=2):
    pairs = list(product(range(r),repeat=n))
    cases = 0
    for tag in partitions(r):
        size = Counter(tag)
        K = F(r,min(size.values()))
        bags = defaultdict(list)
        for d in pairs:
            bags[tuple(tag[x] for x in d)].append(d)
        for t in range(r):
            centered = Counter()
            for c in pairs:
                for colors, ds in bags.items():
                    estimate = sum(F(1,size[u]) for a in c for u in colors if tag[(t-a)%r]==u)
                    actual = [sum((a+b)%r==t for a in c for b in d) for d in ds]
                    assert estimate == F(sum(actual),len(ds))
                    centered[estimate*r/(n*n)-1] += len(ds)
            assert sum(centered.values()) == r**(2*n)
            for k in (1,2,3):
                mom = sum(a**(2*k)*b for a,b in centered.items())/r**(2*n)
                if K <= n*n:
                    assert mom <= ((2*k)**4*4*K/n**2)**k
                if k == 1:
                    assert mom == F(len(size)-1,n*n)
            if t==0:
                baseline = centered
            else:
                assert centered==baseline
        cases+=1
        if tag in [(0,0,0,0,0),(0,0,1,1,1),tuple(range(r))]:
            print('tag',tag,'variance',F(len(size)-1,n*n),'max relative multiplicity',max(centered)+1)
    print('partitions',cases,'raw target, C, D cases',cases*r**(1+2*n))
    assert cases == 52


def selection(r=5,n=2):
    pairs = list(product(range(r),repeat=n))
    for tag in [(0,)*r,(0,0,1,1,1),tuple(range(r))]:
        hits=possible=work=0
        for c in pairs:
            tables=defaultdict(Counter)
            for d in pairs:
                tables[tuple(tag[x] for x in d)].update({(x+y)%r for x in c for y in d})
            for a,b in product(pairs,repeat=2):
                targets = [(-x-y)%r for x in a for y in b]
                for table in tables.values():
                    hits += max(table[t] for t in targets)
            for d in pairs:
                right = {(x+y)%r for x in c for y in d}
                for a,b in product(pairs,repeat=2):
                    possible += any((-x-y)%r in right for x in a for y in b)
                    work+=1
        assert work==r**(4*n) and hits<=possible
        if len(set(tag))==1:
            assert hits==work*F(73,125)
        if len(set(tag))==r:
            assert hits==possible
        print('tag',tag,'optimal one-pair point hits',hits,'available',possible,'vectors',work)


if __name__=='__main__':
    experiment()
    selection()
