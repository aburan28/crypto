"""Exact optimal one-left-pair policy after a bounded number of interval refinements."""
from collections import Counter
from itertools import product
from functools import lru_cache
from fractions import Fraction as F


def policy(r,C,targets,minimum,budget):
    # Every policy partition is a disjoint union, so work with integer masses.
    win=[frozenset((t-c)%r for c in C) for t in targets]
    @lru_cache(None)
    def best(boxes,d):
        total=1
        for lo,hi in boxes:
            total*=hi-lo
        value=0
        for hits in win:
            misses=1
            for lo,hi in boxes:
                misses*=hi-lo-sum(lo<=x<hi for x in hits)
            value=max(value,total-misses)
        if d and value<total:
            for j,(lo,hi) in enumerate(boxes):
                for cut in range(lo+minimum,hi-minimum+1):
                    value=max(value,sum(best(boxes[:j]+(part,)+boxes[j+1:],d-1)
                                        for part in ((lo,cut),(cut,hi))))
        return value
    return best(((0,r),)*len(C),budget)


def experiment(r,minimum,budgets):
    n=2
    pairs=list(product(range(r),repeat=n))
    # Translate by -C[0]. Targets have the same distribution after the shift.
    targets=Counter(tuple(sorted({(-x-y)%r for x in a for y in b}))
                    for a,b in product(pairs,repeat=2))
    values=[]
    for d in budgets:
        hits=sum(weight*policy(r,(0,c),t,minimum,d)
                 for c in range(r) for t,weight in targets.items())
        h=F(hits,r**7)
        values.append(h)
        print('r',r,'min cell',minimum,'queries <=',d,'best mass',h,round(float(h),6))
    assert values==sorted(values)
    assert values[0]==1-F((r-1)**2+(r-1)*(r-2)**2,r**3)
    return values


if __name__=='__main__':
    for r in (5,7):
        coarse=experiment(r,2,[0,1,2,3])
        fine=experiment(r,1,[0,1,2,3])
        assert all(x<=y for x,y in zip(coarse,fine))
