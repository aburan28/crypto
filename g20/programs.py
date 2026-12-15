"""Independently enumerate signed group programs and scalar chains."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod
from families import controls, weights, plan, evaluate, decode, factor


def normalize(v, r):
    return min(v, tuple(-x % r for x in v))


def programs(m, g, r):
    # Store sets of available sign classes. Computing an already available
    # class or zero cannot enlarge the set. Include cancellations as outputs.
    units = frozenset(tuple(int(i == j) for j in range(m)) for i in range(m))
    frontier = {units}
    outputs = {v for v in units if all(v)}
    smaller = set(units)
    for step in range(1, g+1):
        nxt, killed = set(), set()
        for state in frontier:
            for x, y in combinations_with_replacement(state, 2):
                for sign in (-1, 1):
                    v = normalize(tuple((a+sign*b) % r for a,b in zip(x,y)), r)
                    if all(v):
                        outputs.add(v)
                    else:
                        killed.add(v)
                        smaller.add(v)
                    if step < g and any(v) and v not in state:
                        nxt.add(state | {v})
        if step >= m-1:
            both = outputs | {tuple(-x % r for x in v) for v in outputs}
            support = Counter(sum(z != 0 for z in v) for v in smaller)
            for j in range(1,m):
                possible = scalar(j, step+1-j, r)
                assert 2*support[j] == comb(m,j)*len(possible)
                assert all(tuple(z for z in v if z) in possible for v in smaller
                           if sum(z != 0 for z in v)==j)
            assert support[0] == 1
            yield step+1-m, both, len(killed)
        frontier = nxt


def scalar(m, t, r):
    states = {frozenset((1,))}
    for _ in range(t):
        nxt = set(states)
        for a in states:
            for x,y,s in product(a,a,(-1,1)):
                z = (x+s*y) % r
                if z:
                    nxt.add(a | {min(z,r-z)})
        states = nxt
    outputs = set()
    for a in states:
        outputs.update(product(a | {r-z for z in a}, repeat=m))
    return outputs


def bound(m, t):
    return sum(Fraction((4*(u+1)**2)**u*(2*u+2)**m, factorial(u)) for u in range(t+1))


def signed():
    print('m t r labelled_outputs effective_F vanishing_classes_last_step')
    for m,g in ((2,4),(3,4),(4,4)):
        for r in (3,7,37):
            for t,vs,killed in programs(m,g,r):
                assert vs == scalar(m,t,r)
                assert len(vs) <= bound(m,t)
                for ctrl in controls(m,t):
                    a = tuple(z % r for z in weights(m,t,ctrl))
                    assert not all(a) or a in vs
                print(m,t,r,len(vs),Fraction(len(vs),factorial(m)),killed)


def constructed():
    print('m t controls distinct assignments F')
    for m in range(2,7):
        for t in range(2*m-1 if m <= 5 else m+2):
            seen = set()
            basis = [tuple(int(i==j) for j in range(m)) for i in range(m)]
            def plus(x,y):
                return tuple(a+b for a,b in zip(x,y))
            for ctrl in controls(m,t):
                a = weights(m,t,ctrl)
                assert a == tuple(sorted(a)) and a[-1] <= 2**t
                assert ctrl == decode(m,t,a)
                assert a == evaluate(basis,plan(m,t,ctrl),plus)[-1]
                assert a not in seen
                seen.add(a)
            F = sum(Fraction(1,prod(map(factorial,Counter(a).values()))) for a in seen)
            assert F == factor(m,t) and F*factorial(m) <= bound(m,t)
            print(m,t,len(seen),int(F*factorial(m)),F)
    print('wrap m=3 t=4 r nominal zero repeats valid_multisets effective_F')
    for r in (3,5,7,11,13,17):
        tuples = [tuple(sorted(z % r for z in weights(3,4,c))) for c in controls(3,4)]
        valid = set(a for a in tuples if all(a))
        F = sum(Fraction(1,prod(map(factorial,Counter(a).values()))) for a in valid)
        print(r,len(tuples),sum(0 in a for a in tuples),sum(len(set(a))<3 for a in tuples),
              len(valid),F)
        if r <= 7:
            assert F < factor(3,4)


if __name__ == '__main__':
    signed()
    constructed()
