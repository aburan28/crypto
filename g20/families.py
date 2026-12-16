"""Positive scalar chains and their transposed sum schedules. Small models."""
from fractions import Fraction
from itertools import permutations, product
from math import factorial, prod


def structure(m, t):
    assert m >= 2 and t >= 0
    l = min(m, t+1)
    sizes = tuple(m//l+int(i < m % l) for i in range(l))
    k, u = divmod(t+1-l, m-1)
    tails = (m,)*k + ((u+1,) if u else ())
    return sizes, tails


def factor(m, t):
    sizes, tails = structure(m, t)
    f = factorial(len(sizes)-1)*prod(map(factorial, tails))
    return Fraction(f, prod(map(factorial, sizes)))


def controls(m, t):
    sizes, tails = structure(m, t)
    for f in product(*(range(i) for i in range(1, len(sizes)))):
        for ps in product(*(permutations(range(h)) for h in tails)):
            yield f+sum(ps, ())


def parse(m, t, ctrl):
    sizes, tails = structure(m, t)
    l = len(sizes)
    idx = l-1
    if len(ctrl) != idx + sum(tails):
        raise ValueError("wrong control length")
    f = ctrl[:idx]
    if any(x < 0 or x >= j for j, x in enumerate(f, 1)):
        raise ValueError("invalid parent")
    layers = []
    for h in tails:
        p = ctrl[idx:idx+h]
        if sorted(p) != list(range(h)):
            raise ValueError("invalid permutation")
        idx += h
        layers.append(p)
    return sizes, f, layers


def weights(m, t, ctrl):
    sizes, f, layers = parse(m, t, ctrl)
    a = [1]
    for j in f:
        a.append(a[-1]+a[j])
    a = [x for x, k in zip(a, sizes, strict=True) for _ in range(k)]
    for p in layers:
        base = a[-len(p):]
        acc = 0
        for j, h in enumerate(p):
            acc += base[h]
            a[j-len(p)] = acc
    return tuple(a)


def decode(m, t, a):
    """Inverse on positive integer outputs, including partial final layers."""
    sizes, tails = structure(m, t)
    v, word = list(a), ()
    for h in reversed(tails):
        tail = v[-h:]
        d = [tail[0]]+[y-x for x, y in zip(tail, tail[1:])]
        v[-h:] = prior = sorted(d)
        word = tuple(prior.index(x) for x in d)+word
    base = sorted(set(v))
    assert len(base) == len(sizes) and base[0] == 1
    assert [v.count(x) for x in base] == list(sizes)
    f = tuple(base[:i].index(base[i]-base[i-1]) for i in range(1, len(base)))
    return f+word


def plan(m, t, ctrl):
    """Input wire numbers are 0..m-1. Gate j creates wire m+j."""
    sizes, f, layers = parse(m, t, ctrl)
    gates = []

    def add(i, j):
        assert 0 <= i < m+len(gates) and 0 <= j < m+len(gates)
        gates.append((i, j))
        return m+len(gates)-1

    slots = list(range(m))
    for p in reversed(layers):
        h = len(p)
        tail = slots[-h:]
        acc = tail[-1]
        slots[p[-1]-h] = acc
        for i in range(h-2, -1, -1):
            acc = add(acc, tail[i])
            slots[p[i]-h] = acc
    start, regs = 0, []
    for k in sizes:
        v = slots[start]
        for j in range(start+1, start+k):
            v = add(v, slots[j])
        regs.append(v)
        start += k
    for i in range(len(regs)-1, 0, -1):
        for dst in (i-1, f[i-1]):
            regs[dst] = add(regs[dst], regs[i])
    assert len(gates) == m-1+t and regs[0] == m+len(gates)-1
    return tuple(gates)


def evaluate(values, gates, add):
    wires = list(values)
    for i, j in gates:
        wires.append(add(wires[i], wires[j]))
    return wires


def threshold(N, r, m, H, F):
    """Integer rounding including the factorial denominator."""
    assert 0 < N <= H and F > 0
    q = Fraction(H,N)**m*r/F
    target = -(-q.numerator//q.denominator)
    lo, hi = 0, 1 << ((target.bit_length()+m-1)//m)
    if hi > H:
        hi = H
        assert hi**m >= target
    while hi-lo > 1:
        w = (lo+hi)//2
        if w**m >= target:
            hi = w
        else:
            lo = w
    return hi
