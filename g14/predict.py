"""Exact exhaustive predictors and two independent cube formulas on small inputs."""
from collections import Counter
from itertools import product
from math import prod
from bank import Bank, Curve, bit, code


def polys(B,quadratic):
    # Omitting complements is harmless for queries with arbitrary answer tables.
    linear = [sum(bit(x,i) << x for x in range(1 << B)) for i in range(B)]
    basis = list(linear)
    if quadratic:
        basis += [a & b for i,a in enumerate(linear) for b in linear[:i]]
    vals = [0]
    for phi in basis:
        vals += [v ^ phi for v in vals]
    assert len(set(vals)) == len(vals)
    return vals


def errors(N, f, queries):
    whole = (1 << N)-1
    # Minority counts minimize mistakes after conditioning on answers.
    leaf = [min((f & m).bit_count(),(m & ~f).bit_count()) for m in range(1 << N)]
    one = min(leaf[q]+leaf[whole^q] for q in queries)
    two = adaptive = one
    for a in queries:
        a0 = whole ^ a
        left = right = N
        for b in queries:
            l = leaf[a0 & b]+leaf[a0 & ~b]
            r = leaf[a & b]+leaf[a & ~b]
            left,right = min(left,l), min(right,r)
            two = min(two,l+r)
        adaptive = min(adaptive,left+right)
    assert 0 <= adaptive <= two <= one
    return one,two,adaptive


def squares(F):
    n = len(F)
    return sum(sum(F[x]*F[x^a]*F[x^b]*F[x^a^b] for x in range(n))**2
               for a,b in product(range(n),repeat=2))


def raw_cube(F):
    n = len(F)
    return sum(prod(F[x^d] for d in (0,a,b,c,a^b,a^c,b^c,a^b^c))
               for x,a,b,c in product(range(n), repeat=4))


def parity(a,x):
    return (-1)**((a & x).bit_count())


def check():
    B, H = 3,4
    E = Curve(7,1,1,5)
    outputs = [code(E,p) for p in E.points]
    n, r = 1 << B, E.r
    lin, quads = polys(B,False), polys(B,True)
    hist = Counter()
    contrasts = cubes = sign1 = joint1 = 0
    for w in product(range(r),repeat=B):
        v = Bank(E,[E.points[j] for j in w],1,H,True)
        ys = [outputs[sum(a*bit(z,j) for j,a in enumerate(w)) % r] for z in range(n)]
        f = sum((y & 1) << i for i,y in enumerate(ys))
        a,b = errors(n,f,lin),errors(n,f,quads)
        hist[a,b] += 1
        contrasts += b[0] < a[0]
        # Sign bias, centered by the actual product-law mean 1/r.
        signF = [r*parity(1,y)-1 for y in ys]
        assert (max(abs(sum(parity(q,1 << z)*signF[z] for z in range(n)))
                    for q in quads)**8 <= squares(signF)*n**4)
        sign1 += b[0] == 0
        # Every character of the mixed transformed target. Subtract its
        # conditional product-law expectation at each fixed address.
        exact_single = False
        for mask in range(1 << H):
            F = [r*parity(mask,v.target(z,y))-
                 sum(parity(mask,v.target(z,t)) for t in outputs) for z,y in enumerate(ys)]
            C = raw_cube(F)
            assert C == squares(F)
            peak = max(abs(sum((-1)**bit(q,z)*F[z] for z in range(n))) for q in quads)
            assert peak**8 <= C*n**4
            cubes += 1
            if mask:
                # A W-dependent quadratic combined with mixed target parities
                # can define a valid one-bit equation in the smallest case.
                truth = sum((parity(mask,v.target(z,y)) < 0) << z for z,y in enumerate(ys))
                exact_single |= truth in quads or (truth ^ ((1 << n)-1)) in quads
        joint1 += exact_single
    assert 0 < sign1 < r**B and contrasts
    print('optimal mistakes (one,two,adaptive depth two) over all order-five weights')
    for (a,b), count in sorted(hist.items()):
        print('linear',a,'quadratic',b,'instances',count)
    print('quadratic improves one query',contrasts,'exact sign',sign1,
          'at least one mixed equation',joint1)
    print('two cube sums match',cubes,'mixed correlations checked',cubes*len(quads))
    # Explicit separation for adaptive vs simultaneous queries, using
    # linear queries on a sign function with a quadratic selector.
    selector = sum(bit(x,1+bit(x,0)) << x for x in range(n))
    assert errors(n,selector,lin) == (2,2,0)
    assert errors(n,selector,quads) == (0,0,0)
    print('selector control: two adaptive linear queries or one quadratic, both exact')


if __name__ == '__main__':
    check()
