"""Verify exact finite inequalities for the proof and the full-pool rank formula."""
from fractions import Fraction as F
from math import comb, factorial, prod
from itertools import product
from weighted import threshold, symmetry, merged, rank


def predicted(n, k, weights, r):
    m = len(weights)
    if k < m:
        return 0
    if k == m and len({x % r for x in weights}) == 1:
        return n-m+1
    return n-int(sum(weights) % r == 0)


def test_ranks():
    checked = 0
    for r in (5, 7):
        for m in (2, 3):
            for n in range(m, 6):
                for k in range(1, n+1):
                    # One or several duplicated colors, two different shapes.
                    for color in ([i % k for i in range(n)], list(range(k))+[0]*(n-k)):
                        candidates = [v for v in product(range(n), repeat=m)
                                      if len({color[i] for i in v}) == m]
                        for weights in product(range(1, r), repeat=m):
                            rows = set(merged(v, weights, n, r) for v in candidates)
                            assert rank(rows, r) == predicted(n, k, weights, r)
                            assert len(rows)*symmetry(weights, r) == len(candidates)
                            checked += 1
    print('pool-rank and formal orbit checks', checked)


def ceil_log2(z):
    k = z.numerator.bit_length()-z.denominator.bit_length()
    return k+int(z > F(2)**k)


def finite(r, m, groups, enlarge):
    # A prime is unnecessary for evaluating these numerical inequalities.
    h = 2**(r.bit_length()+1)+1
    J = prod(factorial(j) for j in groups)
    w = threshold(r, m, h, J if enlarge else 1)
    L = F(w*r, h)
    x = L**m/(r*J)
    n = -(-(1+F(1, m))*L//1)
    D = F(prod(comb(n+j-1, j) for j in groups), r)
    K = 1 << (16*m*m-1).bit_length()
    alpha = 1-comb(m, 2)*(F(4, K)+F(1, r))
    eta = sum(F(comb(m, j)**2*factorial(j), 1)/L**j for j in range(m+1))
    assert L >= 64*m*m and D < 4*x and alpha >= F(3, 4) and eta < 2 and x <= 2
    prob = (alpha-F(1, 4))**2/eta-(1+eta*x)/100-F(m*m, 1)/L
    assert prob >= F(1, 20)
    B = -(-3200*(n+1)/x//1)
    assert F(B)*x/1600 >= 2*(n+1)
    print(r.bit_length(), m, 'J', J, 'enlarged', int(enlarge),
          'ceil_log2 cap x B', ceil_log2(F(n)), ceil_log2(x), ceil_log2(F(B)),
          'good lower ppm', int(prob*10**6))


if __name__ == '__main__':
    test_ranks()
    for b, m in ((256, 4), (512, 8), (1024, 16), (4096, 32)):
        for groups, boost in (([1]*m, False), ([2]*(m//2), False),
                              ([m], False), ([m], True)):
            finite(2**b-1, m, groups, boost)
