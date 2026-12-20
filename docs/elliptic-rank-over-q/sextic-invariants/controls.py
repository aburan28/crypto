"""Evaluate candidate characters at degree-one primes and test dual fixed rows."""
from itertools import product
from math import isqrt
import ast
import sys


def span(rows):
    vectors = {0}
    for row in rows:
        vectors |= {v ^ row for v in vectors}
    return vectors


def prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p)+1))


def signs(p, duplicate=False):
    m = 7*p
    vectors = []
    for ell in range(5, 250):
        if not prime(ell) or (m*313*23) % ell == 0:
            continue
        for r in range(ell):
            if (r**3+r+9) % ell or pow(m*r, (ell-1)//2, ell) != 1:
                continue
            labels = [-r, -r if duplicate else 8-r] + ([p] if p > 1 else [])
            bits = [pow(a, (ell-1)//2, ell) == ell-1 for a in labels]
            vectors.append(sum(int(b) << i for i, b in enumerate(bits)))
    return span(vectors)


lines = open(sys.argv[1], encoding="ascii").read().splitlines()
if len(lines) != 3:
    raise ValueError(lines)
for line, p in zip(lines, (1, 17, 113)):
    num, cyc, mat, ideal = line.split("|")
    orders = ast.literal_eval(cyc)
    n = len(orders)
    rows = [ast.literal_eval("["+s+"]") for s in mat[1:-1].split(";")]
    v = ast.literal_eval(ideal.rstrip("~"))
    if int(num) != p or len(rows) != n or any(len(r) != n for r in rows):
        raise ValueError(line)
    fixed = []
    for u in product([0, 1], repeat=n):
        if all(sum(a*r[j] for a, r in zip(u, rows)) % 2 == u[j] for j in range(n)):
            fixed.append(u)
    size = len(fixed)
    if size != 2**(2+int(p>1)) or size != len(signs(p)):
        raise ValueError("fixed character basis", p)
    if any(v) != (size < 2**n) or any(sum(a*b for a,b in zip(u,v))%2 for u in fixed):
        raise ValueError("transfer test", p)
    if len(signs(p, True))*2 != size or (p == 17 and size == 2**n):
        raise ValueError("duplicate point or missing transfer undetected")
    if size//(1+int(p>1)) != 4:
        raise ValueError("incorrect residual size")
    print("p =", p, "fixed characters", size, "after normalization 4")
