#!/usr/bin/env python3
"""Exact degrees of Semaev summation polynomials S_3, S_4 (symbolic) and S_5
(degree in x1 after specialising x2..x5 to fixed field elements mod a prime).
Deterministic: no randomness; specialisation values are fixed constants."""
import json, sympy as sp
a, b = sp.symbols('a b')
x = sp.symbols('x1:7'); X = sp.Symbol('X')
def S3(u, v, w):
    return (u - v)**2 * w**2 - 2*((u + v)*(u*v + a) + 2*b)*w + (u*v - a)**2 - 4*b*(u + v)
out = {}
s3 = sp.expand(S3(x[0], x[1], x[2]))
out['S3'] = {'deg_per_var': [sp.degree(s3, v) for v in x[:3]], 'total_deg': sp.Poly(s3, *x[:3]).total_degree()}
s4 = sp.expand(sp.resultant(S3(x[0], x[1], X), S3(x[2], x[3], X), X))
P4 = sp.Poly(s4, *x[:4])
out['S4'] = {'deg_per_var': [P4.degree(v) for v in x[:4]], 'total_deg': P4.total_degree(), 'terms': len(P4.terms()),
             'symmetric_check_x1x3': sp.expand(s4 - s4.subs({x[0]: x[2], x[2]: x[0]}, simultaneous=True)) == 0}
# S5 degree in x1: Res_X(S4(x1,x2,x3,X), S3(x4,x5,X)) at a=-3,b=40 mod q, x2..x5 fixed
q = 1000003; vals = {a: -3, b: 40, x[1]: 11, x[2]: 29, x[3]: 101, x[4]: 7}
s4X = sp.Poly(sp.resultant(S3(x[0], x[1], x[5]), S3(x[2], X, x[5]), x[5]).subs(vals), x[0], X, modulus=q)
s3X = sp.Poly(S3(x[3], x[4], X).subs(vals), X, modulus=q)
r = sp.resultant(s4X.as_expr(), s3X.as_expr(), X)
out['S5_specialised'] = {'deg_x1': sp.Poly(r, x[0], modulus=q).degree(), 'q': q, 'specialisation': {str(k): v for k, v in vals.items()}}
print(json.dumps(out, indent=1, default=int))
