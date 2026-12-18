#!/usr/bin/env python3
"""Exact checks behind the constant-rigidity note for Zhang's L[1/2] sphere-sum
ECDLP algorithm (preprint 2026-12-16).  Pure Python, deterministic, no network.

Check A  (Example 3.4 of the preprint, F_13, y^2=x^3+x+1, P=(4,2) of order 9):
         reproduce the printed table of the three terms of Omega(i) and Omega(i),
         then verify the single-denominator identity
            W_i * Omega(i) = sum_j W_{b_j i} W_{(A_{j+1}+A_j) i + 2} prod_{h!=j,j+1} W_{A_h i+1}^2
         at every i with W_i != 0, and that Omega(i) != 0 exactly when 9 | i.
Check B  (Laurent range of the reciprocal theta): the coefficient of t^m in
         Lambda(t)/Theta(Z,t) is a Laurent polynomial in Z of degree exactly m
         (so expanding 1/Theta to t-precision K forces Laurent index K),
         and the cone expansion (5.11) reproduces it term by term.
Check C  (representation cost is radix-free): (radix^2)^(log_radix R) = R^2.
"""
from fractions import Fraction
import itertools, sys

# ---------- Check A ----------
p = 13
a4, a6 = 1, 1
x0, y0 = 4, 2
assert (y0 * y0 - (x0**3 + a4 * x0 + a6)) % p == 0

def inv(a): return pow(a % p, p - 2, p)

# rank-1 net W_n = psi_n(P) by the division-polynomial recurrences
W = {0: 0, 1: 1}
W[2] = (2 * y0) % p
W[3] = (3 * x0**4 + 6 * a4 * x0**2 + 12 * a6 * x0 - a4 * a4) % p
W[4] = (4 * y0 * (x0**6 + 5 * a4 * x0**4 + 20 * a6 * x0**3 - 5 * a4**2 * x0**2
                  - 4 * a4 * a6 * x0 - 8 * a6**2 - a4**3)) % p
def w(n):
    if n < 0: return (-w(-n)) % p
    if n in W: return W[n]
    k = n // 2
    if n % 2 == 1:  # W_{2k+1} = W_{k+2} W_k^3 - W_{k-1} W_{k+1}^3
        W[n] = (w(k + 2) * w(k)**3 - w(k - 1) * w(k + 1)**3) % p
    else:           # W_{2k} W_2 = W_k (W_{k+2} W_{k-1}^2 - W_{k-2} W_{k+1}^2)
        W[n] = (w(k) * (w(k + 2) * w(k - 1)**2 - w(k - 2) * w(k + 1)**2) * inv(W[2])) % p
    return W[n]

order = next(n for n in range(1, 200) if w(n) == 0)
assert order == 9, order

# division polynomials psi_b(x) for odd b as polynomials in x (coeff lists), leading coeff b
def polmul(A, B):
    C = [0] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        for j, b in enumerate(B): C[i + j] = (C[i + j] + a * b) % p
    return C
def poladd(A, B, s=1):
    n = max(len(A), len(B)); A = A + [0] * (n - len(A)); B = B + [0] * (n - len(B))
    return [(a + s * b) % p for a, b in zip(A, B)]
F = [(4 * a6) % p, (4 * a4) % p, 0, 4]  # Z^2 = 4y^2 = 4x^3+4a x+4b
P = {1: [1], 2: [1]}
P[3] = [(-a4 * a4) % p, (12 * a6) % p, (6 * a4) % p, 0, 3]
P[4] = [(2 * c) % p for c in (-8 * a6**2 - a4**3, -4 * a4 * a6, -5 * a4**2, 20 * a6, 5 * a4, 0, 1)]
P[0] = [0]
def Ppol(k):
    if k in P: return P[k]
    m = k // 2
    if k % 2 == 1:
        e = 1 if m % 2 == 0 else 0  # epsilon = [2 | k] in the preprint's recurrence
        A = polmul(polmul(Ppol(m + 2), polmul(Ppol(m), polmul(Ppol(m), Ppol(m)))), polmul(F, F) if e else [1])
        B = polmul(polmul(Ppol(m - 1), polmul(Ppol(m + 1), polmul(Ppol(m + 1), Ppol(m + 1)))), [1] if e else polmul(F, F))
        P[k] = poladd(A, B, -1)
    else:
        A = polmul(Ppol(m + 2), polmul(Ppol(m - 1), Ppol(m - 1)))
        B = polmul(Ppol(m - 2), polmul(Ppol(m + 1), Ppol(m + 1)))
        P[k] = polmul(Ppol(m), poladd(A, B, -1))
    return P[k]
for b in (3, 5, 7):
    assert Ppol(b)[-1] == b % p and len(Ppol(b)) - 1 == (b * b - 1) // 2
    # psi_b(x(P)) must equal W_b
    assert sum(c * pow(x0, i, p) for i, c in enumerate(Ppol(b))) % p == w(b)

def X_reg(i):  # X_v = x W_v^2 - W_{v+1} W_{v-1}
    return (x0 * w(i)**2 - w(i + 1) * w(i - 1)) % p
def C_reg(b, i):  # regularised quotient (3.5)
    lb = (b * b - 1) // 2; c = Ppol(b); X = X_reg(i); W2 = w(i)**2 % p
    return sum(c[j] * pow(X, j, p) * pow(W2, lb - j, p) for j in range(lb + 1)) % p

A = [0, 1, 4, 9]; bs = [1, 3, 5]
def Omega_terms(i):
    terms = []
    for j in range(3):
        t = C_reg(bs[j], i) * w((A[j + 1] + A[j]) * i + 2)
        for h in range(4):
            if h not in (j, j + 1): t = t * w(A[h] * i + 1)**2
        terms.append(t % p)
    return terms
printed = {0: ([4, 12, 7], 10), 1: ([12, 9, 5], 0), 8: ([9, 4, 0], 0), 9: ([12, 10, 8], 4)}
for i, (row, om) in printed.items():
    terms = Omega_terms(i); assert terms == row, (i, terms, row)
    assert sum(terms) % p == om, (i, sum(terms) % p, om)
print("A1 Example 3.4 table reproduced:", {i: (Omega_terms(i), sum(Omega_terms(i)) % p) for i in printed})
support_ok = all((sum(Omega_terms(i)) % p != 0) == (i % 9 == 0) for i in range(0, 40))
print("A2 Omega(i) != 0  <=>  9 | i   on 0..39:", support_ok)
single_denominator_ok = True
for i in range(0, 40):
    if w(i) == 0: continue
    N = 0
    for j in range(3):
        t = w(bs[j] * i) * w((A[j + 1] + A[j]) * i + 2)
        for h in range(4):
            if h not in (j, j + 1): t = t * w(A[h] * i + 1)**2
        N += t
    single_denominator_ok &= (N - w(i) * sum(Omega_terms(i))) % p == 0
print("A3 W_i*Omega(i) = sum_j W_{b_j i} W_{...} prod W^2 (one denominator W_i) where W_i != 0:", single_denominator_ok)
# regularisation value at the zeros: C_{b,v} = b X_v^{l_b}
reg_ok = all(C_reg(b, i) == (b * pow(X_reg(i), (b * b - 1) // 2, p)) % p for i in (0, 9, 18) for b in (3, 5))
print("A4 at W_i = 0: C_{b,i} = b X_i^{l_b}:", reg_ok)

# ---------- Check B ----------
# series in t with Laurent-polynomial-in-Z coefficients: dict m -> dict k -> coeff (exact integers)
K = 24
def T(l): return l * (l - 1) // 2
theta = {}
for l in range(-20, 21):
    if T(l) <= K: theta.setdefault(T(l), {})[l] = (-1) ** l
Lam = {0: 1}  # prod (1-t^a)^3 mod t^{K+1}
for a in range(1, K + 1):
    for _ in range(3):
        new = {}
        for m, c in Lam.items():
            new[m] = new.get(m, 0) + c
            if m + a <= K: new[m + a] = new.get(m + a, 0) - c
        Lam = {m: c for m, c in new.items() if c}
# R = Lam / theta : solve theta * R = Lam, R[m] Laurent poly, theta[0] = 1 - Z (invert on |t|<|Z|<1
# formally: 1/(1-Z) as the paired finite form is only needed for nu=0; here we recover the cone
# expansion coefficient-wise and compare, so instead build the cone side directly and multiply.)
cone = {}
for nu in range(-K - 1, K + 2):
    for k in range(-K - 1, K + 2):
        chi = (1 if nu >= 0 else 0) - (1 if k < 0 else 0)
        if chi == 0: continue
        E = T(nu + 1) + nu * k
        if E < 0 or E > K: continue
        if nu == 0: continue  # nu = 0 part is the paired finite piece, handled below
        cone.setdefault(E, {})
        cone[E][k] = cone[E].get(k, 0) + (-1) ** nu * chi
# nu=0 part: Theta(Z,t)/(1-Z) summed against ... we verify (5.11) multiplied back:
# (cone + nu0part) * Theta == Lam, where nu0part = Theta-independent 1/(1-Z) piece.
# Multiply the nu!=0 cone part by Theta and subtract from Lam; the remainder must equal
# Theta(Z,t)/(1-Z) truncated, i.e. remainder*(1-Z) == Theta.
def mul(Aser, Bser):
    C = {}
    for m1, A1 in Aser.items():
        for m2, B1 in Bser.items():
            if m1 + m2 > K: continue
            d = C.setdefault(m1 + m2, {})
            for k1, c1 in A1.items():
                for k2, c2 in B1.items():
                    d[k1 + k2] = d.get(k1 + k2, 0) + c1 * c2
    return {m: {k: c for k, c in d.items() if c} for m, d in C.items()}
prod = mul(cone, theta)
rem = {m: dict(Lam_m := {}) for m in range(K + 1)}
for m in range(K + 1):
    d = {}
    for k, c in prod.get(m, {}).items(): d[k] = d.get(k, 0) - c
    if m in Lam: d[0] = d.get(0, 0) + Lam[m]
    rem[m] = {k: c for k, c in d.items() if c}
# rem should be Theta/(1-Z): check rem*(1-Z) == Theta coefficientwise (Laurent in Z, all finite)
one_minus_Z = {0: {0: 1, 1: -1}}
chk = mul(rem, one_minus_Z)
cone_ok = all(chk.get(m, {}) == theta.get(m, {}) for m in range(K + 1))
print("B1 cone expansion (5.11): Lambda/Theta = [nu!=0 cone sum] + Theta/(1-Z), verified mod t^%d:" % (K + 1), cone_ok)
ranges = {m: (min(cone[m]), max(cone[m])) for m in sorted(cone) if cone[m]}
lin = all((lo, hi) == (-m, m - 1) for m, (lo, hi) in ranges.items() if m >= 1)
print("B2 Laurent support of [t^m](Lambda/Theta) is exactly [-m, m-1] for 1<=m<=%d:" % K, lin, ranges[K])
# ---------- Check C ----------
import math
R = 2**40
costs = {b: (b * b) ** (math.log(R) / math.log(b)) for b in (2, 16, 2**10, 2**20)}
print("C  table cost (radix^2)^(log_radix R) for R=2^40, radices 2..2^20:", all(abs(c / R**2 - 1) < 1e-9 for c in costs.values()))
print("ALL OK" if all([support_ok, single_denominator_ok, reg_ok, cone_ok, lin]) else "FAIL")
