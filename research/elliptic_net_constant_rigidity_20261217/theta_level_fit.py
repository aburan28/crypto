#!/usr/bin/env python3
"""Exact decomposition of phi(t)^2 * c_r(t) into full (two-sided) unary theta series.

For the holomorphic quotient H_b(Z,t) = Theta(Z^b,t)/Theta(Z,t) with theta
decomposition H_b = sum_{r<N} c_r(t) vartheta_{N,r}(Z,t), N = b^2-1, this script
tests the hypothesis

    phi(t)^2 * c_r(t) = sum_i eps_i * sum_{nu in Z} t^{alpha_i nu^2 + beta_i nu + gamma_i}

with a finite list of integer quadratics and signs eps_i in {+1,-1}, by greedy exact
elimination of the lowest surviving exponent, to order t^K.  If the residual is
zero for every r, the quotient has a sum representation with quadratic exponents
and NO half-line (no partial theta), contradicting the need for the signed cone
(5.11)-(6.6) of the preprint at the level of the identity itself.
Usage: theta_level_fit.py K b1 b2 ...
"""
import sys
sys.argv, argv = [sys.argv[0], sys.argv[1]], sys.argv
K = int(argv[1]); bs = [int(x) for x in argv[2:]] or [2, 3, 5, 7]
src = open(__file__.replace("theta_level_fit.py", "theta_level_expansion.py")).read()
exec(src.replace('if __name__ == "__main__":', 'if False:'))

from fractions import Fraction
def unary(alpha, beta, gamma, chi):
    """sum_{nu in Z} chi(nu) t^(alpha nu^2 + beta nu + gamma), chi = 1 or (-1)^nu; integer coefficients."""
    out = {}
    for nu in range(-K - 2, K + 3):
        e = alpha * nu * nu + beta * nu + gamma
        if 0 <= e <= K: out[e] = out.get(e, 0) + (1 if chi == 0 or nu % 2 == 0 else -1)
    return {e: c for e, c in out.items() if c}

def atoms_at(m0):
    """candidate atoms (name, series) whose lowest surviving exponent is m0; well-populated first."""
    cands = []
    for alpha in range(1, K + 1):
        for beta in range(0, alpha + 1):
            for chi in (0, 1):
                U = unary(alpha, beta, m0, chi)
                if U.get(m0, 0): cands.append(((alpha, beta, m0, chi), U, len(U)))
    # difference atoms T(a,0,g) - T(a',0,g) with g = m0 - a (so the surviving minimum is m0 = g + a)
    for alpha in range(1, m0 + 1):
        g = m0 - alpha
        for alpha2 in range(alpha + 1, K + 1):
            U1 = unary(alpha, 0, g, 0); U2 = unary(alpha2, 0, g, 0)
            U = dict(U1)
            for e, c in U2.items():
                U[e] = U.get(e, 0) - c
            U = {e: c for e, c in U.items() if c}
            if U.get(m0, 0) and len(U) >= 4: cands.append((("D", alpha, alpha2, g), U, len(U)))
    cands.sort(key=lambda x: -x[2])
    return cands

def fit(S):
    S = {m: Fraction(c) for m, c in S.items() if c}
    terms = []
    while S:
        m0 = min(S); s = S[m0]; eps = 1 if s > 0 else -1
        found = None
        for name, U, _ in atoms_at(m0):
            sgn = eps * (1 if U[m0] > 0 else -1)
            for w in (Fraction(1), Fraction(1, 2)):
                if all((S.get(e, 0) * sgn * c > 0) and abs(S.get(e, 0)) >= w * abs(c) for e, c in U.items()):
                    found = (name, w, sgn, U); break
            if found: break
        if not found: return terms, S
        name, w, sgn, U = found
        for e, c in U.items():
            S[e] = S.get(e, 0) - sgn * w * c
            if S[e] == 0: del S[e]
        terms.append((sgn, w, name))
        if len(terms) > 16: return terms, S
    return terms, S

def tname(name):
    if name[0] == "D": return f"[T({name[1]},0,{name[3]})-T({name[2]},0,{name[3]})]"
    a, bb, c, chi = name
    return f"T({a},{bb},{c}{',(-1)^nu' if chi else ''})"

allok = True
for b in bs:
    N = b * b - 1
    f = H_coeffs(b)
    print(f"== b={b}  N={N}  K={K}  (phi^2 c_r as signed sums of full unary thetas sum_{{nu in Z}} t^(a nu^2 + b nu + c))")
    for r in range(N):
        if (r + 1) % (b + 1) == 0:
            assert not f.get(r), (b, r)
            print(f"  r={r:2d}: c_r = 0"); continue
        S = normalised(f.get(r, {}), -1)       # Lambda c_r * phi^{-1} = phi^2 c_r
        terms, resid = fit(S)
        ok = not resid
        allok &= ok
        desc = " ".join(f"{'+' if e > 0 else '-'}{'' if w == 1 else '(1/2)'}{tname(nm)}" for e, w, nm in terms)
        print(f"  r={r:2d}: {'OK ' if ok else 'RESIDUAL ' + str(sorted(resid)[:6])}  phi^2 c_r = {desc}")
print("ALL r DECOMPOSE INTO FULL THETAS:", allok)
