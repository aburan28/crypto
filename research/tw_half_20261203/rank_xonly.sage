def check(p, a, b, low):
    F = GF(p); E = EllipticCurve(F, [a,b])
    def pt(x):
        v = F(x**3 + a*x + b)
        if v == 0 or not v.is_square(): return None
        return E(F(x), v.sqrt())
    xs = [x for x in range(1 << low) if pt(x) is not None]
    P = {x: pt(x) for x in xs}
    import numpy as np
    cols = {}
    for j, x2 in enumerate(xs):
        for x3 in range(p):
            cols[(j, x3)] = len(cols)
    M = np.zeros((len(xs), len(cols)), dtype=np.uint8)
    for i, x1 in enumerate(xs):
        for j, x2 in enumerate(xs):
            s = P[x1] + P[x2]
            if s.is_zero(): continue
            M[i, cols[(j, int(s[0]))]] = 1
    def rank_gf2(A):
        A = A.copy(); m, n = A.shape; r = 0
        for c in range(n):
            piv = None
            for i in range(r, m):
                if A[i, c]: piv = i; break
            if piv is None: continue
            A[[r, piv]] = A[[piv, r]]
            for i in range(m):
                if i != r and A[i, c]: A[i] ^= A[r]
            r += 1
            if r == m: break
        return r
    print(f"b={low*2} p={p} factor_base={len(xs)} matrix={M.shape} rank={rank_gf2(M)}")
    return len(xs), rank_gf2(M)

# b=12 curve from the export
print(check(2371, 194, 612, 6))
# b=10 sanity
print(check(1021, 1, 1, 5))
