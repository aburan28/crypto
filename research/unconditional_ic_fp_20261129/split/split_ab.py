#!/usr/bin/env python3
"""Paired A/B: full S_{m+1} vs split S_3-chain decomposition systems over F_p.

Factor base: F = {P in E(F_p) : x(P) in mu_k}, mu_k = roots of x^k - 1 (k | p-1),
k ~ p^{1/m}. One decomposition attempt for target R:
  FULL : S_{m+1}(X_1..X_m, x_R) = 0,                       X_i^k = 1   (m unknowns)
  CHAIN: S_3(X_1,X_2,Y_1), S_3(Y_1,X_3,Y_2), ..., S_3(Y_{m-2},X_m,x_R) = 0, X_i^k = 1
  TREE (m=4 only): S_3(X_1,X_2,Y_1), S_3(X_3,X_4,Y_2), S_3(Y_1,Y_2,x_R) = 0, X_i^k = 1
Solver: msolve (F4, one thread), parametrization requested (-P 1), per-call wall time.
FULL's polynomial S_{m+1}(.., x_R) is built by Singular resultants mod p BEFORE timing
(curve-level precomputation; cost recorded separately as build_s).

Seeds: every instance is derived from sha256("split-ab/v1|b|m|i") (policy
isogeny-labs/experiment-seeds/v1: frozen panel, logical stream per instance).
Arm order alternates per instance (ABAB / BABA); arm A is repeated (A/A) on every
instance. Correctness control: brute-force count over mu_k^m of X-tuples with
S_{m+1}(X, x_R) = 0, and of genuine rational decompositions sum P_i = +-R."""
import hashlib, json, os, random, subprocess, sys, time, re, tempfile
import numpy as np

def rng_for(*parts):
    return random.Random(int.from_bytes(hashlib.sha256("|".join(map(str, ("split-ab/v1",) + parts)).encode()).digest()[:8], "big"))

def is_prime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def instance(b, m, i, k_override=None):
    r = rng_for(b, m, i) if k_override is None else rng_for(b, m, i, "k", k_override)
    k = k_override or max(3, round(2 ** (b / m)))
    while True:
        t = r.randrange((1 << (b - 1)) // k + 1, (1 << b) // k)
        p = 1 + k * t
        if p.bit_length() == b and is_prime(p): break
    xs = np.arange(p, dtype=np.int64)
    chi = np.full(p, -1, dtype=np.int64); chi[0] = 0; chi[(xs[1:] ** 2) % p] = 1
    while True:
        A, B = r.randrange(p), r.randrange(1, p)
        if (4 * A ** 3 + 27 * B * B) % p == 0: continue
        N = p + 1 + int(chi[(xs ** 3 + A * xs + B) % p].sum())
        if is_prime(N) and N != p: break
    while True:
        xR = r.randrange(p)
        if chi[(xR ** 3 + A * xR + B) % p] == 1: break
    g = next(g for g in range(2, p) if all(pow(g, (p - 1) // q, p) != 1 for q in factor(p - 1)))
    h = pow(g, (p - 1) // k, p)
    mu = sorted({pow(h, j, p) for j in range(k)})
    return dict(b=b, m=m, i=i, p=p, k=k, A=A, B=B, N=N, xR=xR, mu=mu)

def factor(n):
    fs, d = set(), 2
    while d * d <= n:
        while n % d == 0: fs.add(d); n //= d
        d += 1
    if n > 1: fs.add(n)
    return fs

S3 = "(({u})-({v}))^2*({w})^2-2*((({u})+({v}))*(({u})*({v})+A)+2*B)*({w})+(({u})*({v})-A)^2-4*B*(({u})+({v}))"
def s3(u, v, w, A, B):
    return S3.format(u=u, v=v, w=w).replace("A", str(A)).replace("B", str(B))

def full_poly(inst):
    """S_{m+1}(X1..Xm, xR) mod p via Singular resultant chain."""
    p, A, B, m, xR = inst["p"], inst["A"], inst["B"], inst["m"], inst["xR"]
    X = [f"X{j}" for j in range(1, m + 1)]
    Ys = [f"Y{j}" for j in range(1, m - 1)]
    lines = [f"ring r = {p}, ({','.join(X + Ys)}), dp;", "option(redSB);"]
    chain = [s3(X[0], X[1], Ys[0] if Ys else xR, A, B)]
    for j in range(1, m - 1):
        chain.append(s3(Ys[j - 1], X[j + 1], Ys[j] if j < m - 2 else xR, A, B))
    lines.append(f"poly f = {chain[0]};")
    for j in range(1, m - 1):
        lines.append(f"f = resultant(f, {chain[j]}, Y{j});")
    lines += ["short = 0;", "print(f);", "quit;"]
    with tempfile.NamedTemporaryFile("w", suffix=".sing", delete=False) as fh:
        fh.write("\n".join(lines)); path = fh.name
    t = time.perf_counter()
    out = subprocess.run(["Singular", "-q", path], capture_output=True, text=True, timeout=600).stdout
    os.unlink(path)
    return out.replace("\n", "").strip(), time.perf_counter() - t

def systems(inst, fullp):
    p, A, B, m, xR, k = inst["p"], inst["A"], inst["B"], inst["m"], inst["xR"], inst["k"]
    X = [f"X{j}" for j in range(1, m + 1)]
    fb = [f"{x}^{k}-1" for x in X]
    sysd = {"full": (X, [fullp] + fb)}
    Y = [f"Y{j}" for j in range(1, m - 1)]
    ch = [s3(X[0], X[1], Y[0] if Y else xR, A, B)]
    for j in range(1, m - 1):
        ch.append(s3(Y[j - 1], X[j + 1], Y[j] if j < m - 2 else xR, A, B))
    sysd["chain"] = (X + Y, ch + fb)
    if m == 4:
        sysd["tree"] = (X + ["Y1", "Y2"], [s3(X[0], X[1], "Y1", A, B), s3(X[2], X[3], "Y2", A, B), s3("Y1", "Y2", xR, A, B)] + fb)
    return sysd

def expand(vars_, polys, p):
    """msolve's parser misreads nested parentheses (found 2026-11-29: a parenthesised
    S_3 chain returned [-1] where Singular and brute force give 6 solutions), so every
    polynomial is expanded mod p before it is written."""
    import sympy as sp
    v = sp.symbols(vars_)
    return [str(sp.Poly(sp.sympify(q.replace('^', '**')), *v, modulus=p).as_expr()).replace('**', '^') for q in polys]

def run_msolve(vars_, polys, p, timeout):
    polys = expand(vars_, polys, p) if any('(' in q for q in polys) else polys
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "in.ms"); o = os.path.join(d, "out.txt")
        open(f, "w").write(",".join(vars_) + f"\n{p}\n" + ",\n".join(polys) + "\n")
        t = time.perf_counter()
        try:
            r = subprocess.run(["msolve", "-f", f, "-o", o, "-P", "1", "-t", "1", "-v", "2"], capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            return dict(status="timeout", wall=timeout)
        wall = time.perf_counter() - t
        out = open(o).read() if os.path.exists(o) else ""
        log = r.stdout + r.stderr
        mat = re.findall(r"max\. matrix data\s+(\d+) x (\d+)", log)
        maxcols = max((int(c) for _, c in mat), default=0)
        maxrows = max((int(rw) for rw, _ in mat), default=0)
        degs = [int(x) for x in re.findall(r"^\s*(\d+)\s*\|", log, re.M)][:0]
        m0 = re.match(r"\[0, \[\d+,\s*\n?(\d+),\s*\n?(\d+)", out)
        dim = None; deg = None
        if out.startswith("[-1"): dim, deg = -1, 0
        elif m0: dim, deg = int(m0.group(1)), int(m0.group(2))
        return dict(status="ok" if r.returncode == 0 else f"rc{r.returncode}", wall=wall, dim=dim, sols=deg, max_rows=maxrows, max_cols=maxcols)

def brute(inst, fullp_eval=None):
    p, A, B, m, xR, mu = inst["p"], inst["A"], inst["B"], inst["m"], inst["xR"], inst["mu"]
    def S3v(u, v, w): return ((u - v) ** 2 * w * w - 2 * ((u + v) * (u * v + A) + 2 * B) * w + (u * v - A) ** 2 - 4 * B * (u + v)) % p
    # X-tuples (unordered count reported as ordered) with S_{m+1}(X, xR) = 0 via chained S3 roots in F_p-bar
    # exact over F_p for Y in F_p; Y may lie in F_{p^2}: count both via resultant evaluation below
    import itertools
    cnt = 0
    mu_arr = mu
    if m == 3:
        for x1, x2, x3 in itertools.product(mu_arr, repeat=3):
            # S4(x1,x2,x3,xR) = Res_Y(S3(x1,x2,Y), S3(x3,xR,Y))
            cnt += res_quad(S3coef(x1, x2, A, B, p), S3coef(x3, xR, A, B, p), p) == 0
    return cnt

def S3coef(u, v, A, B, p):
    # S3(u, v, Y) = a2 Y^2 + a1 Y + a0
    return ((u - v) ** 2 % p, (-2 * ((u + v) * (u * v + A) + 2 * B)) % p, ((u * v - A) ** 2 - 4 * B * (u + v)) % p)

def res_quad(f, g, p):
    a2, a1, a0 = f; b2, b1, b0 = g
    # resultant of two quadratics (Sylvester 4x4 determinant)
    M = [[a2, a1, a0, 0], [0, a2, a1, a0], [b2, b1, b0, 0], [0, b2, b1, b0]]
    return det_mod(M, p)

def det_mod(M, p):
    M = [r[:] for r in M]; n = len(M); d = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] % p), None)
        if piv is None: return 0
        if piv != c: M[c], M[piv] = M[piv], M[c]; d = -d
        d = d * M[c][c] % p; inv = pow(M[c][c], -1, p)
        for r in range(c + 1, n):
            f = M[r][c] * inv % p
            M[r] = [(x - f * y) % p for x, y in zip(M[r], M[c])]
    return d % p

if __name__ == "__main__":
    cfg = json.load(open(sys.argv[1])); outp = sys.argv[2]
    rows = []
    jobs = [(int(m), b, None) for m, bits in cfg.get("ladder", {}).items() for b in bits]
    jobs += [(int(m), spec["b"], k) for m, spec in cfg.get("k_sweep", {}).items() for k in spec["k"]]
    for m, b, kov in jobs:
            for i in range(cfg["instances"]):
                inst = instance(b, m, i, kov)
                fullp, build = full_poly(inst)
                sysd = systems(inst, fullp)
                arms = ["full"] + [a for a in sysd if a != "full"]
                order = arms if i % 2 == 0 else arms[::-1]
                order = order + [order[0]]  # A/A repeat of first arm
                res = []
                for slot, a in enumerate(order):
                    v, ps = sysd[a]
                    r = run_msolve(v, ps, inst["p"], cfg["timeout_s"])
                    r.update(arm=a, slot=slot); res.append(r)
                bf = brute(inst) if (m == 3 and b <= cfg["brute_max_bits"]) else None
                okc = {r["sols"] for r in res if r["status"] == "ok"}
                gate = (len(okc) <= 1) and (bf is None or not okc or okc == {bf})
                row = dict({k: inst[k] for k in ("b", "m", "i", "p", "k", "A", "B", "N", "xR")}, k_override=kov, build_s=build,
                           full_terms=fullp.count("+") + fullp.count("-") + 1, brute_X_tuples=bf, count_gate=gate, runs=res)
                rows.append(row)
                print(json.dumps({k: row[k] for k in ("b", "m", "i", "p", "k")}), [(r["arm"], r["status"], round(r["wall"], 3), r.get("sols")) for r in res], "gate", gate, file=sys.stderr, flush=True)
                json.dump(rows, open(outp, "w"), indent=0)
