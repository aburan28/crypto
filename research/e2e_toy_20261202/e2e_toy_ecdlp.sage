# End-to-end toy ECDLP via index calculus with the small-x factor base.
# Curve E/F_p, prime order r, P generator, Q = [k]P.  Factor base: points with
# x < 2^(b/2).  Relations R = uP + vQ = A1 + A2 found by meet-in-the-middle.
# Linear system over F_r in the |FB| unknown dlogs plus the unknown k.
import random, time
random.seed(int(20261202))

def build_curve(bits):
    p = next_prime(2**bits + 2**(bits-2))
    F = GF(p)
    while True:
        a = F.random_element(); bb = F.random_element()
        if 4*a**3 + 27*bb**2 == 0: continue
        E = EllipticCurve(F, [a, bb])
        r = E.order()
        if is_prime(r): return p, E, int(r)

def lift(E, x):
    F = E.base_field(); a = E.a4(); bb = E.a6()
    v = x**3 + a*x + bb
    if v == 0: return E(x, 0)
    if v.is_square(): return E(x, v.sqrt())
    return None

def run(bits, verbose=True):
    t0 = time.time()
    p, E, r = build_curve(bits)
    F = E.base_field(); B = 2**(bits//2)
    # factor base: all points with x < B
    FB = []
    for xi in range(B):
        P = lift(E, F(xi))
        if P is None or P.is_zero(): continue
        FB.append(P); FB.append(-P)
    FB = list({P: None for P in FB}.keys())  # dedupe
    Pgen = E.gens()[0] if E.gens() else E.random_point()
    while Pgen.order() != r: Pgen = E.random_point()
    k = random.randrange(1, r - 1)
    Q = int(k) * Pgen
    if verbose: print(f"p={p} r={r} |FB|={len(FB)} k={k} ({time.time()-t0:.1f}s)", flush=True)
    # relation collection
    table = {P: i for i, P in enumerate(FB)}
    rows = []  # (coeffs over FB, coeff of k, rhs)
    nFB = len(FB)
    tries = 0
    target_rows = 6 * (nFB + 1)
    while len(rows) < target_rows and tries < 500000:
        tries += 1
        u = random.randrange(r); v = random.randrange(r)
        R = int(u) * Pgen + int(v) * Q
        if R.is_zero(): continue
        hit = None
        for P2 in FB:
            P1 = R - P2
            if P1 in table: hit = (P1, P2); break
        if hit is None: continue
        P1, P2 = hit
        row = [0]*nFB
        row[table[P1]] -= 1
        row[table[P2]] -= 1
        rows.append((row, v % r, (-u) % r))
        if len(rows) % 25 == 0:
            Mi = Matrix(GF(r), len(rows), nFB + 1)
            for i2, (rw, kv2, _) in enumerate(rows):
                for j2 in range(nFB): Mi[i2, j2] = GF(r)(rw[j2])
                Mi[i2, nFB] = GF(r)(kv2)
            if Mi.rank() == nFB + 1: break
    if verbose: print(f"relations: {len(rows)} in {tries} targets ({time.time()-t0:.1f}s)", flush=True)
    # linear system: unknowns d_0..d_{nFB-1}, k
    M = Matrix(GF(r), len(rows), nFB + 1)
    rhs = vector(GF(r), len(rows))
    for i, (row, kv, rv) in enumerate(rows):
        for j in range(nFB): M[i, j] = GF(r)(row[j])
        M[i, nFB] = GF(r)(kv); rhs[i] = GF(r)(rv)
    if M.rank() < nFB + 1:
        raise RuntimeError(f"rank {M.rank()} < {nFB + 1}: relation graph not connected; increase targets")
    sol = M.solve_right(rhs)
    dlogs = [int(sol[j]) for j in range(nFB)]
    krec = int(sol[nFB])
    # verify every recovered dlog and the target
    ok = all(int(dlogs[i]) * Pgen == FB[i] for i in range(nFB)) and int(krec) * Pgen == Q
    if verbose:
        print(f"rank={M.rank()} / {nFB+1}  dlogs verified: {ok and all(int(d)*Pgen==P for d,P in zip(dlogs,FB))}  k recovered: {krec == k % r}  total {time.time()-t0:.1f}s", flush=True)
    assert ok and krec == k % r, "e2e verification failed"
    print(f"E2E OK bits={bits} p={p} r={r} |FB|={nFB} relations={len(rows)} tries={tries} k={k}", flush=True)
    return p, r, nFB, len(rows), k

import sys
bits_list = [int(v) for v in sys.argv[-1].split(',')] if len(sys.argv) > 1 else [12, 16]
for bits in bits_list:
    run(bits)
