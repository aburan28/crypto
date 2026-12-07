#!/usr/bin/env python3
"""Independent re-verification of outputs/cm_structure.json and outputs/embedding.json.

Pure Python standard library only: no PARI, no shared code with cm_structure.py.
Re-derives from the curve parameters and checks:
  * [n]G = O by affine double-and-add, t = p + 1 - n, Hasse, n^2 > 16p;
  * every ECPP certificate (Goldwasser-Kilian / Atkin-Morain step: affine arithmetic
    mod N with every inversion checked, [s]P != O and [q-1]([s]P) = -[s]P, q > (N^(1/4)+1)^2),
    the chain links, and the final q < 2^64 by deterministic Miller-Rabin;
  * the factorizations of |t^2 - 4p|, p + 1 + t and n - 1 (products), f_pi and D_K;
  * the Kronecker table for primes < 1000 (own Jacobi-symbol routine);
  * genus 2-rank and Redei 4-rank;
  * the predicted factor-degree patterns of Phi_l(j,X) and psi_l (from the companion matrix
    of x^2 - t x + p, or the scalar matrix where l divides [End : Z[pi]]) against the
    patterns PARI observed;
  * Lenstra's E(F_{p^k}) = End/(pi^k - 1) invariant g_k through the {1, pi} recurrence;
  * the embedding degree (p^k = 1 mod n, p^(k/q) != 1 for every prime q | k).
Writes outputs/independent_verification.json; exits non-zero on any failure."""
import json, math, sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "outputs"
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


class Fail(Exception):
    pass


def mr_prime(n):
    """Deterministic for n < 3.3e24 with the first 12 prime bases."""
    if n < 2:
        return False
    for b in MR_BASES:
        if n % b == 0:
            return n == b
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for b in MR_BASES:
        x = pow(b, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def inv(a, N):
    a %= N
    if math.gcd(a, N) != 1:
        raise Fail("non-invertible denominator")
    return pow(a, -1, N)


def ec_add(P, Q, a, N):
    if P is None:
        return Q
    if Q is None:
        return P
    if P == Q:
        lam = (3 * P[0] * P[0] + a) * inv(2 * P[1], N) % N
    else:
        lam = (Q[1] - P[1]) * inv(Q[0] - P[0], N) % N
    x = (lam * lam - P[0] - Q[0]) % N
    return (x, (lam * (P[0] - x) - P[1]) % N)


def ec_mul(P, k, a, N):
    R = None
    for bit in bin(k)[2:]:
        R = ec_add(R, R, a, N) if R is not None else None
        if bit == "1":
            R = ec_add(R, P, a, N)
    return R


def ec_mul_allow_O(P, k, a, N):
    """Scalar multiple over a prime field where O may legitimately appear."""
    R = None
    for bit in bin(k)[2:]:
        if R is not None:
            if R[1] == 0:
                R = None
            else:
                R = ec_add(R, R, a, N)
        if bit == "1":
            if R is None:
                R = P
            elif R[0] == P[0]:
                R = ec_add(R, P, a, N) if R[1] == P[1] and R[1] != 0 else None
            else:
                R = ec_add(R, P, a, N)
    return R


def check_ecpp(cert):
    N = int(cert["N"])
    if "steps" not in cert:
        if N >= 2**64 or not mr_prime(N):
            raise Fail(f"small-prime check failed for {N}")
        return 0
    expect = N
    for N_s, t_s, s_s, a_s, P_s in cert["steps"]:
        Ni, ti, si, ai = int(N_s), int(t_s), int(s_s), int(a_s)
        x, y = int(P_s[0]), int(P_s[1])
        if Ni != expect:
            raise Fail("chain link broken")
        if math.gcd(Ni, 6) != 1:
            raise Fail("gcd(N,6) != 1")
        m = Ni + 1 - ti
        if m % si:
            raise Fail("s does not divide m")
        q = m // si
        b = (y * y - x * x * x - ai * x) % Ni
        if math.gcd((4 * ai**3 + 27 * b * b) % Ni, Ni) != 1:
            raise Fail("singular curve")
        r = math.isqrt(q)
        if not (r - 1) ** 4 > Ni:          # sqrt(q) >= r, so (sqrt q - 1)^4 > N
            raise Fail("q too small")
        Q = ec_mul((x, y), si, ai, Ni)
        if Q is None:
            raise Fail("[s]P = O")
        R = ec_mul(Q, q - 1, ai, Ni)
        if R != (Q[0], (-Q[1]) % Ni):
            raise Fail("[q]([s]P) != O")
        expect = q
    if expect >= 2**64 or not mr_prime(expect):
        raise Fail("final q not a small prime")
    return len(cert["steps"])


def jacobi(a, n):
    assert n > 0 and n % 2 == 1
    a %= n
    r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0


def kronecker(D, l):
    """Kronecker symbol (D/l), D = 1 mod 4, l prime."""
    if l == 2:
        return 0 if D % 2 == 0 else (1 if D % 8 in (1, 7) else -1)
    return jacobi(D % l, l)


def primes_below(m):
    s = bytearray([1]) * m
    s[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(m) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(m) if s[i]]


def mat_mul(A, B, l):
    return tuple(tuple(sum(A[r][k] * B[k][c] for k in range(2)) % l for c in range(2)) for r in range(2))


def orbits(M, l, mode):
    def canon(v):
        if mode == "lines":
            if v[0]:
                iv = pow(v[0], -1, l)
                return (1, v[1] * iv % l)
            return (0, 1)
        return min(v, ((-v[0]) % l, (-v[1]) % l))
    seen, sizes = set(), []
    for a in range(l):
        for b in range(l):
            if (a, b) == (0, 0):
                continue
            c = canon((a, b))
            if c in seen:
                continue
            w, k = c, 0
            while True:
                seen.add(w)
                k += 1
                w = canon(((M[0][0] * w[0] + M[0][1] * w[1]) % l, (M[1][0] * w[0] + M[1][1] * w[1]) % l))
                if w == c:
                    break
            sizes.append(k)
    return sorted(sizes)


def redei(ps):
    t = len(ps)
    rows = []
    for i, qi in enumerate(ps):
        row = [0] * t
        for j, qj in enumerate(ps):
            if i != j:
                qs = qj if qj % 4 == 1 else -qj
                row[j] = 1 if jacobi(qs % qi, qi) == -1 else 0
        row[i] = sum(row) % 2
        rows.append(row)
    # Gaussian elimination over F2
    M = [r[:] for r in rows]
    rank, col = 0, 0
    for col in range(t):
        piv = next((i for i in range(rank, t) if M[i][col]), None)
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        for i in range(t):
            if i != rank and M[i][col]:
                M[i] = [(x ^ y) for x, y in zip(M[i], M[rank])]
        rank += 1
    return t - 1 - rank


def main():
    P = json.load(open(OUT / "params.json"))
    S = json.load(open(OUT / "cm_structure.json"))
    H = json.load(open(OUT / "factor_hints.json"))
    EMB = json.load(open(OUT / "embedding.json")) if (OUT / "embedding.json").exists() else {}
    small = primes_below(1000)
    report, failures = {}, []
    for name, r in P.items():
        rep = {}
        try:
            p, a, b, n = int(r["p"]), int(r["a"]), int(r["b"]), int(r["n"])
            G = (int(r["gx"]), int(r["gy"]))
            s = S[name]
            if (G[1] ** 2 - G[0] ** 3 - a * G[0] - b) % p:
                raise Fail("G not on curve")
            if ec_mul_allow_O(G, n, a, p) is not None:
                raise Fail("[n]G != O")
            t = p + 1 - n
            if not (t * t <= 4 * p and n * n > 16 * p and str(t) == s["t"]):
                raise Fail("trace/Hasse")
            rep["order"] = True
            certs = json.load(open(OUT / "certs" / f"{name}.json"))
            nsteps = {k: check_ecpp(c) for k, c in certs.items()}
            for need in [p, n] + [int(q) for q, _ in H[name]["Dpi"]["factors"]] + [int(q) for q, _ in H[name]["twist"]["factors"]]:
                if str(need) not in certs or certs[str(need)]["N"] != str(need):
                    raise Fail(f"missing certificate for {need}")
            rep["ecpp_certificates_checked"] = len(nsteps)
            rep["ecpp_steps_total"] = sum(nsteps.values())
            Dpi = t * t - 4 * p
            fac = [(int(q), e) for q, e in H[name]["Dpi"]["factors"]]
            if math.prod(q**e for q, e in fac) != -Dpi:
                raise Fail("Dpi product")
            f_pi = math.prod(q ** (e // 2) for q, e in fac)
            DK = -math.prod(q for q, e in fac if e % 2)
            if not (DK % 4 == 1 and f_pi * f_pi * DK == Dpi and str(DK) == s["D_K"] and str(f_pi) == s["f_pi"]):
                raise Fail("D_K / f_pi")
            twfac = [(int(q), e) for q, e in H[name]["twist"]["factors"]]
            if math.prod(q**e for q, e in twfac) != p + 1 + t:
                raise Fail("twist product")
            rep["factorizations"] = True
            kt = {str(l): kronecker(DK, l) for l in small}
            if kt != s["kronecker_D_K"]:
                raise Fail("kronecker table")
            ram = sorted(q for q, e in fac if e % 2)
            if redei(ram) != s["genus"]["four_rank_redei"] or len(ram) - 1 != s["genus"]["two_rank"]:
                raise Fail("genus/Redei")
            rep["kronecker_and_genus"] = True
            f_E = int(s["f_E"])
            idx = f_pi // f_E
            gmatch = {}
            for l_s, e in s["galois_mod_l"].items():
                l = int(l_s)
                if idx % l == 0:
                    # pi acts as a scalar on E[l]: the eigenvalue is t/2 mod l
                    lam = t * pow(2, -1, l) % l if l != 2 else t % 2
                    M = ((lam, 0), (0, lam))
                else:
                    M = ((0, (-p) % l), (1, t % l))        # companion matrix on {1, pi}
                ok = orbits(M, l, "lines") == e["phi_degree_pattern_observed"]
                if "psi_degree_pattern_observed" in e:
                    ok = ok and orbits(M, l, "xcoords") == e["psi_degree_pattern_observed"]
                gmatch[l_s] = ok
            if not all(gmatch.values()):
                raise Fail(f"galois patterns {gmatch}")
            rep["galois_patterns_independent_prediction"] = gmatch
            # Lenstra invariant through pi^k = A + B pi, pi^2 = t pi - p
            A, B = 1, 0
            if f_E == f_pi:
                to_basis = lambda A, B: (A, B)                 # End = Z[pi]
            else:
                x0 = (t - idx) // 2                            # pi = x0 + idx*w in End
                to_basis = lambda A, B: (A + B * x0, B * idx)
            for k in range(1, len(s["lenstra_E_Fpk"]) + 1):
                A, B = -p * B, A + t * B
                X, Y = to_basis(A, B)
                g = math.gcd(X - 1, Y)
                if str(g) != s["lenstra_E_Fpk"][k - 1]["g"]:
                    raise Fail(f"lenstra k={k}")
            X, Y = to_basis(0, 1)
            if str(math.gcd(X + 1, Y)) != s["twist_structure_g"]:
                raise Fail("twist g")
            rep["lenstra"] = True
            min_norm = (1 + f_E * f_E * (-DK)) // 4
            if str(min_norm) != s["min_nonscalar_endomorphism_degree"]["value"]:
                raise Fail("min norm")
            rep["min_norm"] = True
            if name in EMB:
                em = EMB[name]
                fn = [(int(q), e) for q, e in em["n_minus_1_factors"]]
                if math.prod(q**e for q, e in fn) != n - 1:
                    raise Fail("n-1 product")
                ncerts = json.load(open(OUT / "certs" / f"{name}-n-minus-1.json"))
                for c in ncerts.values():
                    check_ecpp(c)
                if em["exact"]:
                    k = int(em["k"])
                    if pow(p, k, n) != 1:
                        raise Fail("p^k != 1")
                    kk = k
                    for q, _ in fn:
                        if kk % q == 0 and pow(p, k // q, n) == 1:
                            raise Fail("k not minimal")
                        while kk % q == 0:
                            kk //= q
                    if kk != 1:
                        raise Fail("k has unexpected factor")
                rep["embedding"] = True
        except Fail as ex:
            failures.append(f"{name}: {ex}")
            rep["FAILED"] = str(ex)
        report[name] = rep
        print(name, rep, flush=True)
    report["_failures"] = failures
    (OUT / "independent_verification.json").write_text(json.dumps(report, indent=1) + "\n")
    if failures:
        print("FAILURES:", failures)
        sys.exit(1)
    print("all independent checks passed")


if __name__ == "__main__":
    main()
