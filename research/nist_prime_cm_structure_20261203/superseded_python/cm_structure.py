#!/usr/bin/env python3
"""Exact complex-multiplication structure of the NIST prime curves P-192 ... P-521.

Inputs : outputs/params.json (scripts/params.py), outputs/factor_hints.json.
Outputs: outputs/cm_structure.json, outputs/certs/<curve>.json (ECPP certificates).
Engine : PARI/GP through cypari2 (version recorded in the output).

Every number this script reports is derived here from the curve parameters; the
factor hints are only accepted after their product is re-checked and every
factor carries a PARI primality certificate (primecert + primecertisvalid).
The certificates are re-checked by scripts/verify_certs.py, which shares no
code with PARI.

Seeds: PARI setrand(SEED) before every randomized step (random points); the
seed is recorded in the output (docs/experiment-seeds.md).
"""
import json, math, sys, time
from fractions import Fraction
from pathlib import Path

import cypari2

pari = cypari2.Pari()
pari.allocatemem(6 * 10**9, silent=True)
pari.default("nbthreads", 1)
SEED = 20261203
HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "outputs"
SMALL_L = [2, 3, 5, 7, 11, 13, 17, 19, 23]       # psi_l and Phi_l factor patterns
EXTRA_PHI_MAX = 100                               # also Phi_l for ramified l <= 100
KRONECKER_MAX = 1000
EULER_CHECKPOINTS = [10**4, 10**5, 10**6, 10**7]
LENSTRA_K = 24


def I(x):
    return int(pari.lift(x)) if not isinstance(x, int) else x


# ---------------------------------------------------------------- primality
def certify(N):
    """Return (certificate as nested python lists, valid flag). N < 2^64: BPSW is a proof."""
    N = int(N)
    if N < 2**64:
        return {"N": str(N), "method": "BPSW (deterministic below 2^64)",
                "valid": bool(pari.isprime(N))}
    C = pari.primecert(N)
    ok = bool(pari.primecertisvalid(C))
    steps = []
    for st in C:
        steps.append([str(int(st[0])), str(int(st[1])), str(int(st[2])), str(int(st[3])),
                      [str(int(st[4][0])), str(int(st[4][1]))]])
    return {"N": str(N), "method": "ECPP (PARI primecert, Atkin-Morain format [N,t,s,a4,P])",
            "valid": ok, "steps": steps}


def checked_factorization(N, hint, certs):
    prod, fac = 1, []
    for q, e in hint:
        q = int(q)
        prod *= q ** e
        fac.append((q, e))
    assert prod == N, "factor hints do not multiply to N"
    for q, _ in fac:
        c = certify(q)
        assert c["valid"], f"factor {q} not certified prime"
        certs[str(q)] = c
    return sorted(fac)


# ---------------------------------------------------------------- quadratic orders
class Order:
    """Imaginary quadratic order of odd discriminant D = 1 mod 4: basis {1, w}, w = (1+sqrt D)/2."""

    def __init__(self, D):
        assert D < 0 and D % 4 == 1
        self.D = D
        self.c = (D - 1) // 4          # w^2 = w + c

    def mul(self, u, v):
        x1, y1 = u
        x2, y2 = v
        return (x1 * x2 + y1 * y2 * self.c, x1 * y2 + x2 * y1 + y1 * y2)

    def norm(self, u):
        x, y = u
        return x * x + x * y - self.c * y * y

    def trace(self, u):
        x, y = u
        return 2 * x + y


def frobenius_in(order_disc, t, Dpi):
    """pi = (t + sqrt(Dpi))/2 written as x + y*w in the order of discriminant order_disc."""
    f2 = Fraction(Dpi, order_disc)
    assert f2.denominator == 1
    f = math.isqrt(f2.numerator)
    assert f * f == f2.numerator
    # sqrt(Dpi) = f sqrt(D) = f (2w - 1)
    x2 = t - f
    assert x2 % 2 == 0
    return (x2 // 2, f)


# ---------------------------------------------------------------- Galois mod l
def matrix_mod(order, pi, l):
    x, y = pi
    return ((x % l, (y * order.c) % l), (y % l, (x + y) % l))


def apply(M, v, l):
    return ((M[0][0] * v[0] + M[0][1] * v[1]) % l, (M[1][0] * v[0] + M[1][1] * v[1]) % l)


def orbit_sizes(M, l, mode):
    """Orbit sizes of <M> on P^1(F_l) ('lines') or on (F_l^2 - 0)/{+-1} ('xcoords')."""
    def canon(v):
        if mode == "lines":
            # normalise first nonzero coordinate to 1
            if v[0] % l:
                inv = pow(v[0], -1, l)
                return (1, (v[1] * inv) % l)
            return (0, 1)
        neg = ((-v[0]) % l, (-v[1]) % l)
        return min(v, neg)
    seen, sizes = set(), []
    pts = [(a, b) for a in range(l) for b in range(l) if (a, b) != (0, 0)]
    for v in pts:
        c = canon(v)
        if c in seen:
            continue
        size, w = 0, c
        while True:
            seen.add(w)
            size += 1
            w = canon(apply(M, w, l))
            if w == c:
                break
        sizes.append(size)
    return sorted(sizes)


def ddf_pattern(f):
    """Multiset of irreducible-factor degrees of a squarefree polynomial over F_p."""
    g = pari.gcd(f, pari.deriv(f))
    squarefree = pari.poldegree(g) == 0
    if not squarefree:
        F = pari.factormod(f)
        degs = []
        for i in range(len(F[0])):
            degs += [int(pari.poldegree(F[0][i]))] * int(F[1][i])
        return sorted(degs), False
    M = pari.factormodDDF(f)
    degs = []
    for i in range(len(M[0])):
        d = int(M[1][i])
        degs += [d] * (int(pari.poldegree(M[0][i])) // d)
    return sorted(degs), True


# ---------------------------------------------------------------- genus theory
def prime_discriminant(q):
    return q if q % 4 == 1 else -q


def kron(a, n):
    return int(pari.kronecker(a, n))


def order_index_factor(D, f):
    """h(f^2 D) / h(D) = f * prod_{l | f} (1 - (D/l)/l) for D < -4 (unit index 1)."""
    m = Fraction(f)
    if f > 1:
        for l in pari.factor(f)[0]:
            l = int(l)
            m *= 1 - Fraction(kron(D, l), l)
    return m


def redei_4rank(prime_divs):
    """4-rank of Cl(D) for odd fundamental D = prod q* (Redei): t - 1 - rank_F2(R),
    R_ij = [ (q_j* / q_i) = -1 ] for i != j, rows summing to 0."""
    t = len(prime_divs)
    R = [[0] * t for _ in range(t)]
    for i, qi in enumerate(prime_divs):
        for j, qj in enumerate(prime_divs):
            if i != j:
                R[i][j] = 1 if kron(prime_discriminant(qj), qi) == -1 else 0
        R[i][i] = sum(R[i][j] for j in range(t) if j != i) % 2
    # rank over F2
    rows = [int("".join(map(str, r)), 2) for r in R]
    rank = 0
    for bit in reversed(range(t)):
        piv = next((r for r in rows if (r >> bit) & 1), None)
        if piv is None:
            continue
        rows.remove(piv)
        rows = [r ^ piv if (r >> bit) & 1 else r for r in rows]
        rank += 1
    return t - 1 - rank, R


def redei_control(n_cases=400, seed=SEED):
    """Positive control: Redei 4-rank vs PARI quadclassunit on random small odd fundamental D."""
    import random
    rng = random.Random(seed)
    agree = tried = 0
    worst = None
    max_tested_4rank = 0
    while tried < n_cases:
        D = -rng.randrange(10**6, 10**11)
        if D % 4 != 1 or not pari.isfundamental(D):
            continue
        fa = pari.factor(-D)
        ps = [int(fa[0][i]) for i in range(len(fa[0]))]
        if len(ps) < 3:
            continue
        r4, _ = redei_4rank(ps)
        cyc = [int(c) for c in pari.quadclassunit(D)[1]]
        true4 = sum(1 for c in cyc if c % 4 == 0)
        true2 = sum(1 for c in cyc if c % 2 == 0)
        assert true2 == len(ps) - 1
        tried += 1
        max_tested_4rank = max(max_tested_4rank, true4)
        if r4 == true4:
            agree += 1
        else:
            worst = (D, r4, true4)
    return {"cases": tried, "agree": agree, "first_mismatch": worst,
            "max_true_4rank_seen": max_tested_4rank, "seed": seed,
            "D_range": "-10^11 < D <= -10^6, odd fundamental, >= 3 prime divisors",
            "reference": "PARI quadclassunit (GRH; exact at these sizes)"}


# ---------------------------------------------------------------- group structure check
def verify_structure(E, N, fac_e, g, trials=24):
    """Check E(F) = Z/g x Z/(N/g) via the exponent e = N/g: [e]R = O for random R, and
    for each prime l | e some sampled R with [e/l]R != O. Returns a dict."""
    e = N // g
    pari.setrand(SEED)
    pts = [pari.random(E) for _ in range(trials)]
    ann = all(pari.ellmul(E, R, e) == pari("[0]") for R in pts)
    witnesses = {}
    for l in fac_e:
        witnesses[str(l)] = any(pari.ellmul(E, R, e // l) != pari("[0]") for R in pts)
    return {"g": str(g), "exponent": str(e), "random_points": trials, "seed": SEED,
            "all_points_killed_by_exponent": ann, "exponent_exact_witnessed_for_every_prime": all(witnesses.values()),
            "ok": ann and all(witnesses.values())}


def prime_divisors_of(m, known):
    out = []
    for q in known:
        if m % q == 0:
            out.append(q)
    rest = m
    for q in out:
        while rest % q == 0:
            rest //= q
    assert rest == 1, "exponent has a prime factor outside the certified list"
    return out


# ---------------------------------------------------------------- main per curve
def analyse(name, P, H):
    t0 = time.time()
    rec = {"curve": name}
    p, a, b, n = int(P["p"]), int(P["a"]), int(P["b"]), int(P["n"])
    G = [int(P["gx"]), int(P["gy"])]
    certs = {}
    for lab, v in (("p", p), ("n", n)):
        c = certify(v)
        assert c["valid"]
        certs[str(v)] = c
    E = pari.ellinit([a, b], p)
    assert pari.ellisoncurve(E, G)
    assert pari.ellmul(E, G, n) == pari("[0]") and G != [0]
    t = p + 1 - n
    assert t * t <= 4 * p, "Hasse"
    assert n * n > 16 * p, "n > 4 sqrt(p): n is the only multiple of n in the Hasse interval"
    rec.update(p=str(p), n=str(n), t=str(t), t_bits=abs(t).bit_length(),
               hasse_ratio=float(Fraction(t * t, 4 * p)) ** 0.5,
               order_proof="n prime (ECPP), G on E, [n]G = O, G != O, t^2 <= 4p and n^2 > 16p => #E(F_p) = n",
               p_mod={str(m): p % m for m in (3, 4, 8, 12)}, t_mod={str(m): t % m for m in (2, 3, 4, 8, 9)})
    j = (1728 * 4 * a**3 * pow(4 * a**3 + 27 * b * b, -1, p)) % p
    rec["j"] = str(j)
    rec["j_special"] = j in (0, 1728 % p)
    rec["supersingular"] = (t % p == 0)

    # ---- Frobenius discriminant
    Dpi = t * t - 4 * p
    rec["Dpi"] = str(Dpi)
    rec["Dpi_bits"] = (-Dpi).bit_length()
    rec["Dpi_mod8"] = Dpi % 8
    fac = checked_factorization(-Dpi, H["Dpi"]["factors"], certs)
    rec["Dpi_factorization"] = [[str(q), e] for q, e in fac]
    rec["Dpi_factor_source"] = H["Dpi"]["source"]
    pari.addprimes([q for q, _ in fac])
    f_pi = 1
    core = -1
    for q, e in fac:
        f_pi *= q ** (e // 2)
        if e % 2:
            core *= q
    D_K = core if core % 4 == 1 else 4 * core
    assert D_K % 4 == 1, "odd D_K expected (t odd)"
    assert Dpi == f_pi * f_pi * D_K
    ramified = sorted(q for q, e in fac if e % 2)
    rec.update(f_pi=str(f_pi), D_K=str(D_K), D_K_bits=(-D_K).bit_length(),
               D_K_prime_divisors=[str(q) for q in ramified], omega_D_K=len(ramified),
               D_K_fundamental=True,
               D_K_mod8=D_K % 8, two_in_K=("inert" if D_K % 8 == 5 else "split"),
               log2_ratio_DK_over_p=math.log2(-D_K) - math.log2(p))
    assert pari.isfundamental(D_K)

    # ---- endomorphism ring candidates: Z[pi] <= End(E) <= O_K, conductor f_E | f_pi
    OK = Order(D_K)
    piK = frobenius_in(D_K, t, Dpi)
    assert OK.norm(piK) == p and OK.trace(piK) == t
    rec["pi_in_OK_basis"] = {"x": str(piK[0]), "y": str(piK[1]), "basis": "1, w=(1+sqrt(D_K))/2"}
    volcano = {}
    conductor_primes = [q for q, e in fac if e >= 2]
    f_E = 1
    for l in conductor_primes:
        h = dict(fac)[l] // 2
        assert h == 1, "only height-1 volcanoes are handled (sufficient for these curves)"
        phi = pari.polmodular(l, 0, pari.Mod(j, p))
        roots = [I(r) for r in pari.polrootsmod(phi)]
        # multiplicity-aware count
        Fphi = pari.factormod(phi)
        nroots_mult = sum(int(Fphi[1][i]) for i in range(len(Fphi[0])) if pari.poldegree(Fphi[0][i]) == 1)
        psi = pari.elldivpol(E, l) * pari.Mod(1, p)
        psi_roots = len(pari.polrootsmod(psi)) if l > 2 else None
        neighbours = []
        for r in roots:
            phr = pari.polmodular(l, 0, pari.Mod(r, p))
            neighbours.append(len(pari.polrootsmod(phr)))
        on_floor = (len(roots) == 1)
        volcano[str(l)] = {
            "height": h, "phi_roots_in_Fp": len(roots), "phi_linear_factors_with_multiplicity": nroots_mult,
            "psi_roots_in_Fp": psi_roots, "neighbour_root_counts": sorted(neighbours),
            "prediction_if_crater": l + 1, "prediction_if_floor": 1,
            "level": "floor" if on_floor else "crater"}
        if on_floor:
            f_E *= l ** h
    rec["volcano_at_conductor_primes"] = volcano
    D_E = f_E * f_E * D_K
    rec.update(f_E=str(f_E), D_End=str(D_E),
               End="O_K" if f_E == 1 else f"order of conductor {f_E}",
               End_equals_Zpi=(f_E == f_pi), index_End_over_Zpi=str(f_pi // f_E))
    O = Order(D_E)
    pi = frobenius_in(D_E, t, Dpi)
    assert O.norm(pi) == p and O.trace(pi) == t

    # ---- minimal non-scalar endomorphism degree
    min_norm = (1 - D_E) // 4
    rec["min_nonscalar_endomorphism_degree"] = {
        "value": str(min_norm), "bits": min_norm.bit_length(), "log2_over_p": math.log2(min_norm) - math.log2(p),
        "element": "w = (1+sqrt(D_End))/2 (norm (1+|D_End|)/4, trace 1); every element outside Z has norm >= this",
        "w_in_terms_of_pi": f"w = (pi - x)/y with pi = x + y w, x = {pi[0]}, y = {pi[1]}"}
    # pi acts as 1 on E(F_p) = <G>; pi = x + y w  =>  w acts on <G> as (1 - x)/y mod n
    lam_w = ((1 - pi[0]) * pow(pi[1], -1, n)) % n
    lam_w_signed = lam_w if lam_w <= n // 2 else lam_w - n
    rec["min_nonscalar_endomorphism_degree"]["eigenvalue_on_G"] = str(lam_w_signed)
    rec["min_nonscalar_endomorphism_degree"]["eigenvalue_on_G_bits"] = abs(lam_w_signed).bit_length()
    rec["frobenius_eigenvalues_mod_n"] = {"on_E(F_p)": 1, "other": str(p % n)}

    # ---- Kronecker table and small-prime splitting
    table = {}
    for l in pari.primes(int(pari.primepi(KRONECKER_MAX))):
        l = int(l)
        k = kron(D_K, l)
        table[l] = k
    rec["kronecker_D_K"] = {str(l): k for l, k in table.items()}
    rec["split_primes_lt_100"] = [l for l, k in table.items() if k == 1 and l < 100]
    rec["inert_primes_lt_100"] = [l for l, k in table.items() if k == -1 and l < 100]
    rec["ramified_primes_lt_1000"] = [l for l, k in table.items() if k == 0]
    rec["counts_lt_1000"] = {"split": sum(1 for k in table.values() if k == 1),
                             "inert": sum(1 for k in table.values() if k == -1),
                             "ramified": sum(1 for k in table.values() if k == 0)}
    ls = min(l for l, k in table.items() if k == 1)
    rec["smallest_split_prime"] = ls
    rec["order_lower_bound_smallest_split_class"] = math.ceil(math.log(min_norm) / math.log(ls))

    # ---- Galois action mod l: predicted orbit patterns vs factorization of Phi_l(j,X), psi_l
    gal = {}
    phi_ls = sorted(set(SMALL_L) | {q for q in ramified if q < EXTRA_PHI_MAX} | set(conductor_primes))
    for l in phi_ls:
        M = matrix_mod(O, pi, l)
        lines_pred = orbit_sizes(M, l, "lines")
        phi = pari.polmodular(l, 0, pari.Mod(j, p))
        lines_obs, sqf = ddf_pattern(phi)
        entry = {"type": ("ramified" if table.get(l, kron(D_K, l)) == 0 else
                          "split" if table.get(l, kron(D_K, l)) == 1 else "inert"),
                 "l_divides_index_End_over_Zpi": (f_pi // f_E) % l == 0,
                 "pi_matrix_mod_l": [list(M[0]), list(M[1])],
                 "rational_l_isogenies_predicted": lines_pred.count(1),
                 "phi_degree_pattern_predicted": lines_pred, "phi_degree_pattern_observed": lines_obs,
                 "phi_squarefree": sqf, "phi_match": lines_pred == lines_obs}
        if l in SMALL_L:
            x_pred = orbit_sizes(M, l, "xcoords")
            psi = pari.elldivpol(E, l) * pari.Mod(1, p)
            x_obs, sqf2 = ddf_pattern(psi)
            entry.update(psi_degree_pattern_predicted=x_pred, psi_degree_pattern_observed=x_obs,
                         psi_squarefree=sqf2, psi_match=x_pred == x_obs)
            # field of definition of E[l]: order of M in GL2(F_l)
            k, Mk = 1, M
            while Mk != ((1, 0), (0, 1)):
                Mk = tuple(tuple(sum(Mk[r][s] * M[s][c] for s in range(2)) % l for c in range(2)) for r in range(2))
                k += 1
            entry["degree_of_Fp(E[l])"] = k
        gal[str(l)] = entry
    rec["galois_mod_l"] = gal
    rec["galois_all_match"] = all(e["phi_match"] and e.get("psi_match", True) for e in gal.values())

    # ---- genus theory
    two_rank = len(ramified) - 1
    four_rank, R = redei_4rank(ramified)
    pstar = [prime_discriminant(q) for q in ramified]
    assert math.prod(pstar) == D_K
    rec["genus"] = {"prime_discriminants": [str(x) for x in pstar], "two_rank": two_rank,
                    "genera": 2 ** two_rank, "four_rank_redei": four_rank,
                    "redei_matrix": R, "h_divisible_by": 2 ** two_rank * 2 ** four_rank}

    # ---- class number: Euler product, GRH bounds (LLS 2015 Cor 1.3)
    q = -D_K
    ll = math.log(math.log(q))
    gamma = 0.5772156649015329
    br_up = ll - math.log(2) + 0.5 + 1 / ll
    br_lo = br_up + 14 * ll / math.log(q)
    log2_sqrt_q_over_pi = 0.5 * math.log2(q) - math.log2(math.pi)
    eul = {}
    for X in EULER_CHECKPOINTS:
        L = float(pari(f"prodeuler(r=2,{X},1/(1-kronecker({D_K},r)/r))"))
        eul[str(X)] = {"L1": L, "log2_h_est": log2_sqrt_q_over_pi + math.log2(L)}
    rec["class_number"] = {
        "formula": "h(D_K) = sqrt|D_K|/pi * L(1,chi_D_K)  (D_K < -4, w = 2)",
        "log2_sqrt_absD_over_pi": log2_sqrt_q_over_pi,
        "euler_product": eul,
        "grh_bounds_LLS2015": {"L1_upper": 2 * math.exp(gamma) * br_up,
                               "L1_lower": 1 / ((12 * math.exp(gamma) / math.pi**2) * br_lo),
                               "log2_h_upper": log2_sqrt_q_over_pi + math.log2(2 * math.exp(gamma) * br_up),
                               "log2_h_lower": log2_sqrt_q_over_pi - math.log2((12 * math.exp(gamma) / math.pi**2) * br_lo),
                               "source": "Lamzouri-Li-Soundararajan, Math. Comp. 84 (2015), arXiv:1309.3595v3, Thm 1.5 / Cor 1.3 (GRH, |D| >= 1e10)"},
        "h_End_over_h_OK": str(order_index_factor(D_K, f_E)),
    }
    # isogeny class: number of F_p-isomorphism classes with trace t = sum over f | f_pi of h(f^2 D_K)
    mult = sum(order_index_factor(D_K, int(d)) for d in pari.divisors(f_pi))
    rec["isogeny_class_size_over_h_OK"] = str(mult)

    # ---- Lenstra: E(F_{p^k}) = O/(pi^k - 1) for k = 1..LENSTRA_K
    lens = []
    pik = (1, 0)
    a_prev, a_cur = 2, t
    for k in range(1, LENSTRA_K + 1):
        pik = O.mul(pik, pi)
        x, y = pik
        g = math.gcd(x - 1, y)
        Nk = O.norm((x - 1, y))
        assert Nk == p**k + 1 - a_cur
        lens.append({"k": k, "g": str(g), "N_bits": Nk.bit_length(), "cyclic": g == 1,
                     "n_torsion_full": g % n == 0})
        a_prev, a_cur = a_cur, t * a_cur - p * a_prev
    rec["lenstra_E_Fpk"] = lens
    # twist: pi_t = -pi, E^t(F_p) = O/(pi + 1)
    gt = math.gcd(pi[0] + 1, pi[1])
    rec["twist_structure_g"] = str(gt)

    # ---- twist order
    tw = p + 1 + t
    twfac = checked_factorization(tw, H["twist"]["factors"], certs)
    rec["twist_order"] = str(tw)
    rec["twist_factorization"] = [[str(q), e] for q, e in twfac]
    rec["twist_largest_prime_bits"] = max(q for q, _ in twfac).bit_length()
    rec["twist_rho_bits"] = 0.5 * math.log2(max(q for q, _ in twfac)) + 0.5 * math.log2(math.pi / 4)

    # ---- empirical group-structure checks (k = 2 over F_{p^2}; twist over F_p)
    N2 = n * tw
    g2 = int(lens[1]["g"])
    known = [n] + [q for q, _ in twfac]
    E2 = pari.ellinit([a, b], pari.ffgen([p, 2]))
    rec["check_E_Fp2"] = verify_structure(E2, N2, prime_divisors_of(N2 // g2, known), g2)
    rec["check_E_Fp2"]["lenstra_prediction"] = f"Z/{g2} x Z/(N2/{g2})"
    # twist model y^2 = x^3 + a d^2 x + b d^3 with d a non-residue
    d = 2
    while kron(d, p) != -1:
        d += 1
    Et = pari.ellinit([a * d * d % p, b * d**3 % p], p)
    rec["check_twist"] = verify_structure(Et, tw, prime_divisors_of(tw // gt, [q for q, _ in twfac]), gt)
    rec["check_twist"]["nonresidue_d"] = d
    rec["seconds"] = round(time.time() - t0, 1)
    return rec, certs


def main():
    P = json.load(open(OUT / "params.json"))
    H = json.load(open(OUT / "factor_hints.json"))
    names = sys.argv[1:] or list(P)
    (OUT / "certs").mkdir(exist_ok=True)
    res_path = OUT / "cm_structure.json"
    allres = json.load(open(res_path)) if res_path.exists() else {}
    allres["_meta"] = {"pari": str(pari.version()), "cypari2": __import__("importlib.metadata").metadata.version("cypari2"), "seed": SEED,
                       "script": "scripts/cm_structure.py"}
    if "redei_control" not in allres:
        allres["redei_control"] = redei_control()
        print("redei control:", allres["redei_control"], flush=True)
    for name in names:
        rec, certs = analyse(name, P[name], H[name])
        allres[name] = rec
        (OUT / "certs" / f"{name}.json").write_text(json.dumps(certs, indent=0) + "\n")
        res_path.write_text(json.dumps(allres, indent=1) + "\n")
        print(f"{name}: f_pi={rec['f_pi']} D_K bits={rec['D_K_bits']} End={rec['End']} "
              f"galois_match={rec['galois_all_match']} Fp2_ok={rec['check_E_Fp2']['ok']} "
              f"twist_ok={rec['check_twist']['ok']} ({rec['seconds']} s)", flush=True)


if __name__ == "__main__":
    main()
