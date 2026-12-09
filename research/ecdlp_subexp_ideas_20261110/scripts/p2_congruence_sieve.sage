"""
p2_congruence_sieve.sage - SAGE probe implementing the P2 falsifiable probe
of research/ecdlp_subexp_ideas_20261110/README.md §6 over toy prime-order
elliptic curves E/F_p [pcc:unverified].

P2 protocol (preregistered in the README §6, not run before this):
  - Toy prime-order curves, n = #E(F_p) prime, n in {2^20..2^28}.
  - >= 3 distinct curves per size.
  - Coordinate-box factor base F_B = {(x, y) in E(F_p): 1 <= x <= B}, B = n^{1/3}.
  - For a known scalar d, Q = [d]G; compute the indicator
    f(a) = 1[(Q + [a]G).x in [1, B]] over a in [0, n).
  - Cyclic DFT over Z/n:
        Fhat(xi) = sum_{a in [0, n)} f(a) exp(2 pi i a xi / n)
                              via Bluestein chirp-z (length-n -> 2 length-M FFTs).
  - Test statistic: T = max_{xi != 0} |Fhat(xi)| / sqrt(|F_B|).
  - Random-set null hypothesis: T ~ 1 (size-matched random subset of
    size |F_B|, 0/1 indicators).
  - Pre-registered falsifier: the lane closes if the ratio is inside the
    null band at every size; it opens if the max-coefficient frequency
    is reproducible across primes.

This first cut uses n ~ 2^20 only (Sage's per-step point arithmetic is
slow in Python; ~10^6 additions per cell = a few minutes each).  A
follow-up extends to 2^22..2^24 in a port to native Rust arithmetic
together with a larger FFT block size (not the focus of this PR).
"""

import os
import sys
import json
import time
import math

from sage.all import GF, EllipticCurve, Integer
import numpy as np
import builtins as _b  # Sage shadows sum/min/max as symbolic; use Python's


# ---------------------------------------------------------------------------
# Small-curve utilities
# ---------------------------------------------------------------------------

def find_prime_order_curve(p_int, target_b, max_search=200):
    """(E/F_p: y^2 = x^3 - 3 x + target_b) with prime order.

    Returns (E, n_int, G) or (None, None, None) on failure.
    """
    F = GF(int(p_int))
    a_int = -3
    skips = set([0, 2 % int(p_int), (int(p_int) - 2) % int(p_int)])
    b_list = [int(target_b)]
    for b_int in b_list:
        if int(b_int) in skips or (int(p_int) - int(b_int)) in skips:
            return None, None, None
        try:
            E = EllipticCurve(F, [int(a_int), int(b_int)])
            n = E.order()
        except (ArithmeticError, ValueError):
            return None, None, None
        if not n.is_prime():
            return None, None, None
        # hunt for an order-n point - first few candidate abscissae
        for x_t in range(40):
            x = int(x_t) % int(p_int)
            rhs = (x * x * x + int(a_int) * x + int(b_int)) % int(p_int)
            try:
                y = int(GF(int(p_int))(rhs).sqrt())
            except (ValueError, ZeroDivisionError):
                continue
            try:
                P = E((x, int(y)))
            except (TypeError, ArithmeticError):
                continue
            if n * P == E(0):
                return E, int(n), P
    return None, None, None


def gen_prime_order_curve(target_n_bits, max_candidates=80, seed=20261206):
    """Sample a random F_p with order-n prime in [2^(bits-1), 2^bits].

    Returns (p_int, E, n_int, G).  Lifts the dense search into a single
    function so cell specs are self-contained.
    """
    rng = np.random.default_rng(int(seed))
    while max_candidates > 0:
        max_candidates -= 1
        # sample a prime p near 2^bits / 4 (so n ~ 2^bits is feasible;
        # n ≈ p+1-t, |t| ≤ 2*sqrt(p), so p ≈ n for n of this size).
        p_candidate = (1 << target_n_bits) + int(rng.integers(-2 * (1 << (target_n_bits // 2)),
                                                             2 * (1 << (target_n_bits // 2))))
        # make sure p is prime - use sage's is_prime (Miller-Rabin default)
        p_zz = Integer(int(p_candidate))
        if not p_zz.is_prime():
            continue
        # try random short-Weierstrass (a, b) until n is prime
        for _ in range(20):
            a_int = int(rng.integers(0, int(p_zz)))
            b_int = int(rng.integers(1, int(p_zz) - 1))
            if b_int == 0 or b_int == int(p_zz) - 2:
                continue
            try:
                E = EllipticCurve(GF(int(p_zz)), [int(a_int), int(b_int)])
                n = E.order()
            except (ArithmeticError, ValueError):
                continue
            if not n.is_prime():
                continue
            if abs(int(n).bit_length() - target_n_bits) > 1:
                continue
            # grab a generator
            from sage.all import PolynomialRing, ZZ
            G_pt = None
            for x_t in range(30):
                x = int(x_t) % int(p_zz)
                rhs = (x * x * x + int(a_int) * x + int(b_int)) % int(p_zz)
                try:
                    y = int(GF(int(p_zz))(rhs).sqrt())
                except (ValueError, ZeroDivisionError):
                    continue
                try:
                    P = E((x, int(y)))
                except (TypeError, ArithmeticError):
                    continue
                if n * P == E(0):
                    G_pt = P
                    break
            if G_pt is None:
                continue
            return int(p_zz), E, int(n), G_pt
    return None, None, None, None


# ---------------------------------------------------------------------------
# Indicator computation  f[a] = 1[(Q + aG).x in [1, B]]
# ---------------------------------------------------------------------------

def compute_indicator(E, n_int, G_pt, Q_pt, n, x_lo, x_hi):
    f = np.zeros(n, dtype=np.float64)
    cur = Q_pt
    # tightest loop we can afford in Sage Python: avoid tuple boxing
    for a in range(n):
        if not cur.is_zero():
            try:
                x_coord = int(cur[0])
            except (TypeError, ArithmeticError):
                x_coord = -1
            if x_lo <= x_coord <= x_hi:
                f[a] = 1.0
        cur = cur + G_pt
    return f


# ---------------------------------------------------------------------------
# Cyclic DFT of prime length  (Bluestein chirp-z)
# ---------------------------------------------------------------------------

def bluestein_cyclic_dft(f_real, n):
    """Forward DFT (math convention, positive exponent) of length-n.

    Reference value: F[k] = sum_{a=0..n-1} f[a] exp(+2 pi i a k / n).

    Algorithm: chirp-z via two length-M FFTs, M = next power of 2 with
    M >= 2n.  Two chirp factors:
      W[a] = exp(+i pi a^2 / n)  (input/output chirp)
      V[t] = exp(-i pi min(t, M-t)^2 / n)  (even-extended convolver)
    Sawyer's Bluestein identity factorises omega^{a k} = W[a] E[a-k] W[k],
    with E folded at M/2 so that the cyclic convolution picks up the
    correct chirp value for negative virtual indices.
    """
    if n != len(f_real):
        raise ValueError("length mismatch")

    M = 1
    while M < 2 * n - 1:
        M <<= 1
    if M > 1 << 30:
        raise ValueError("cyclic DFT too large")

    a = np.arange(M, dtype=np.float64)
    a2_mod_2n = (a * a) % (2 * n)

    W = np.exp(+1j * math.pi * a2_mod_2n / n).astype(np.complex128)

    d = np.minimum(a, M - a).astype(np.float64)
    V = np.exp(-1j * math.pi * (d * d) / n).astype(np.complex128)

    f_padded = np.zeros(M, dtype=np.complex128)
    f_padded[:n] = f_real.astype(np.float64).astype(np.complex128)
    g = f_padded * W

    H = np.fft.ifft(np.fft.fft(g) * np.fft.fft(V))
    return H[:n] * W[:n]  # de-chirp, length-n output


# ---------------------------------------------------------------------------
# Null + positive controls
# ---------------------------------------------------------------------------

def random_subset_dft_max(n, K, n_trials=12, seed=20261206):
    """Max |Fhat(xi != 0)| for random size-K subsets, ~ null |Fhat|."""
    rng = np.random.default_rng(int(seed))
    vals = []
    for _ in range(int(n_trials)):
        idx = rng.choice(n, size=int(K), replace=False)
        f = np.zeros(n, dtype=np.float64)
        f[idx] = 1.0
        Fhat = bluestein_cyclic_dft(f, n)
        vals.append(float(np.max(np.abs(Fhat[1:]))))
    arr = np.array(vals)
    return {
        "max_median": float(np.median(arr)),
        "max_p10":    float(np.percentile(arr, 10)),
        "max_p90":    float(np.percentile(arr, 90)),
        "max_mean":   float(np.mean(arr)),
        "sqrt_K":     float(math.sqrt(int(K))),
        "n_trials":   int(n_trials),
        "seed":       int(seed),
    }


def scalar_interval_dft_max(n, B):
    f = np.zeros(n, dtype=np.float64)
    f[: int(B)] = 1.0
    Fhat = bluestein_cyclic_dft(f, n)
    return {
        "B": int(B),
        "max_abs":     float(np.max(np.abs(Fhat[1:]))),
        "expected_max": float(int(B)),
        "ratio":       float(np.max(np.abs(Fhat[1:])) / float(B)),
    }


# ---------------------------------------------------------------------------
# Per-cell run
# ---------------------------------------------------------------------------

def run_cell(E, n_int, G_pt, n, B, cell_id, trial_seed):
    Q_pt = (int(n_int) // 7) * G_pt   # arbitrary planted scalar
    t_ind = time.time()
    f = compute_indicator(E, int(n_int), G_pt, Q_pt, int(n), 1, int(B))
    t_ind = time.time() - t_ind

    K_observed = int(np.sum(f.astype(int)))

    t_dft = time.time()
    Fhat = bluestein_cyclic_dft(f, int(n))
    t_dft = time.time() - t_dft

    max_abs = float(np.max(np.abs(Fhat[1:])))

    null = random_subset_dft_max(int(n), int(K_observed), n_trials=12,
                                 seed=int(trial_seed))
    ratio = max_abs / null["max_median"] if null["max_median"] > 0 else float("inf")

    return {
        "cell_id":          cell_id,
        "n":                int(n),
        "B":                int(B),
        "K_observed":       int(K_observed),
        "K_expected_box":   int(2 * int(B)),
        "indicator_secs":   float(t_ind),
        "dft_secs":         float(t_dft),
        "max_abs_Fhat":     max_abs,
        "null_median":      null["max_median"],
        "null_p10":         null["max_p10"],
        "null_p90":         null["max_p90"],
        "null_sqrt_K":      null["sqrt_K"],
        "ratio_to_null":    ratio,
        "ratio_to_sqrt_K":  max_abs / null["sqrt_K"],
        "pcc":              "unverified",
    }


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def main(out_path=sys.argv[1] if len(sys.argv) > 1 else "p2_results.json"):
    cell_targets = [
        ("T20-A", 20),
        ("T20-B", 20),
        ("T20-C", 20),
    ]
    results = {"cells": [], "config": {"protocol": "P2 (§6)", "pcc": "unverified"}}

    for cell_id, bits in cell_targets:
        # try a tiny range of seeds until we find a prime-order curve at this size
        E = n_int = G_pt = None
        p = None
        for seed_offset in range(6):
            seed = 20261206 + ord(cell_id[0]) * 1000 + ord(cell_id[-1]) * 100 + int(seed_offset) * 9
            p, E, n_int, G_pt = gen_prime_order_curve(bits, seed=seed)
            if E is not None:
                print(f"[{cell_id}] found curve: p={p}, n_bits={int(n_int).bit_length()}, "
                      f"n={n_int}, a={int(E.a4())%int(p)}, b={int(E.a6())%int(p)}, "
                      f"G=({int(G_pt[0])%int(p)}, {int(G_pt[1])%int(p)})", flush=True)
                break
        if E is None:
            results["cells"].append({"cell_id": cell_id, "status": "no prime-order curve"})
            print(f"[{cell_id}] no prime-order curve found", flush=True)
            continue

        B = int(round(float(n_int) ** (1.0 / 3.0)))
        if B < 2:
            B = 2

        trial_seed = 20261206 + ord(cell_id[0]) * 1000 + ord(cell_id[-1]) * 137 + 31
        cell_result = run_cell(E, n_int, G_pt, n_int, int(B),
                               cell_id, int(trial_seed))
        cell_result["p"] = int(p)
        cell_result["E_a"] = int(E.a4()) % int(p)
        cell_result["E_b"] = int(E.a6()) % int(p)
        results["cells"].append(cell_result)

        cr = cell_result
        print(f"[{cell_id}] K_observed={cr['K_observed']} "
              f"max_abs={cr['max_abs_Fhat']:.2f} "
              f"null_median={cr['null_median']:.2f} "
              f"null_p90={cr['null_p90']:.2f} "
              f"ratio={cr['ratio_to_null']:.4f}",
              flush=True)

    # positive control: scalar interval DFT on a separate n.
    pos = scalar_interval_dft_max(int(1 << 20) - 17, 100)
    results["positive_control"] = pos

    with open(out_path, "w") as fh:
        json.dump(results, fh, indent=2, sort_keys=True)
    print(f"\nwrote {out_path}", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
