"""Fourier spectra of the decomposable sets: every character at once.

If the set S_j = {R : D_j(R)} correlates with any character chi of a group in which the
point is cheaply represented, then chi(R') is a cheap informative test. Three groups:

- additive characters of F_p on the abscissa:      e(a x / p),       a in F_p
- multiplicative characters of F_p^* on x:          e(t ind_g(x) / (p - 1))
- characters of the curve group E(F_p) = Z/N:       e(t log_G(R) / N)  (needs the
  discrete logarithm, so not a cheap test; it measures whether S_j has group structure)

For each, the indicator of S_j restricted to the support (curve abscissas, or curve
points) is centred at its density and transformed by FFT; the largest normalised
coefficient max |f^(chi)| / sqrt(|support|) over non-trivial chi is compared with the same
maximum for label permutations within the support (the null). A ratio well above the null
maximum means a character carries information.

The factor base itself is also transformed over Z/N: a factor base concentrated on a Bohr
set (a large coefficient) would make its sumsets structured (additive combinatorics).
"""

from __future__ import annotations

import json
import math
import sys

import numpy as np

from .informative import CURVES, build


def primitive_root(p: int) -> int:
    from .ecc import factorize

    fs = list(factorize(p - 1))
    g = 2
    while any(pow(g, (p - 1) // q, p) == 1 for q in fs):
        g += 1
    return g


def _maxcoef(values: np.ndarray, support: np.ndarray) -> float:
    """values: real array over the group (zero outside the support), already centred."""
    F = np.fft.fft(values)
    F[0] = 0
    return float(np.max(np.abs(F)) / math.sqrt(support.sum()))


def spectrum_test(labels: np.ndarray, support: np.ndarray, perms: int = 20, seed: int = 0) -> dict:
    idx = np.flatnonzero(support)
    y = labels[idx].astype(float)
    dens = y.mean()
    vals = np.zeros(len(support))
    vals[idx] = y - dens
    obs = _maxcoef(vals, support)
    rng = np.random.default_rng(seed)
    null = []
    for _ in range(perms):
        vals[idx] = rng.permutation(y) - dens
        null.append(_maxcoef(vals, support))
    null = np.array(null)
    return {"observed": obs, "null_mean": float(null.mean()), "null_max": float(null.max()),
            "null_sd": float(null.std(ddof=1)), "z": float((obs - null.mean()) / (null.std(ddof=1) or 1e-12)),
            "density": float(dens)}


def run(bits: int, seed: int, log=print) -> list[dict]:
    ds = build(bits, seed)
    E, N, G = ds.E, ds.N, ds.G
    p = E.p
    rows = []
    # additive: indexed by x in [0, p)
    for j in (2, 3):
        lab = np.zeros(p)
        sup = np.zeros(p, dtype=bool)
        for P, l in zip(ds.points, ds.labels[j]):
            lab[P[0]] = l
            sup[P[0]] = True
        r = spectrum_test(lab, sup)
        rows.append({"bits": bits, "seed": seed, "group": "additive F_p", "label": f"D{j}", **r})
        log(f"{bits}b seed {seed} additive    D{j}: max coef {r['observed']:.2f} vs null max {r['null_max']:.2f} (z {r['z']:.1f})")
    # multiplicative: index t = ind_g(x) in Z/(p-1)
    g = primitive_root(p)
    ind = np.zeros(p, dtype=np.int64)
    acc = 1
    for t in range(p - 1):
        ind[acc] = t
        acc = acc * g % p
    for j in (2, 3):
        lab = np.zeros(p - 1)
        sup = np.zeros(p - 1, dtype=bool)
        for P, l in zip(ds.points, ds.labels[j]):
            if P[0]:
                lab[ind[P[0]]] = l
                sup[ind[P[0]]] = True
        r = spectrum_test(lab, sup)
        rows.append({"bits": bits, "seed": seed, "group": "multiplicative F_p*", "label": f"D{j}", **r})
        log(f"{bits}b seed {seed} multiplic.  D{j}: max coef {r['observed']:.2f} vs null max {r['null_max']:.2f} (z {r['z']:.1f})")
    # group: k = log_G(R) in Z/N, both R and -R carry the label
    logs = {}
    Q = None
    for k in range(N):
        if Q is not None:
            logs[Q[0]] = logs.get(Q[0], k)  # first of k, N - k
        Q = E.add(Q, G)
    for j in (2, 3):
        lab = np.zeros(N)
        sup = np.zeros(N, dtype=bool)
        for P, l in zip(ds.points, ds.labels[j]):
            k = logs[P[0]]
            for kk in (k, N - k):
                lab[kk] = l
                sup[kk] = True
        r = spectrum_test(lab, sup)
        rows.append({"bits": bits, "seed": seed, "group": "curve group Z/N", "label": f"D{j}", **r})
        log(f"{bits}b seed {seed} group Z/N   D{j}: max coef {r['observed']:.2f} vs null max {r['null_max']:.2f} (z {r['z']:.1f})")
    # the factor base itself over Z/N, against random subsets of the same size
    from .informative import ELLS

    for ell in sorted(set(ELLS.values())):
        fb = ds.fb[ell]
        ind_fb = np.zeros(N)
        for P in fb:
            k = logs[P[0]]
            ind_fb[k] = 1
            ind_fb[N - k] = 1
        F = np.abs(np.fft.fft(ind_fb))
        F[0] = 0
        obs = float(F.max() / math.sqrt(ind_fb.sum()))
        rng = np.random.default_rng(1)
        null = []
        for _ in range(20):
            rnd = np.zeros(N)
            ks = rng.choice(np.arange(1, N), size=len(fb), replace=False)
            rnd[ks] = 1
            rnd[N - ks] = 1
            Fr = np.abs(np.fft.fft(rnd))
            Fr[0] = 0
            null.append(Fr.max() / math.sqrt(rnd.sum()))
        null = np.array(null)
        r = {"observed": obs, "null_mean": float(null.mean()), "null_max": float(null.max()),
             "null_sd": float(null.std(ddof=1)), "z": float((obs - null.mean()) / null.std(ddof=1))}
        rows.append({"bits": bits, "seed": seed, "group": "factor base over Z/N", "label": f"ell={ell}", **r})
        log(f"{bits}b seed {seed} FB(ell={ell}) over Z/N: max coef {obs:.2f} vs random-set null max {r['null_max']:.2f} (z {r['z']:.1f})")
    return rows


if __name__ == "__main__":
    out = []
    for bits, seed in CURVES:
        out += run(bits, seed)
    with open("results/fourier.json", "w") as f:
        json.dump(out, f, indent=1)
