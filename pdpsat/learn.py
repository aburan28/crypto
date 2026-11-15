"""Can any low-complexity function of the point's bits predict decomposability?

The single-feature battery (informative.py) tests one function at a time. Here learners
search a large function class at once: trained on every class of curve A, scored by AUC
on every class of held-out curve B (and on a held-out quarter of A).

Inputs per point R: the bits of x and y, the bits of x(2R), Legendre symbols of x + c for
|c| <= 16, and one-hot residues of x modulo 3, 5, 7, 9, 11, 13.
Learners: logistic regression on those inputs plus all pairwise products of the x, y bits
(degree-2 Boolean functions); a one-hidden-layer network (256 ReLU units, Adam).
Labels: D_2, D_3 as in informative.py; D_1 (x < 2^ell, read off the top bits) is the positive
control that the learners must find.
"""

from __future__ import annotations

import json
import math

import numpy as np

from .ecc import legendre
from .informative import CURVES, build


def inputs(ds) -> np.ndarray:
    p, L = ds.E.p, ds.E.p.bit_length()
    rows = []
    for P in ds.points:
        x, y = P
        D = ds.E.add(P, P)
        x2 = D[0] if D else 0
        r = [(x >> i) & 1 for i in range(L)] + [(y >> i) & 1 for i in range(L)] + [(x2 >> i) & 1 for i in range(L)]
        r += [legendre((x + c) % p, p) for c in range(-16, 17)]
        for q in (3, 5, 7, 9, 11, 13):
            r += [int(x % q == t) for t in range(q)]
        rows.append(r)
    return np.array(rows, dtype=np.float32)


def quad(X: np.ndarray, nbits: int) -> np.ndarray:
    B = X[:, :nbits]
    i, j = np.triu_indices(nbits, 1)
    return np.hstack([X, (B[:, i] * B[:, j]).astype(np.float32)])


def auc(scores: np.ndarray, y: np.ndarray) -> float:
    order = np.argsort(scores)
    ranks = np.empty(len(scores))
    ranks[order] = np.arange(1, len(scores) + 1)
    pos = y == 1
    n1, n0 = pos.sum(), (~pos).sum()
    return float((ranks[pos].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)) if n1 and n0 else 0.5


def standardize(Xa, Xb):
    mu, sd = Xa.mean(0), Xa.std(0) + 1e-6
    return (Xa - mu) / sd, (Xb - mu) / sd


def logistic(Xa, ya, Xb, epochs=300, lr=0.5, l2=1e-3):
    Xa, Xb = standardize(Xa, Xb)
    w = np.zeros(Xa.shape[1], np.float32)
    b = 0.0
    for _ in range(epochs):
        z = Xa @ w + b
        pr = 1 / (1 + np.exp(-z))
        g = pr - ya
        w -= lr * (Xa.T @ g / len(ya) + l2 * w)
        b -= lr * g.mean()
    return Xa @ w + b, Xb @ w + b


def mlp(Xa, ya, Xb, hidden=256, epochs=40, lr=1e-3, batch=512, seed=0):
    Xa, Xb = standardize(Xa, Xb)
    rng = np.random.default_rng(seed)
    d = Xa.shape[1]
    W1 = (rng.standard_normal((d, hidden)) * math.sqrt(2 / d)).astype(np.float32)
    b1 = np.zeros(hidden, np.float32)
    W2 = (rng.standard_normal(hidden) * math.sqrt(1 / hidden)).astype(np.float32)
    b2 = np.float32(0)
    params = [W1, b1, W2]
    m = [np.zeros_like(q) for q in params] + [0.0]
    v = [np.zeros_like(q) for q in params] + [0.0]
    t = 0
    for _ in range(epochs):
        perm = rng.permutation(len(ya))
        for s in range(0, len(ya), batch):
            idx = perm[s:s + batch]
            X, y = Xa[idx], ya[idx]
            H = np.maximum(X @ W1 + b1, 0)
            z = H @ W2 + b2
            g = (1 / (1 + np.exp(-z)) - y) / len(y)
            gW2, gb2 = H.T @ g, g.sum()
            gH = np.outer(g, W2) * (H > 0)
            gW1, gb1 = X.T @ gH, gH.sum(0)
            t += 1
            for k, (q, gq) in enumerate(zip([W1, b1, W2, None], [gW1, gb1, gW2, gb2])):
                m[k] = 0.9 * m[k] + 0.1 * gq
                v[k] = 0.999 * v[k] + 0.001 * gq * gq
                step = lr * (m[k] / (1 - 0.9 ** t)) / (np.sqrt(v[k] / (1 - 0.999 ** t)) + 1e-8)
                if q is None:
                    b2 = b2 - step
                else:
                    q -= step

    def f(X):
        return np.maximum(X @ W1 + b1, 0) @ W2 + b2

    return f(Xa), f(Xb)


def run(log=print) -> list[dict]:
    A, B = build(*CURVES[0]), build(*CURVES[1])
    XA, XB = inputs(A), inputs(B)
    L = A.E.p.bit_length()
    out = []
    rng = np.random.default_rng(0)
    split = rng.random(len(A.points)) < 0.75
    for j in (1, 2, 3):
        ya = np.array(A.labels[j], np.float32)
        yb = np.array(B.labels[j], np.float32)
        for name, fit in (("logistic+pairs", lambda Xa, y, Xb: logistic(quad(Xa, 2 * L), y, quad(Xb, 2 * L))),
                          ("mlp-256", mlp)):
            _, sb = fit(XA, ya, XB)
            _, sa_test = fit(XA[split], ya[split], XA[~split])
            r = {"label": f"D{j}", "learner": name, "auc_heldout_curve": auc(sb, yb),
                 "auc_heldout_quarter": auc(sa_test, ya[~split]), "density_A": float(ya.mean())}
            out.append(r)
            log(f"D{j} {name:15s}: AUC held-out curve {r['auc_heldout_curve']:.4f}, held-out quarter {r['auc_heldout_quarter']:.4f}")
    with open("results/learn.json", "w") as f:
        json.dump(out, f, indent=1)
    return out


if __name__ == "__main__":
    run()
