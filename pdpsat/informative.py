"""Search for a structure that makes a partial choice of points informative about their sum.

After choosing some factor-base points, the residual target R' = R - sum P_i is known
exactly; what is unknown is whether R' splits into the remaining j factor-base points.
A partial choice is informative only if some cheap function f(R') predicts the label
    D_j(R') = [R' = sum of j factor-base points, signs free]
better than its base rate. If such an f exists, a decomposer can prune partial choices;
if every cheap f is independent of D_j, partial choices carry no exploitable information
and decomposition is generic search.

Protocol.
- Ground truth: on small prime-order curves every class {R, -R} (one per abscissa) is
  labelled exactly with D_1, D_2, D_3 for an interval factor base x < 2^ell (ell chosen
  so each label has density near 1/2).
- A feature is any function of the curve and the point that costs O(1) group operations
  and does not test factor-base membership of R' minus a factor-base point (that is one
  step of enumeration, not structure). Continuous features are binned into 10 quantiles.
- Score: plug-in mutual information I(f; D_j) in bits with the Miller-Madow correction,
  against a permutation null (labels shuffled 200 times): z = (I - mean_null) / sd_null.
  Significance after Bonferroni over every (feature, label) pair tested.
- Generalisation: a decision table (feature value -> majority label) fitted on curve A is
  scored on held-out curve B by balanced accuracy; advantage = balanced accuracy - 1/2.
A structure is reported as found only if its mutual information is significant (after
Bonferroni) on curve A AND, computed independently, on held-out curve B.

    python3 -m pdpsat.informative run [module ...]   # results/informative.jsonl
    python3 -m pdpsat.informative report             # results/INFORMATIVE.md
"""

from __future__ import annotations

import importlib
import json
import math
import random
import sys
import time
from dataclasses import dataclass, field
from typing import Callable

from .ecc import Curve, Point, factor_base, random_prime_order_curve
from .rng import Rng

# (bits, seed) of the evaluation curve and the held-out curve; ell per label.
CURVES = [(18, 0), (18, 1)]
ELLS = {1: 9, 2: 9, 3: 6}


@dataclass
class Dataset:
    E: Curve
    N: int
    G: Point
    bits: int
    seed: int
    points: list  # one point per class {R, -R}, sorted by x
    labels: dict  # j -> list[int] aligned with points
    fb: dict = field(default_factory=dict)  # ell -> factor base


def build(bits: int, seed: int) -> Dataset:
    E, N, G = random_prime_order_curve(bits, Rng(f"informative/{bits}/{seed}"))
    pts = []
    for x in range(E.p):
        P = E.lift_x(x)
        if P is not None and P[1] != 0:
            pts.append(P)
    fbs = {ell: factor_base(E, ell) for ell in set(ELLS.values())}
    labels = {}
    # D_1: x < 2^ell
    labels[1] = [int(P[0] < (1 << ELLS[1])) for P in pts]
    # D_2: x(+-P +- Q) for distinct P, Q in the factor base
    fb = fbs[ELLS[2]]
    S2 = set()
    for i in range(len(fb)):
        for j in range(i + 1, len(fb)):
            for Q in (E.add(fb[i], fb[j]), E.add(fb[i], E.neg(fb[j]))):
                if Q is not None:
                    S2.add(Q[0])
    labels[2] = [int(P[0] in S2) for P in pts]
    # D_3: distinct triples
    fb = fbs[ELLS[3]]
    pair = {}
    for i in range(len(fb)):
        for j in range(i + 1, len(fb)):
            for sj in (1, -1):
                T = E.add(fb[i], fb[j] if sj == 1 else E.neg(fb[j]))
                pair.setdefault(T, []).append((i, j))
    S3 = set()
    for T, ijs in pair.items():
        for k in range(len(fb)):
            for sk in (1, -1):
                if any(k in ij for ij in ijs):
                    if all(k in ij for ij in ijs):
                        continue
                U = E.add(T, fb[k] if sk == 1 else E.neg(fb[k]))
                if U is not None:
                    S3.add(U[0])
    labels[3] = [int(P[0] in S3) for P in pts]
    return Dataset(E, N, G, bits, seed, pts, labels, fbs)


# --- scoring ----------------------------------------------------------------------------

def _bin(values: list, nbins: int = 10) -> list:
    """Small categorical features pass through. Numeric features are cut at quantile
    thresholds of their VALUES, so equal values always share a bin (ranking ties by
    position would split them by abscissa order and can fake significance)."""
    distinct = set(values)
    if len(distinct) <= 32:
        return [hash(v) for v in values]
    vals = sorted(v for v in values if v is not None)
    edges = sorted({vals[min(len(vals) - 1, (k * len(vals)) // nbins)] for k in range(1, nbins)})
    import bisect

    return [-1 if v is None else bisect.bisect_right(edges, v) for v in values]


def mutual_information(f: list, y: list) -> float:
    n = len(y)
    joint, cf, cy = {}, {}, {}
    for a, b in zip(f, y):
        joint[(a, b)] = joint.get((a, b), 0) + 1
        cf[a] = cf.get(a, 0) + 1
        cy[b] = cy.get(b, 0) + 1
    mi = 0.0
    for (a, b), c in joint.items():
        mi += c / n * math.log2(c * n / (cf[a] * cy[b]))
    # Miller-Madow bias correction
    mi -= (len(joint) - len(cf) - len(cy) + 1) / (2 * n * math.log(2))
    return mi


def permutation_z(f: list, y: list, reps: int = 200, seed: int = 0) -> tuple[float, float, float]:
    mi = mutual_information(f, y)
    rnd = random.Random(seed)
    yy = list(y)
    null = []
    for _ in range(reps):
        rnd.shuffle(yy)
        null.append(mutual_information(f, yy))
    mu = sum(null) / reps
    sd = math.sqrt(sum((v - mu) ** 2 for v in null) / (reps - 1)) or 1e-12
    return mi, mu, (mi - mu) / sd


def table_advantage(f_train, y_train, f_test, y_test) -> float:
    """Balanced accuracy - 1/2 of a feature-value -> majority-label table, on held-out data."""
    base = sum(y_train) / len(y_train)
    stats = {}
    for a, b in zip(f_train, y_train):
        s = stats.setdefault(a, [0, 0])
        s[b] += 1
    rule = {a: int(s[1] / (s[0] + s[1]) > base) for a, s in stats.items()}
    tp = fn = tn = fp = 0
    for a, b in zip(f_test, y_test):
        pred = rule.get(a, int(base > 0.5))
        if b:
            tp += pred
            fn += 1 - pred
        else:
            fp += pred
            tn += 1 - pred
    tpr = tp / (tp + fn) if tp + fn else 0.5
    tnr = tn / (tn + fp) if tn + fp else 0.5
    return (tpr + tnr) / 2 - 0.5


# --- features -----------------------------------------------------------------------------

# name -> (family, function(ds: Dataset, P: Point) -> value). Modules register more.
FEATURES: dict[str, tuple[str, Callable]] = {}


def feature(name: str, family: str):
    def deco(fn):
        FEATURES[name] = (family, fn)
        return fn
    return deco


def evaluate(ds_a: Dataset, ds_b: Dataset, names: list[str] | None = None, reps: int = 200, log=print) -> list[dict]:
    names = names or list(FEATURES)
    rows = []
    for name in names:
        family, fn = FEATURES[name]
        t0 = time.perf_counter()
        fa = _bin([fn(ds_a, P) for P in ds_a.points])
        fb_ = _bin([fn(ds_b, P) for P in ds_b.points])
        ft = time.perf_counter() - t0
        for j in (2, 3):
            mi, mu, z = permutation_z(fa, ds_a.labels[j], reps)
            mib, _, zb = permutation_z(fb_, ds_b.labels[j], reps, seed=1)
            adv = table_advantage(fa, ds_a.labels[j], fb_, ds_b.labels[j])
            r = {"feature": name, "family": family, "label": f"D{j}", "mi_bits": mi, "null_mean": mu, "z": z,
                 "mi_bits_heldout": mib, "z_heldout": zb,
                 "heldout_advantage": adv, "feature_time": ft, "n": len(fa)}
            rows.append(r)
            log(f"{family:12s} {name:34s} D{j}: I={mi:.2e} z={z:6.2f} | held-out z={zb:6.2f} adv={adv:+.4f}")
    return rows


def load(modules: list[str]):
    for m in modules:
        importlib.import_module(m)


def main(argv):
    # Run against the importable module, not __main__, so features registered by other
    # modules land in the same FEATURES dict.
    from pdpsat import informative as I

    if argv[1] == "run":
        mods = argv[2:] or ["pdpsat.informative_features"]
        I.load(mods)
        names = [n for n in I.FEATURES if any(I.FEATURES[n][1].__module__ == m for m in mods)]
        t0 = time.perf_counter()
        A, B = I.build(*I.CURVES[0]), I.build(*I.CURVES[1])
        print(f"datasets built in {time.perf_counter() - t0:.1f}s; densities "
              + ", ".join(f"D{j}={sum(A.labels[j]) / len(A.points):.3f}" for j in (1, 2, 3)), flush=True)
        rows = I.evaluate(A, B, names)
        import os

        with open(os.environ.get("INFO_OUT", "results/informative.jsonl"), "a") as f:
            for r in rows:
                f.write(json.dumps(r) + "\n")
        print("RUN-DONE", flush=True)
    elif argv[1] == "report":
        import os

        print(I.report([json.loads(l) for l in open(os.environ.get("INFO_OUT", "results/informative.jsonl"))]))


def report(rows: list[dict]) -> str:
    tested = len(rows)
    zcrit = _bonferroni_z(0.01 / max(tested, 1))
    lines = [f"{tested} (feature, label) tests; Bonferroni threshold at family-wise 1%: z > {zcrit:.2f}. "
             "Control features (one enumeration step) are excluded from findings.", "",
             "| family | feature | label | MI (bits) | z | held-out z | held-out advantage | verdict |",
             "|---|---|---|---|---|---|---|---|"]
    for r in sorted(rows, key=lambda r: -r["z"]):
        sa, sb = r["z"] > zcrit, r.get("z_heldout", 0) > zcrit
        verdict = ("control" if r["family"] == "control" else
                   "FOUND" if sa and sb else "significant on one curve only" if sa or sb else "none")
        lines.append(f"| {r['family']} | {r['feature']} | {r['label']} | {r['mi_bits']:.2e} | {r['z']:.2f} | "
                     f"{r.get('z_heldout', float('nan')):.2f} | {r['heldout_advantage']:+.4f} | {verdict} |")
    return "\n".join(lines)


def _bonferroni_z(alpha: float) -> float:
    lo, hi = 0.0, 10.0
    for _ in range(60):  # one-sided normal tail
        mid = (lo + hi) / 2
        if 0.5 * math.erfc(mid / math.sqrt(2)) > alpha:
            lo = mid
        else:
            hi = mid
    return hi


if __name__ == "__main__":
    main(sys.argv)
