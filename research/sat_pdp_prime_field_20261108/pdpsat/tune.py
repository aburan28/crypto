"""Parameter choice for the shared-table attack, without tuning on the evaluation curve.

A cost model (in curve additions) ranks every (ell, m, k) with k >= 1 and m - k >= 1:
    table      C(F, k) 2^(k-1)                       (first sign +, negations free)
    lambda     C(F, m) 2^(m-1) / N                   expected decompositions per target
    attempts   0.8 F / (1 - exp(-lambda))            relations needed with early stop
    per miss   C(F, a) 2^a additions, a = m - k      (one addition per prefix)
with F about 2^(ell - 1) (half the abscissas lie on the curve). Cells whose table would
exceed a memory cap are skipped. The best few by the model are then run on a separate
tuning curve (label "pdpsat/tune"), and the winner there is the parameter set used on
the standard curve, so the reported gap is not a best-of-sweep on the same instance.
"""

from __future__ import annotations

import math

from .rhogap import attack

TUNE_LABELS = ("pdpsat/tune", "pdpsat/tune2")  # two tuning curves; candidates scored by total additions


def model(bits: int, ell: int, m: int, k: int, F: int | None = None, N: int | None = None) -> float:
    F = F if F is not None else 2 ** (ell - 1)
    N = N if N is not None else 2 ** bits
    a = m - k
    table = math.comb(F, k) * 2 ** (k - 1)
    lam = math.comb(F, m) * 2 ** (m - 1) / N
    if lam < 0.02:
        return math.inf  # targets almost never decompose: the attack would stall
    hit = -math.expm1(-lam)
    attempts = 0.8 * F / max(hit, 1e-12)
    per_miss = math.comb(F, a) * 2 ** a
    return table + attempts * per_miss * (1 - hit / 2)


def candidates(bits: int, table_cap: float = 3e6, top: int = 4):
    cells = []
    for m in range(2, 7):
        for k in range(1, m):
            for ell in range(3, bits):
                F = 2 ** (ell - 1)
                if F < m or math.comb(F, k) * 2 ** (k - 1) > table_cap:
                    continue
                c = model(bits, ell, m, k)
                if not math.isinf(c):
                    cells.append((c, ell, m, k))
    cells.sort()
    return [c[1:] for c in cells[:top]]


def tune(name: str, bits: int, top: int = 4, log=print) -> tuple[int, int, int]:
    """Rank by the model with the tuning curve's real factor-base sizes, run the best `top`."""
    from .ecc import factor_base
    from .rhogap import curve

    E, N, _, _ = curve(bits, TUNE_LABELS[0])
    sizes = {ell: len(factor_base(E, ell)) for ell in range(3, min(bits, 12))}
    ranked = sorted((model(bits, ell, m, k, sizes[ell], N), ell, m, k)
                    for ell, m, k in candidates(bits, top=40) if ell in sizes and sizes[ell] >= m)
    best = None
    for cost, ell, m, k in ranked[:top]:
        if math.isinf(cost):
            continue
        try:
            runs = [attack(name, bits, ell, m, k, label=lab) for lab in TUNE_LABELS]
        except RuntimeError as e:
            log(f"  tune {name} {bits}b ell={ell} m={m} k={k}: {e}")
            continue
        r = {"adds": sum(x["adds"] for x in runs)}
        log(f"  tune {name} {bits}b ell={ell} m={m} k={k}: {r['adds']:,} adds")
        if best is None or r["adds"] < best[0]:
            best = (r["adds"], ell, m, k)
    return best[1:]
