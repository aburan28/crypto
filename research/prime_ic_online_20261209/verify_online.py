#!/usr/bin/env python3
"""Independent replay of research/prime_ic_online_20261209 (no shared code
with the runner): recomputes [d]G = Q from coordinates alone with a pure
Python curve implementation, recomputes every paired online ratio and every
summary median from the raw rows, and compares against summary.json.
"""
import json
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def inv(a, m):
    return pow(a, m - 2, m)


def add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    if P[0] == Q[0] and (P[1] + Q[1]) % p == 0:
        return None
    if P == Q:
        l = (3 * P[0] * P[0] + a) % p * inv(2 * P[1], p) % p
    else:
        l = (Q[1] - P[1]) * inv(Q[0] - P[0], p) % p
    x = (l * l - P[0] - Q[0]) % p
    return (x, (l * (P[0] - x) - P[1]) % p)


def mul(k, P, p, a):
    R = None
    while k:
        if k & 1:
            R = add(R, P, p, a)
        P = add(P, P, p, a)
        k >>= 1
    return R


def main():
    summary = json.loads((HERE / "summary.json").read_text())
    fails = []
    checked = 0
    for inst in ("A", "B", "C"):
        rows = [json.loads(ln) for ln in
                (HERE / f"raw_online_{inst}.jsonl").read_text().splitlines() if ln.strip()]
        ic = [x for x in rows if x.get("arm") == "ic"]
        p = ic[0]["p"] if ic else None
        g = (ic[0]["gx"], ic[0]["gy"]) if ic else None
        for x in ic:
            q = (x["qx"], x["qy"])
            d = int(x["d"]) if x["d"] != "null" else None
            if d is None:
                fails.append((inst, x["seed"], "no scalar"))
                continue
            ok = mul(d, g, p, x["a"]) == q
            checked += 1
            if not ok:
                fails.append((inst, x["seed"], "coordinate replay mismatch"))
        ratios = []
        for seed in sorted({x["seed"] for x in ic}):
            irow = next(x for x in ic if x["seed"] == seed)
            rrows = [x for x in rows if x.get("arm") == "rho" and x.get("seed") == seed
                     and x.get("verified")]
            if not rrows:
                continue
            ratios.append(irow["online_ms"] / statistics.median([x["online_ms"] for x in rrows]))
        got = summary["instances"][inst]["median_online_ratio"]
        mine = statistics.median(ratios) if ratios else None
        if got is None and mine is None:
            pass
        elif got is None or mine is None or abs(got - mine) > 1e-9:
            fails.append((inst, "median", f"summary {got} vs replay {mine}"))
    neg = json.loads((HERE / "raw_online_neg.jsonl").read_text().splitlines()[0])
    if neg["exit_code"] == 0:
        fails.append(("neg", 730099, "negative control succeeded (should fail)"))
    print(f"checked {checked} coordinate replays; failures: {fails if fails else 'none'}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
