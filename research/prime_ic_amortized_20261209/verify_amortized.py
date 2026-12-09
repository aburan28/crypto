#!/usr/bin/env python3
"""Independent replay of iteration 3 (no shared code with the runner):
pure-Python coordinate replay of every recovered scalar, shared-table content
identity across the k shared runs, and recomputation of every summary median
and paired ratio from the raw rows."""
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
    rows = json.loads((HERE / "raw_amortized.json").read_text())
    summary = json.loads((HERE / "summary_amortized.json").read_text())
    fails = []
    checked = 0
    for r in rows:
        if r.get("arm") not in ("shared", "pertarget") or r.get("arm_failure"):
            continue
        if not r.get("verified") or not r.get("fixture_match"):
            fails.append((r["instance"], r["seed"], r["arm"], "gate"))
            continue
        checked += 1
        if mul(int(r["d"]), (r["gx"], r["gy"]), r["p"], r["a"]) != (r["qx"], r["qy"]):
            fails.append((r["instance"], r["seed"], r["arm"], "replay"))
    for inst, s in summary["instances"].items():
        sh = [r for r in rows if r.get("instance") == inst and r.get("arm") == "shared"
              and not r.get("arm_failure")]
        if len({r["entries"] for r in sh}) != 1:
            fails.append((inst, "entries differ"))
        rho = [r for r in rows if r.get("instance") == inst and r.get("arm") == "rho"
               and r.get("verified")]
        by_seed = {}
        for r in rho:
            by_seed.setdefault(r["seed"], []).append(r["online_ms"])
        setup = statistics.median([r["fb_ms"] + r["graph_ms"] for r in sh])
        k = len(sh)
        amort = (setup + sum(r["online_ms"] for r in sh)) / k if k else None
        ratios = []
        for r in sh:
            rm = statistics.median(by_seed.get(r["seed"], [0]))
            if rm > 0 and amort is not None:
                ratios.append(amort / rm)
        got = s["median_ratio_amortized_over_rho"]
        mine = statistics.median(ratios) if ratios else None
        if (got is None) != (mine is None) or (got is not None and abs(got - mine) > 1e-9):
            fails.append((inst, "amortized ratio", got, mine))
        got = s["shared_setup_ms"]
        if got is None or abs(got - setup) > 1e-9:
            fails.append((inst, "shared setup", got, setup))
    print(f"checked {checked} coordinate replays; failures: {fails if fails else 'none'}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
