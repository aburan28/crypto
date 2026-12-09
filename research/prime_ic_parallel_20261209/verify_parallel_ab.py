#!/usr/bin/env python3
"""Independent replay of the iteration-2 paired A/B (no shared code with the
runner): pure-Python coordinate replay of every recovered scalar, cross-arm
d invariance, rho determinism across arms, and recomputation of every
summary median / paired ratio from the raw rows."""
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
    raw = HERE / "raw_parallel_ab.json"
    gz = HERE / "raw_parallel_ab.json.gz"
    if gz.exists():
        import gzip
        rows = json.loads(gzip.decompress(gz.read_bytes()).decode())
    else:
        rows = json.loads(raw.read_text())
    summary = json.loads((HERE / "summary_parallel_ab.json").read_text())
    fails = []
    checked = 0
    ic = [r for r in rows if r.get("arm") == "icpar" and not r.get("arm_failure")]
    for r in ic:
        if not r.get("verified") or not r.get("fixture_match"):
            fails.append((r["instance"], r["seed"], r["arm_label"], "gate"))
            continue
        g = (r["gx"], r["gy"])
        q = (r["qx"], r["qy"])
        d = int(r["d"])
        checked += 1
        if mul(d, g, r["p"], r["a"]) != q:
            fails.append((r["instance"], r["seed"], r["arm_label"], "replay"))
    # cross-arm d invariance + rho determinism
    by = {}
    for r in rows:
        if r.get("arm") == "icpar" and not r.get("arm_failure"):
            by.setdefault((r["instance"], r["seed"]), {})[r["arm_label"]] = r["d"]
    for k, v in by.items():
        if len(set(v.values())) != 1:
            fails.append((k, "d invariance", v))
    rho_by = {}
    for r in rows:
        if r.get("arm") == "rho":
            rho_by.setdefault((r["instance"], r["seed"]), {}).setdefault(
                r["arm_label"], []).append((r["rep"], r["d"], r["iterations"]))
    for k, v in rho_by.items():
        if len({json.dumps(x) for x in v.values()}) != 1:
            fails.append((k, "rho nondeterminism"))
    # summary recomputation
    for inst, inst_sum in summary["instances"].items():
        for arm, s in inst_sum.items():
            arm_ic = [r for r in ic if r["instance"] == inst and r["arm_label"] == arm]
            arm_rho = [r for r in rows if r.get("arm") == "rho"
                       and r["instance"] == inst and r["arm_label"] == arm
                       and r.get("verified")]
            by_seed = {}
            for r in arm_rho:
                by_seed.setdefault(r["seed"], []).append(r["online_ms"])
            ro, rc, colds, onl = [], [], [], []
            for r in arm_ic:
                rm = statistics.median(by_seed.get(r["seed"], [0]))
                if rm <= 0:
                    continue
                ro.append(r["online_ms"] / rm)
                rc.append(r["cold_ms"] / rm)
                colds.append(r["cold_ms"])
                onl.append(r["online_ms"])
            if not ro:
                continue
            for key, mine in (("median_cold_ms", statistics.median(colds)),
                              ("median_online_ms", statistics.median(onl)),
                              ("median_ratio_cold_over_rho", statistics.median(rc)),
                              ("median_ratio_online_over_rho", statistics.median(ro))):
                got = s[key]
                if got is None or abs(got - mine) > 1e-9:
                    fails.append((inst, arm, key, f"summary {got} vs replay {mine}"))
    print(f"checked {checked} coordinate replays; failures: {fails if fails else 'none'}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
