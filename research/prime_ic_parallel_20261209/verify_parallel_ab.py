#!/usr/bin/env python3
"""Independent replay of the iteration-2 paired A/B (no shared code with the
runner): pure-Python coordinate replay of every recovered scalar, cross-arm
d invariance, rho determinism across arms, and recomputation of every
summary median / paired ratio from the raw rows."""
import gzip
import hashlib
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURE_FIELDS = ("p", "n", "a", "b", "gx", "gy", "qx", "qy")
# SHA-256 of the 40 ordered public fixture records from iteration 1.
FIXTURE_DIGEST = "de2b684a7d143051620944ad5102cef9ee647b9d76d970f2049eb4e3e2fe1529"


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


def verify(rows, summary):
    # The protocol pairs the same seed across four arms and runs five references in each.
    cases = [(inst, seed) for inst, start in (("A", 730001), ("B", 731001))
             for seed in range(start, start + 20)]
    arms = {"inc": (1, 1, True), "pw1": (1, 1, False),
            "pw4": (4, 1, False), "sh4pw4": (4, 4, False)}
    expected = {(inst, seed, arm) for inst, seed in cases for arm in arms}
    candidates = {}
    references = {key: {} for key in expected}
    for row in rows:
        key = (row["instance"], row["seed"], row.get("arm_label"))
        if key not in expected or row.get("arm_failure") or row.get("verified") is not True:
            raise ValueError(f"Unexpected or unsuccessful observation: {key}")
        if row["arm"] == "icpar" and key not in candidates:
            candidates[key] = row
        elif row["arm"] == "rho" and row["rep"] not in references[key]:
            references[key][row["rep"]] = row
        else:
            raise ValueError(f"Duplicate or unknown observation: {key}")
    if candidates.keys() != expected:
        raise ValueError(f"Missing candidate observations: {sorted(expected - candidates.keys())}")

    targets = []
    metrics = defaultdict(list)
    for inst, seed in cases:
        baseline = candidates[inst, seed, "inc"]
        fixture = [baseline[k] for k in FIXTURE_FIELDS]
        targets.append([inst, seed, *fixture])
        p, n, a, b, gx, gy, qx, qy = fixture
        if (p, n, a, b, gx, gy) != (2147483647, 2147487637, 2147483644, 21, 1, 327109005):
            raise ValueError(f"Unexpected curve or generator: {(inst, seed)}")
        first_trace = None
        for arm, configuration in arms.items():
            key = (inst, seed, arm)
            row = candidates[key]
            d = row["d"]
            if [row[k] for k in FIXTURE_FIELDS] != fixture or row["fixture_match"] is not True:
                raise ValueError(f"Public target mismatch: {key}")
            if type(d) is not int or not 0 < d < n or d != baseline["d"]:
                raise ValueError(f"Scalar mismatch: {key}")
            if mul(d, (gx, gy), p, a) != (qx, qy):
                raise ValueError(f"Coordinate replay failed: {key}")
            if (row["workers"], row["build"], row["inc"]) != configuration:
                raise ValueError(f"Configuration mismatch: {key}")
            if row["rank"] != row["need"] or row["need"] != (25 if inst == "A" else 49):
                raise ValueError(f"Rank mismatch: {key}")
            reps = references[key]
            if reps.keys() != set(range(5)):
                raise ValueError(f"Incomplete reference repeats: {key}")
            trace = [(reps[i]["d"], reps[i]["iterations"]) for i in range(5)]
            if any(type(scalar) is not int or scalar != d or type(steps) is not int or steps <= 0
                   for scalar, steps in trace):
                raise ValueError(f"Unverified reference result: {key}")
            if first_trace is not None and trace != first_trace:
                raise ValueError(f"Reference iterations differ across arms: {key}")
            first_trace = trace
            times = [r["online_ms"] for r in reps.values()]
            cold, online = row["cold_ms"], row["online_ms"]
            if not all(math.isfinite(x) and x > 0 for x in [*times, cold, online]):
                raise ValueError(f"Invalid measured time: {key}")
            ref = statistics.median(times)
            metrics[inst, arm].append((cold, online, cold / ref, online / ref,
                                       row["relation_trials"], row["hits"]))

    encoded = json.dumps(targets, separators=(",", ":")).encode()
    if hashlib.sha256(encoded).hexdigest() != FIXTURE_DIGEST:
        raise ValueError("Public targets differ from the iteration-1 fixtures")
    if summary["invariance_failures"] or set(summary["instances"]) != {"A", "B"}:
        raise ValueError("Invalid summary population or reported invariance failures")
    for inst, observed in summary["instances"].items():
        if observed.keys() != arms.keys():
            raise ValueError(f"Incomplete summary arms: {inst}")
        for arm, stored in observed.items():
            values = metrics[inst, arm]
            cold, online, cold_ratios, online_ratios, trials, hits = zip(*values)
            calculated = {
                "targets_ok": len(values),
                "median_cold_ms": statistics.median(cold),
                "median_online_ms": statistics.median(online),
                "median_ratio_cold_over_rho": statistics.median(cold_ratios),
                "median_ratio_online_over_rho": statistics.median(online_ratios),
                "count_cold_below_1": sum(x < 1 for x in cold_ratios),
                "count_online_below_1": sum(x < 1 for x in online_ratios),
                "median_trials": statistics.median(trials),
                "median_hits": statistics.median(hits),
            }
            for name, value in calculated.items():
                if not math.isclose(stored[name], value, rel_tol=0, abs_tol=1e-9):
                    raise ValueError(f"Summary mismatch: {inst}, {arm}, {name}")
    print(f"Verified {len(targets)} frozen targets, {len(candidates)} candidate outputs, "
          f"{sum(map(len, references.values()))} reference outputs and all eight summaries.")


def main():
    path = HERE / "raw_parallel_ab.json.gz"
    if path.exists():
        with gzip.open(path, "rt") as handle:
            rows = json.load(handle)
    else:
        rows = json.loads((HERE / "raw_parallel_ab.json").read_text())
    verify(rows, json.loads((HERE / "summary_parallel_ab.json").read_text()))


if __name__ == "__main__":
    try:
        main()
    except (KeyError, TypeError, ValueError) as exc:
        sys.exit(f"Replay failed: {exc}")
