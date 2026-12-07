#!/usr/bin/env python3
"""Strict reducer for the non-AWS, L0-only restricted-GHS low split."""

import hashlib
import json
import math
import pathlib
import sys

Q_VALUES = [4051, 8191, 16363, 32719, 65479, 131071, 262111, 524287, 1048507]
SEEDS = [1, 2, 3]
LOW_Q = set(Q_VALUES[:7])
ARMS = ["B0", "S", "L0", "L1", "L", "D", "DL1", "DL"]
WEIGHTS = [("w0", "meq_w0"), ("w01", "meq_w01"), ("w1", "meq_w1")]
BOOTSTRAPS = 10_000


class SplitMix64:
    def __init__(self, state):
        self.state = state & ((1 << 64) - 1)

    def next(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) & ((1 << 64) - 1)
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & ((1 << 64) - 1)
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & ((1 << 64) - 1)
        return z ^ (z >> 31)

    def below(self, n):
        return self.next() % n


def fail(message):
    raise SystemExit(f"analyze_local.py: refused: {message}")


def load_jsonl(path):
    raw = path.read_bytes()
    rows = [json.loads(line) for line in raw.splitlines() if line.strip()]
    return rows, hashlib.sha256(raw).hexdigest()


def mean(values):
    if not values:
        fail("mean of empty collection")
    return math.fsum(values) / len(values)


def percentile(values, p):
    ordered = sorted(values)
    return ordered[round((len(ordered) - 1) * p)]


def exact_census(primary, ic, diagnostics):
    expected_primary = 7 * 3 * 5 + 2 * 3 * 3
    expected_ic = 9 * 3 * 8
    if len(primary) != expected_primary:
        fail(f"primary census is {len(primary)}, expected {expected_primary}")
    if len(ic) != expected_ic:
        fail(f"IC census is {len(ic)}, expected {expected_ic}")
    if len(diagnostics) != 3 * 3 * 3:
        fail(f"diagnostic census is {len(diagnostics)}, expected 27")
    for q in Q_VALUES:
        for seed in SEEDS:
            runs = [r for r in primary if r["q"] == q and r["seed"] == seed]
            expected_indices = [0, 1, 2, 3, 4] if q in LOW_Q else [0, 1, 2]
            if sorted(r["i"] for r in runs) != expected_indices:
                fail(f"primary indices incomplete at q={q}, seed={seed}")
            if not all(r["ok"] and r["arm"] == "strong-b8-mul5-walker-table" for r in runs):
                fail(f"primary correctness/arm failure at q={q}, seed={seed}")
            units = [r for r in ic if r["q"] == q and r["seed"] == seed]
            if sorted(r["arm"] for r in units) != sorted(ARMS) or not all(r["success"] for r in units):
                fail(f"IC coverage/correctness failure at q={q}, seed={seed}")
    for q in [4051, 65479, 262111]:
        for seed in SEEDS:
            rows = [r for r in diagnostics if r["q"] == q and r["seed"] == seed]
            expected = ["old-neg", "strong-b4-mul5-walker-table", "strong-b16-mul5-walker-table"]
            if sorted(r["arm"] for r in rows) != sorted(expected) or not all(r["ok"] for r in rows):
                fail(f"diagnostic coverage/correctness failure at q={q}, seed={seed}")


def main():
    if len(sys.argv) != 4:
        fail("usage: analyze_local.py PRIMARY.jsonl IC.jsonl DIAGNOSTICS.jsonl")
    paths = [pathlib.Path(arg) for arg in sys.argv[1:]]
    (primary, primary_sha), (ic, ic_sha), (diagnostics, diagnostics_sha) = [load_jsonl(p) for p in paths]
    exact_census(primary, ic, diagnostics)

    sizes = []
    every_upper_below_one = True
    every_step_gate = True
    for q in Q_VALUES:
        primary_q = [r for r in primary if r["q"] == q]
        rho_seed = {
            seed: {field: mean([r[field] for r in primary_q if r["seed"] == seed])
                   for _, field in WEIGHTS}
            for seed in SEEDS
        }
        steps_by_seed = {
            seed: mean([r["steps_over_sqrt_ell"] for r in primary_q if r["seed"] == seed])
            for seed in SEEDS
        }
        mean_steps = mean(list(steps_by_seed.values()))
        step_gate = 0.75 <= mean_steps <= 1.15
        every_step_gate = every_step_gate and step_gate

        weight_rows = []
        for weight_index, (weight, field) in enumerate(WEIGHTS):
            arm_means = []
            for arm in ARMS:
                values = [r[field] for r in ic if r["q"] == q and r["arm"] == arm]
                if len(values) != 3:
                    fail(f"IC seed census changed at q={q}, arm={arm}")
                arm_means.append((mean(values), arm))
            _, selected = min(arm_means, key=lambda item: (item[0], item[1]))
            ic_seed = {seed: next(r[field] for r in ic
                                  if r["q"] == q and r["seed"] == seed and r["arm"] == selected)
                       for seed in SEEDS}
            point = mean(list(ic_seed.values())) / mean([rho_seed[s][field] for s in SEEDS])
            rng = SplitMix64(0x4748534C4F43414C ^ q ^ (weight_index << 48))
            samples = []
            for _ in range(BOOTSTRAPS):
                drawn = [SEEDS[rng.below(3)] for _ in SEEDS]
                samples.append(mean([ic_seed[s] for s in drawn]) /
                               mean([rho_seed[s][field] for s in drawn]))
            ci = [percentile(samples, 0.025), percentile(samples, 0.975)]
            if not ci[0] <= point <= ci[1]:
                fail(f"point lies outside bootstrap interval at q={q}, weight={weight}")
            every_upper_below_one = every_upper_below_one and ci[1] < 1.0
            weight_rows.append({
                "weight": weight,
                "selected_ic_arm": selected,
                "ic_over_rho": point,
                "ci95": ci,
            })
        sizes.append({
            "q": q,
            "seed_clusters": 3,
            "rho_repetitions_per_seed": 5 if q in LOW_Q else 3,
            "rho_mean_steps_over_sqrt_ell": mean_steps,
            "rho_step_interval_pass": step_gate,
            "rho_mean_wall_s_descriptive_only": mean([r["wall_s"] for r in primary_q]),
            "weights": weight_rows,
        })

    diagnostic_rows = []
    for q in [4051, 65479, 262111]:
        reference = [r for r in primary if r["q"] == q and r["i"] == 0]
        reference_mean = mean([r["meq_w0"] for r in reference])
        arms = []
        for arm in ["old-neg", "strong-b4-mul5-walker-table", "strong-b16-mul5-walker-table"]:
            rows = [r for r in diagnostics if r["q"] == q and r["arm"] == arm]
            arm_mean = mean([r["meq_w0"] for r in rows])
            arms.append({
                "arm": arm,
                "mean_meq_w0": arm_mean,
                "ratio_to_strong_b8_primary_i0": arm_mean / reference_mean,
                "mean_steps_over_sqrt_ell": mean([r["steps_over_sqrt_ell"] for r in rows]),
                "mean_wall_s_descriptive_only": mean([r["wall_s"] for r in rows]),
            })
        diagnostic_rows.append({"q": q, "strong_b8_primary_i0_mean_meq_w0": reference_mean, "arms": arms})

    result = {
        "schema": "ghs.local-bypass.result/v1",
        "scope": "restricted GHS-weak E_0/F_(q^3) low and mid splits only",
        "evidence_level": "L0-diagnostic-only",
        "leaderboard_eligible": False,
        "can_replace_required_L2": False,
        "wall_time_claim_allowed": False,
        "inputs": {
            str(paths[0]): primary_sha,
            str(paths[1]): ic_sha,
            str(paths[2]): diagnostics_sha,
        },
        "census": {
            "q_values": Q_VALUES,
            "primary_walks": len(primary),
            "historical_ic_units": len(ic),
            "diagnostic_walks": len(diagnostics),
            "bootstrap_clusters": "instance_seed",
            "bootstrap_resamples": BOOTSTRAPS,
            "bootstrap_prng": "splitmix64-v1",
            "primary_estimator": "ratio_of_seed_cluster_means",
        },
        "sizes": sizes,
        "diagnostics": diagnostic_rows,
        "local_disposition": (
            "low_and_mid_splits_support_restricted_family_IC_exception"
            if every_upper_below_one and every_step_gate
            else "low_and_mid_splits_unresolved_by_admission_gate"
        ),
        "frontier_disposition": "unchanged_missing_high_top_and_L2",
        "limitations": [
            "Only q=4051 through q=1048507 were run in this local continuation.",
            "Only three independent instance-seed clusters are available per q.",
            "Local wall observations are descriptive and not admissible performance evidence.",
            "The result is specific to the restricted GHS-weak family and does not transfer to generic or standardized curves.",
        ],
    }
    json.dump(result, sys.stdout, indent=2, sort_keys=True)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
