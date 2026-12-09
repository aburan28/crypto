"""Reconstruct archived intervals and a paired finite-range slope difference."""

import csv
import hashlib
import json
import math
import random
from pathlib import Path


SIZES = (383, 661, 1009, 1511)
BASE_PHASES = ("relations", "linear_algebra", "factor_base", "descent")
PHASES = (*BASE_PHASES, "front", "total")
OTHER = ("model", "verification", "unattributed", "walk", "transport")


def load_table(path):
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    keyed = {}
    for row in rows:
        assert (row["exit"], row["ready"]) == ("0", "1")
        key = (int(row["p"]), int(row["index"]))
        assert key not in keyed
        keyed[key] = row
    assert set(keyed) == {(p, i) for p in SIZES for i in range(24)}
    return keyed


def observed_row(current, previous):
    for k in ("l", "public_sha256"):
        assert current[k] == previous[k]
    v = [int(current[phase]) for phase in BASE_PHASES]
    total = sum(v) + sum(int(current[phase]) for phase in OTHER)
    return (int(current["l"]), *v, total-v[3], total, int(previous["linear_algebra"]))


def calculate(groups, resampler=None):
    log_means = []
    for group in groups:
        sample = group if resampler is None else [group[resampler.randrange(len(group))] for _ in group]
        log_means.append([math.log(sum(col)/len(sample)) for col in zip(*sample)])
    x, *ys = zip(*log_means)
    xbar = sum(x)/len(x)
    denom = sum((v-xbar)**2 for v in x)

    def slope(values):
        ybar = sum(values)/len(values)
        return sum((v-xbar)*(w-ybar) for v, w in zip(x, values))/denom

    # The registered width charge simplifies to 12b²+3b for b=bits(p).
    def price(p):
        b = p.bit_length()
        return 12*b*b + 3*b

    width_penalty = slope([math.log(price(p)/1230) for p in SIZES])
    fits = {}
    for name, y in zip(PHASES, ys):
        raw = slope(y)
        fits[name] = raw
        fits[name+"~norm"] = raw-width_penalty
        fits[name+"@top"] = (y[-1]-y[-2])/(x[-1]-x[-2])
    # Both arms see the same abscissae and width at each size. Width
    # normalization thus cancels for the within-bootstrap slope difference.
    fits["paired_LA_difference"] = slope([a-b for a, b in zip(ys[1], ys[-1])])
    return fits


def audit(ladder):
    base = ladder/"runs/results.tsv"
    directory = ladder/"amendment-combined/runs"
    current = directory/"results.tsv"
    reference = directory/"analysis_a1.json"
    reference_raw = directory/"analysis.json"
    a, b = load_table(current), load_table(base)
    assert len({r["public_sha256"] for r in a.values()}) == len(a)
    groups = [[observed_row(a[p, i], b[p, i]) for i in range(24)] for p in SIZES]
    point = calculate(groups)
    seed, n = 20261208, 20000
    rng = random.Random(seed)
    boot = {k: [] for k in point}
    for _ in range(n):
        for k, value in calculate(groups, rng).items():
            boot[k].append(value)
    out = {}
    for k, samples in boot.items():
        samples.sort()
        out[k] = dict(point=point[k], ci95=[samples[n//40], samples[39*n//40-1]])
    comparisons = {}
    for path in (reference_raw, reference):
        recorded = json.loads(path.read_text())["exponents_in_l"]
        worst = 0
        for k, stored in recorded.items():
            for expected, measured in zip((stored["point"], *stored["ci95"]),
                                          (out[k]["point"], *out[k]["ci95"])):
                worst = max(worst, abs(expected-measured))
        assert worst < 1e-12
        comparisons[path.name] = {"triples_verified": len(recorded), "largest_absolute_error": worst}
    return dict(paired_targets=len(a), resamples=n, seed=seed, comparisons=comparisons,
                hashes={str(p.relative_to(ladder)): hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in (base, current, reference_raw, reference)}, fits=out)


if __name__ == "__main__":
    print(json.dumps(audit(Path(__file__).resolve().parents[1]), indent=2, sort_keys=True))
