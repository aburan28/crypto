#!/usr/bin/env python3
"""Check paired receipts and independently replay the rho scalars."""

import argparse
import csv
import json
import math
from pathlib import Path
from statistics import linear_regression, mean, median

from replay_paired import load_manifest, verify_retune

P = 2_147_483_647
A = 847_514_846
B = 2_087_444_724
N = 2_147_446_831
G = (625_037_715, 2_100_627_251)


def add(left, right):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u and (y + v) % P == 0:
        return None
    numerator, denominator = ((3 * x * x + A, 2 * y) if x == u else (v - y, u - x))
    slope = numerator * pow(denominator, -1, P) % P
    out_x = (slope * slope - x - u) % P
    return out_x, (slope * (x - out_x) - y) % P


def multiply(k):
    point = G
    result = None
    while k:
        if k & 1:
            result = add(result, point)
        point = add(point, point)
        k >>= 1
    return result


def csv_rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def read_rho(path, target, seed):
    rows = [json.loads(line) for line in path.read_text().splitlines()]
    assert sorted(row["policy"] for row in rows) == [5, 6]
    for row in rows:
        result = row["result"]
        scalar = result["recovered"]
        assert row["seed"] == seed and tuple(row["target"]) == target
        assert row["replay"] and result["verified"] and 0 < scalar < N
        assert multiply(scalar) == target
        ops = result["group_ops"]
        assert ops["adds"] + ops["doubles"] == result["gae"]
    return {row["policy"]: row["result"] for row in rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    raw = parser.parse_args().raw
    manifest = load_manifest()
    targets = verify_retune(raw / "retune.csv")
    assert multiply(N) is None
    assert all((int(y)**2 - int(x)**3 - A * int(x) - B) % P == 0 for x, y in targets.values())

    query = csv_rows(raw / "query.csv")
    size, wall, denominators = [], [[], []], [[], []]
    print("B, signed probes, empty queries, median paired scan/shared wall")
    for b in manifest["query_ladder"]:
        group = [row for row in query if int(row["B"]) == b]
        count = len(manifest["streams"]["query"])
        assert len(group) == 2 * count + 1
        indexed = {(row["kind"], int(row["replicate"])): row for row in group}
        baseline = [indexed["scan", i] for i in range(count)]
        candidate = [indexed["shared", i] for i in range(count)]
        fields = ("rows", "probes", "lookups", "checks", "setup_adds")
        assert all(all(a[k] == c[k] for k in fields) for a, c in zip(baseline, candidate))
        repeated = indexed["scan_repeat", 0]
        assert all(repeated[k] == baseline[0][k] for k in (*fields, "denominators"))
        probes = int(baseline[0]["probes"])
        assert probes == 2 * b * (b - 1)
        size.append(math.log(probes))
        for arm, rows in enumerate((baseline, candidate)):
            wall[arm].append(math.log(median(int(row["elapsed_ns"]) for row in rows)))
            denominators[arm].append(math.log(median(int(row["denominators"]) for row in rows)))
        ratios = [int(a["elapsed_ns"]) / int(c["elapsed_ns"]) for a, c in zip(baseline, candidate)]
        print(b, probes, sum(row["rows"] == "0" for row in baseline), round(median(ratios), 4))
    print("denominator slopes", [linear_regression(size, y).slope for y in denominators])
    print("wall slopes", [linear_regression(size, y).slope for y in wall])

    rows = [row for row in csv_rows(raw / "retune.csv") if row["repeat"] == "false"]
    assert all(row["verified"] == "true" and row["status"] == "OK" for row in rows)

    def additions(row):
        return sum(int(row[k]) for k in ("setup_adds", "residual_adds", "probes", "verify_adds"))

    baseline = {int(row["replicate"]): additions(row) for row in rows if row["B"] == "677"}
    print("B, mean additions, median paired baseline/arm additions, median cold wall ms, median ring multiplications")
    for b in manifest["base_ladder"]:
        group = [row for row in rows if int(row["B"]) == b]
        print(b, mean(map(additions, group)), median(baseline[int(row["replicate"])] / additions(row) for row in group),
              median(int(row["elapsed_ns"]) for row in group) / 1e6,
              median(int(row["ring_muls"]) for row in group))

    results = []
    for i, seed in enumerate(manifest["streams"]["rho"]):
        target = tuple(map(int, targets[i]))
        results.append(read_rho(raw / f"rho-{i:02}.jsonl", target, seed))
    repeated = read_rho(raw / "rho-00-repeat.jsonl", tuple(map(int, targets[0])), manifest["streams"]["rho"][0])
    for policy in (5, 6):
        first = results[0][policy]
        assert all(first[k] == repeated[policy][k] for k in first.keys() - {"wall_ns"})
        gae = [r[policy]["gae"] for r in results]
        print("rho", policy, "median/min/max group adds", median(gae), min(gae), max(gae),
              "median matched X34 B677/rho", median(baseline[i] / g for i, g in enumerate(gae)))
        for b in manifest["base_ladder"]:
            group = [row for row in rows if int(row["B"]) == b]
            for price in (0, 0.1, 1):
                costs = [additions(row) + price * (int(row["ring_muls"]) + int(row["ring_invs"])) for row in group]
                print("paired price", policy, b, price, median(
                    cost / gae[int(row["replicate"])] for cost, row in zip(costs, group)))


if __name__ == "__main__":
    main()
