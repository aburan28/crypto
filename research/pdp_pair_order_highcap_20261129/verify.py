#!/usr/bin/env python3
"""Independent small-field group-law and signed-row replay of a frozen archive."""

import csv
import json
import sys
from collections import Counter
from pathlib import Path


def add(curve, pnt, qnt):
    p, a, _ = curve
    if pnt is None:
        return qnt
    if qnt is None:
        return pnt
    x1, y1 = pnt
    x2, y2 = qnt
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if pnt == qnt:
        slope = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return x3, (slope * (x1 - x3) - y1) % p


def mul(curve, point, scalar):
    result = None
    while scalar:
        if scalar & 1:
            result = add(curve, result, point)
        point = add(curve, point, point)
        scalar >>= 1
    return result


def base(curve):
    p, a, b = curve
    squares = {}
    for y in range(p):
        squares.setdefault(y * y % p, []).append(y)
    points, columns, coefficients = [], [], []
    for x in range(1, p):
        if pow(x, 8, p) != 1:
            continue
        ys = squares.get((x**3 + a * x + b) % p, [])
        if not ys:
            continue
        col = max(columns, default=-1) + 1
        for j, y in enumerate(sorted(ys)):
            points.append((x, y))
            columns.append(col)
            coefficients.append(1 if j == 0 else -1)
    return points, columns, coefficients, max(columns, default=-1) + 1


def support(curve, points):
    pair = [add(curve, pnt, qnt) for pnt in points for qnt in points]
    return {add(curve, pnt, qnt) for pnt in pair for qnt in pair}


def rank(rows, modulus, width):
    pivots = {}
    for original in rows:
        row = [x % modulus for x in original]
        for col in range(width):
            if row[col] == 0:
                continue
            if col in pivots:
                factor = row[col]
                row = [(x - factor * y) % modulus for x, y in zip(row, pivots[col])]
            else:
                inverse = pow(row[col], -1, modulus)
                pivots[col] = [x * inverse % modulus for x in row]
                break
    return len(pivots)


def run(root):
    fixtures = {769: ((769, 2, 5), 751), 12289: ((12289, 2, 28), 12373)}
    bases = {p: base(curve) for p, (curve, _) in fixtures.items()}
    supports = {p: support(curve, bases[p][0]) for p, (curve, _) in fixtures.items()}
    records = list(csv.DictReader((root / "flow.tsv").open(), delimiter="\t"))
    assert len(records) == 76 and all(int(row["exit_code"]) == 0 for row in records)
    first = json.loads((root / "cap64000000/cases/p769-t3-m4-pairlift-uuqq-rank-1.json").read_text())
    generator = tuple(first["target"])
    assert mul(fixtures[769][0], generator, 751) is None
    rows, uncensored_rows = [], []
    counts = Counter()
    for record in records:
        data = json.loads((root / f"cap{record['cap']}/cases/{record['case']}.json").read_text())
        p = data["p"]
        curve, modulus = fixtures[p]
        points, columns, coefficients, width = bases[p]
        assert data["base_points"] == len(points) and data["base_columns"] == width
        target = tuple(data["target"])
        if data["kind"] == "rank":
            assert target == mul(curve, generator, data["k"])
        elif data["kind"] == "cancel":
            assert target == mul(curve, points[0], 2)
        else:
            assert target == mul(curve, generator, 20261129 % (modulus - 1) + 1)
        truth = target in supports[p]
        assert data["truth"] is truth
        witness = data["witness"]
        assert (witness is not None) is truth and data["witness_ok"] is True
        if witness is not None:
            assert len(witness) == 4 and all(0 <= i < len(points) for i in witness)
            point = None
            row = [0] * width
            for i in witness:
                point = add(curve, point, points[i])
                row[columns[i]] = (row[columns[i]] + coefficients[i]) % modulus
            assert point == target
            if data["kind"] != "cancel":
                assert row == data["rank_coefficients"]
                if data["kind"] == "rank":
                    rows.append(row)
                    flags = data["stop_flags"]
                    if (data["solver"]["budget_exceeded"] == 0 and not flags["timed_out"]
                            and not flags["oversize"] and flags["pairs_above_bound"] == 0):
                        uncensored_rows.append(row)
        flags = data["stop_flags"]
        censored = (data["solver"]["budget_exceeded"] != 0 or flags["timed_out"]
                    or flags["oversize"] or flags["pairs_above_bound"] != 0)
        assert data["status"] == ("exact_with_solver_censoring" if censored else "exact")
        counts[(data["kind"], data["status"], truth)] += 1
    rank_report = json.loads((root / "rank.json").read_text())
    total_rank = rank(rows, 751, bases[769][3])
    f4_rank = rank(uncensored_rows, 751, bases[769][3])
    assert rank_report["hits"] == len(rows) == len(uncensored_rows) == 27
    assert rank_report["independent_rows"] == total_rank == 5
    assert rank_report["uncensored_f4_rank"] == f4_rank == 5
    return {"schema": "pdp-pair-order-highcap-independent-replay/v1",
            "records": len(records), "truth_positive": sum(v for (_, _, t), v in counts.items() if t),
            "rank_hits": len(rows), "rank_total": total_rank, "rank_uncensored_f4": f4_rank,
            "base_columns": bases[769][3], "status": "pass"}


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: verify.py ARCHIVE_DIRECTORY")
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True))
