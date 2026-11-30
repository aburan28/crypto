#!/usr/bin/env python3
"""Analyze the frozen Q3 m=5 raw panel. Public synthetic inputs only."""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

P = 100_000_007
CURVES = {
    "random": (58_331_705, 12_739_402),
    "minimal": (-500 % P, -35_622 % P),
}
MODULI = (32, 128, 512)
LABELS = ("x", "num", "den", "num_plus_den") + tuple(f"random{i}" for i in range(8))
HEIGHTS = (0.25, 0.30, 0.35, 0.40, 0.45)
DIAG_PRIMES = (3, 5, 7, 11, 13)
MASK64 = (1 << 64) - 1


def splitmix64(x: int) -> int:
    x = (x + 0x9E3779B97F4A7C15) & MASK64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK64
    return (x ^ (x >> 31)) & MASK64


def point_key(point):
    if point is None:
        return MASK64
    return (point[0] << 27) | point[1]


def neg(point):
    return None if point is None else (point[0], (-point[1]) % P)


def add(left, right, a):
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if x1 == x2:
        slope = (3 * x1 * x1 + a) * pow(2 * y1, -1, P) % P
    else:
        slope = (y2 - y1) * pow(x2 - x1, -1, P) % P
    x3 = (slope * slope - x1 - x2) % P
    return x3, (slope * (x1 - x3) - y1) % P


def factor_base(model: str, bound: int):
    a, b = CURVES[model]
    out = []
    for x in range(1, bound + 1):
        rhs = (x * x * x + a * x + b) % P
        if rhs == 0 or pow(rhs, (P - 1) // 2, P) != 1:
            continue
        y = pow(rhs, (P + 1) // 4, P)
        lo = min(y, P - y)
        out.extend(((x, lo), (x, P - lo)))
    return out


def norm_vec(vec):
    n, d = vec
    if d < 0 or (d == 0 and n < 0):
        return -n, -d
    return n, d


def shortest_vector(z: int):
    u = [P, 0]
    v = [z, 1]

    def n2(w):
        return w[0] * w[0] + w[1] * w[1]

    while True:
        if n2(u) < n2(v):
            u, v = v, u
        dot = u[0] * v[0] + u[1] * v[1]
        nv = n2(v)
        q = (2 * dot + nv) // (2 * nv) if dot >= 0 else -((2 * (-dot) + nv) // (2 * nv))
        if q == 0:
            break
        u = [u[0] - q * v[0], u[1] - q * v[1]]
    un, vn = norm_vec(u), norm_vec(v)
    return min((un, vn), key=lambda w: (w[0] * w[0] + w[1] * w[1], w))


def integer_labels(point, seeds):
    if point is None:
        base = (0, 0, 0, 0)
    else:
        n, d = shortest_vector(point[0])
        base = (point[0], n, d, n + d)
    key = point_key(point)
    return base + tuple(splitmix64(key ^ seed) for seed in seeds)


def height(point):
    if point is None:
        return 1.0
    n, d = shortest_vector(point[0])
    return math.log(n * n + d * d, P) / 2


def parse_raw(path: Path):
    residuals = {"random": {}, "minimal": {}}
    seeds = {}
    cells = {}
    heights = {}
    queries = {}
    hist = {}
    relations = defaultdict(list)
    with path.open() as handle:
        if handle.readline().rstrip("\n") != "Q3_M5_RAW_V1":
            raise ValueError("bad raw header")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            tag = fields[0]
            if tag == "RES":
                rid, rx, ry, mx, my = map(int, fields[1:])
                residuals["random"][rid] = (rx, ry)
                residuals["minimal"][rid] = (mx, my)
            elif tag == "SEED":
                seeds[int(fields[1])] = int(fields[2])
            elif tag == "CELL":
                model, bound = fields[1], int(fields[2])
                cells[(model, bound)] = {
                    "base_size": int(fields[3]),
                    "pairs": int(fields[4]),
                    "triples": int(fields[5]),
                    "triple_additions": int(fields[6]),
                    "triple_bytes": int(fields[7]),
                }
            elif tag == "HEIGHT":
                model, bound = fields[1], int(fields[2])
                heights[(model, bound)] = {"total": int(fields[3]), "below": list(map(int, fields[4:]))}
            elif tag == "QUERY":
                model, bound, rid = fields[1], int(fields[2]), int(fields[3])
                queries[(model, bound, rid)] = {
                    "pair_probes": int(fields[4]),
                    "candidate_matches": int(fields[5]),
                    "overlap_rejects": int(fields[6]),
                    "replay_rejects": int(fields[7]),
                    "relations": int(fields[8]),
                }
            elif tag == "HIST":
                model, bound, rid, label, modulus = fields[1], int(fields[2]), int(fields[3]), fields[4], int(fields[5])
                hist[(model, bound, rid, label, modulus)] = list(map(int, fields[6].split(",")))
            elif tag == "REL":
                model, bound, rid = fields[1], int(fields[2]), int(fields[3])
                relations[(model, bound, rid)].append(tuple(map(int, fields[4:])))
            else:
                raise ValueError(f"unknown raw tag {tag}")
    return residuals, tuple(seeds[i] for i in range(8)), cells, heights, queries, hist, relations


def relation_features(model, bound, rid, ids, points, residual, seeds):
    a = CURVES[model][0]
    bins = {(label, modulus): set() for label in LABELS for modulus in MODULI}
    min_height = 1.0
    for left, right in itertools.combinations(ids, 2):
        w = add(points[left], points[right], a)
        t = add(residual, neg(w), a)
        lw = integer_labels(w, seeds)
        lt = integer_labels(t, seeds)
        lr = integer_labels(residual, seeds)
        min_height = min(min_height, height(w))
        for li, label in enumerate(LABELS):
            for modulus in MODULI:
                bins[(label, modulus)].add((lw[li] + lt[li] - lr[li]) % modulus)
    return bins, min_height


def greedy_cover(feature_sets, modulus, target=0.999):
    if not feature_sets:
        return []
    required = math.ceil(target * len(feature_sets))
    uncovered = set(range(len(feature_sets)))
    selected = []
    while len(feature_sets) - len(uncovered) < required:
        best_bin, best_hits = None, set()
        for value in range(modulus):
            if value in selected:
                continue
            hits = {idx for idx in uncovered if value in feature_sets[idx]}
            if len(hits) > len(best_hits):
                best_bin, best_hits = value, hits
        if best_bin is None or not best_hits:
            break
        selected.append(best_bin)
        uncovered -= best_hits
    return selected


def recall(feature_sets, selected):
    if not feature_sets:
        return 1.0
    chosen = set(selected)
    return sum(bool(values & chosen) for values in feature_sets) / len(feature_sets)


def ols_slope(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx, my = statistics.mean(lx), statistics.mean(ly)
    return sum((x - mx) * (y - my) for x, y in zip(lx, ly)) / sum((x - mx) ** 2 for x in lx)


def elementary(values, modulus):
    e = [1] + [0] * 5
    for value in values:
        value %= modulus
        for k in range(5, 0, -1):
            e[k] = (e[k] + value * e[k - 1]) % modulus
    return e[1:]


def permutation(seed, values):
    out = list(values)
    state = seed
    for i in range(len(out) - 1, 0, -1):
        state = splitmix64(state)
        j = state % (i + 1)
        out[i], out[j] = out[j], out[i]
    return dict(zip(values, out))


def pearson(observed, expected):
    total = 0.0
    for obs, exp in zip(observed, expected):
        if exp > 0:
            total += (obs - exp) ** 2 / exp
    return total


def diagnostic_cell(model, bound, rel_by_rid):
    points = factor_base(model, bound)
    unique_x = sorted({p[0] for p in points})
    permutations = []
    for j in range(128):
        text = f"fp_ic_p25:q3_m5:permutation:v1:{model}:{bound}:{j}".encode()
        seed = int.from_bytes(hashlib.sha256(text).digest()[:8], "big")
        permutations.append(permutation(seed, unique_x))
    rows = {}
    injected_ok = True
    for rid, rels in rel_by_rid.items():
        actual_values = [[points[idx][0] for idx in ids] for ids in rels]
        for q in DIAG_PRIMES:
            actual_hist = [[0] * q for _ in range(5)]
            perm_hist = [[[0] * q for _ in range(5)] for _ in range(128)]
            for values in actual_values:
                ev = elementary(values, q)
                for k, value in enumerate(ev):
                    actual_hist[k][value] += 1
                for j, mapping in enumerate(permutations):
                    evp = elementary([mapping[x] for x in values], q)
                    for k, value in enumerate(evp):
                        perm_hist[j][k][value] += 1
            for k in range(5):
                expected = [sum(perm_hist[j][k][b] for j in range(128)) / 128 for b in range(q)]
                actual_t = pearson(actual_hist[k], expected)
                control_t = [pearson(perm_hist[j][k], expected) for j in range(128)]
                rows[(rid, k + 1, q)] = {
                    "relations": len(rels),
                    "actual": actual_t,
                    "max_permutation": max(control_t, default=0.0),
                    "exceeds_all": actual_t > max(control_t, default=0.0),
                }
        if len(rels) >= 100:
            selected = [values for values in actual_values if sum(values) % 3 == 0]
            if selected:
                actual = [0, 0, 0]
                controls = [[0, 0, 0] for _ in range(128)]
                for values in selected:
                    actual[sum(values) % 3] += 1
                    for j, mapping in enumerate(permutations):
                        controls[j][sum(mapping[x] for x in values) % 3] += 1
                expected = [sum(c[b] for c in controls) / 128 for b in range(3)]
                injected_ok &= pearson(actual, expected) > max(pearson(c, expected) for c in controls)
    return rows, injected_ok


def analyze(raw_path: Path):
    residuals, seeds, cells, heights, queries, hist, relations = parse_raw(raw_path)
    feature_cache = {}
    height_cache = {}
    for model in CURVES:
        for bound in (128, 192, 288, 432):
            points = factor_base(model, bound)
            if len(points) != cells[(model, bound)]["base_size"]:
                raise ValueError("factor-base size mismatch")
            for rid in range(16):
                rels = relations[(model, bound, rid)]
                if len(rels) != queries[(model, bound, rid)]["relations"]:
                    raise ValueError("relation count mismatch")
                per_label = {(label, modulus): [] for label in LABELS for modulus in MODULI}
                mins = []
                for ids in rels:
                    bins, hmin = relation_features(model, bound, rid, ids, points, residuals[model][rid], seeds)
                    for key, values in bins.items():
                        per_label[key].append(values)
                    mins.append(hmin)
                feature_cache[(model, bound, rid)] = per_label
                height_cache[(model, bound, rid)] = mins

    filter_rows = {}
    for model in CURVES:
        for bound in (128, 192, 288, 432):
            nbase = cells[(model, bound)]["base_size"]
            for label in LABELS:
                for modulus in MODULI:
                    discovery = []
                    for rid in range(8):
                        discovery.extend(feature_cache[(model, bound, rid)][(label, modulus)])
                    selected = greedy_cover(discovery, modulus)
                    conf_recalls, conf_keeps = [], []
                    for rid in range(8, 16):
                        values = feature_cache[(model, bound, rid)][(label, modulus)]
                        conf_recalls.append(recall(values, selected))
                        counts = hist[(model, bound, rid, label, modulus)]
                        conf_keeps.append(sum(counts[b] for b in selected) / sum(counts))
                    pooled = []
                    for rid in range(8, 16):
                        pooled.extend(feature_cache[(model, bound, rid)][(label, modulus)])
                    filter_rows[(model, bound, label, modulus)] = {
                        "base_size": nbase,
                        "discovery_relations": len(discovery),
                        "selected_bins": selected,
                        "selected_count": len(selected),
                        "pooled_confirmation_recall": recall(pooled, selected),
                        "confirmation_recalls": conf_recalls,
                        "median_keep_fraction": statistics.median(conf_keeps),
                        "confirmation_keep_fractions": conf_keeps,
                    }

    primary_candidates = []
    primary_evaluations = []
    for label in LABELS[:4]:
        for modulus in MODULI:
            all_required = True
            details = []
            for bound in (288, 432):
                row = filter_rows[("minimal", bound, label, modulus)]
                random_model = filter_rows[("random", bound, label, modulus)]
                hash_rows = [filter_rows[("minimal", bound, f"random{i}", modulus)] for i in range(8)]
                eligible_hash = [r for r in hash_rows if r["pooled_confirmation_recall"] >= row["pooled_confirmation_recall"]]
                best_hash_keep = min((r["median_keep_fraction"] for r in eligible_hash), default=1.0)
                per_residual_ok = all(
                    count < 100 or rec >= 0.99
                    for count, rec in zip(
                        (queries[("minimal", bound, rid)]["relations"] for rid in range(8, 16)),
                        row["confirmation_recalls"],
                    )
                )
                gates = {
                    "pooled_recall": row["pooled_confirmation_recall"] >= 0.999,
                    "per_residual_recall": per_residual_ok,
                    "inverse_base_keep": row["median_keep_fraction"] <= 4 / row["base_size"],
                    "random_model_ratio": row["median_keep_fraction"] <= 0.5 * random_model["median_keep_fraction"],
                    "random_hash_ratio": row["median_keep_fraction"] <= 0.5 * best_hash_keep,
                }
                all_required &= all(gates.values())
                details.append({"bound": bound, "gates": gates, "row": row,
                                "random_model_keep": random_model["median_keep_fraction"],
                                "best_random_hash_keep": best_hash_keep})
            primary_evaluations.append({"label": label, "modulus": modulus, "passes": all_required, "details": details})
            if all_required:
                primary_candidates.append({"label": label, "modulus": modulus})

    height_rows = {}
    height_candidates = []
    for model in CURVES:
        for bound in (128, 192, 288, 432):
            discovery = [h for rid in range(8) for h in height_cache[(model, bound, rid)]]
            selected = next((threshold for threshold in HEIGHTS
                             if sum(h <= threshold for h in discovery) >= math.ceil(0.999 * len(discovery))), None)
            recalls = []
            for rid in range(8, 16):
                values = height_cache[(model, bound, rid)]
                recalls.append(1.0 if not values else sum(h <= selected for h in values) / len(values) if selected is not None else 0.0)
            index = HEIGHTS.index(selected) if selected is not None else None
            keep = heights[(model, bound)]["below"][index] / heights[(model, bound)]["total"] if index is not None else 1.0
            height_rows[(model, bound)] = {
                "selected_threshold": selected,
                "discovery_relations": len(discovery),
                "pooled_confirmation_recall": (
                    sum(sum(h <= selected for h in height_cache[(model, bound, rid)]) for rid in range(8, 16)) /
                    sum(len(height_cache[(model, bound, rid)]) for rid in range(8, 16))
                    if selected is not None and sum(len(height_cache[(model, bound, rid)]) for rid in range(8, 16)) else 1.0
                ),
                "confirmation_recalls": recalls,
                "keep_fraction": keep,
            }
    height_pass = True
    for bound in (288, 432):
        row = height_rows[("minimal", bound)]
        control = height_rows[("random", bound)]
        height_pass &= row["pooled_confirmation_recall"] >= 0.999
        height_pass &= row["keep_fraction"] <= 4 / cells[("minimal", bound)]["base_size"]
        height_pass &= row["keep_fraction"] <= 0.5 * control["keep_fraction"]
        height_pass &= all(
            queries[("minimal", bound, rid)]["relations"] < 100 or row["confirmation_recalls"][rid - 8] >= 0.99
            for rid in range(8, 16)
        )
    if height_pass:
        height_candidates.append("shortest_rational_height")

    diagnostic_rows = {}
    injected_controls = {}
    for model in CURVES:
        rows, injected = diagnostic_cell(model, 432, {rid: relations[(model, 432, rid)] for rid in range(16)})
        diagnostic_rows[model] = rows
        injected_controls[model] = injected
    diagnostic_candidates = []
    for k in range(1, 6):
        for q in DIAG_PRIMES:
            d = sum(diagnostic_rows["minimal"][(rid, k, q)]["exceeds_all"] for rid in range(8))
            c = sum(diagnostic_rows["minimal"][(rid, k, q)]["exceeds_all"] for rid in range(8, 16))
            min_med = statistics.median(diagnostic_rows["minimal"][(rid, k, q)]["actual"] for rid in range(8, 16))
            rnd_med = statistics.median(diagnostic_rows["random"][(rid, k, q)]["actual"] for rid in range(8, 16))
            if d >= 6 and c >= 7 and min_med >= 2 * rnd_med:
                diagnostic_candidates.append({"elementary": k, "prime": q, "discovery": d, "confirmation": c})

    seed = int.from_bytes(hashlib.sha256(b"fp_ic_p25:q3_m5:height_positive:v1").digest()[:8], "big")
    state = seed
    max_small = int(P ** 0.3)
    positive_heights = []
    for _ in range(40_000):
        state = splitmix64(state)
        n = state % (max_small - 1) + 1
        state = splitmix64(state)
        d = state % (max_small - 1) + 1
        positive_heights.append(height((n * pow(d, -1, P) % P, 1)))
    height_positive = {
        "mean": statistics.mean(positive_heights),
        "fraction_below_0_40": sum(h < 0.40 for h in positive_heights) / len(positive_heights),
    }
    height_positive["passes"] = height_positive["mean"] < 0.30 and height_positive["fraction_below_0_40"] >= 0.99

    slopes = {}
    for model in CURVES:
        xs = [cells[(model, bound)]["base_size"] for bound in (128, 192, 288, 432)]
        slopes[model] = {
            "triple_records": ols_slope(xs, [cells[(model, b)]["triples"] for b in (128, 192, 288, 432)]),
            "pair_probes": ols_slope(xs, [cells[(model, b)]["pairs"] for b in (128, 192, 288, 432)]),
        }

    report = {
        "schema": "fp_ic_p25.q3_m5.report.v1",
        "fixture": {"prime": P, "curves": CURVES},
        "cell_count": len(cells),
        "total_relations": sum(len(v) for v in relations.values()),
        "total_pair_probes": sum(q["pair_probes"] for q in queries.values()),
        "total_triple_records": sum(c["triples"] for c in cells.values()),
        "max_triple_bytes": max(c["triple_bytes"] for c in cells.values()),
        "replay_rejects": sum(q["replay_rejects"] for q in queries.values()),
        "slopes": slopes,
        "primary_candidates": primary_candidates,
        "height_candidates": height_candidates,
        "diagnostic_candidates": diagnostic_candidates,
        "primary_pass": bool(primary_candidates or height_candidates),
        "positive_controls_pass": height_positive["passes"] and all(injected_controls.values()),
        "height_positive_control": height_positive,
        "injected_residue_controls": injected_controls,
        "primary_evaluations": primary_evaluations,
        "height_evaluations": [dict(model=m, bound=b, **row) for (m, b), row in sorted(height_rows.items())],
        "diagnostic_exceed_counts": [
            {
                "elementary": k,
                "prime": q,
                "minimal_discovery": sum(diagnostic_rows["minimal"][(rid, k, q)]["exceeds_all"] for rid in range(8)),
                "minimal_confirmation": sum(diagnostic_rows["minimal"][(rid, k, q)]["exceeds_all"] for rid in range(8, 16)),
                "random_confirmation": sum(diagnostic_rows["random"][(rid, k, q)]["exceeds_all"] for rid in range(8, 16)),
            }
            for k in range(1, 6) for q in DIAG_PRIMES
        ],
    }
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("raw", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    report = analyze(args.raw)
    args.report.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "primary_pass": report["primary_pass"],
        "primary_candidates": report["primary_candidates"],
        "height_candidates": report["height_candidates"],
        "diagnostic_candidates": report["diagnostic_candidates"],
        "positive_controls_pass": report["positive_controls_pass"],
        "total_relations": report["total_relations"],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
