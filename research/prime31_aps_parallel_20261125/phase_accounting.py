#!/usr/bin/env python3
"""Descriptive phase accounting of the V2 held-out equal-core run.

Reads the raw records (artifact store, restore with tools/artifacts/artifacts.py
pull) and fits a two-term decomposition of the external cold wall and the child
CPU against the native work counters:

    metric = intercept + slope * work

The intercept estimates per-call fixed overhead (process startup, point-source
generation, S3 index build, queue setup for APS; lane setup for rho); the slope
is the marginal cost of one unit of work. APS work = total S3 pair
evaluations reported for the call (parallel_s3_pairs_including_speculation);
rho work = walk_steps. This is a descriptive fit over 240 calls per arm on a
shared host, not a timing claim and not a pcc measurement; one rho call reached
77.6 ms under contention and the fits report robustness with and without the
upper tail.

Output: PHASE_ACCOUNTING_20261214.txt
"""

import json
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "V2_RAW_20261214.jsonl"


def load(arm):
    calls = []
    for line in RAW.open():
        ev = json.loads(line)
        if ev.get("event") != "completed" or ev["arm"] != arm:
            continue
        calls.append(ev)
    return calls


def fit(pairs):
    """Least-squares y = a + b x over (x, y); returns a, b, R^2."""
    n = len(pairs)
    sx = sum(x for x, _ in pairs)
    sy = sum(y for _, y in pairs)
    sxx = sum(x * x for x, _ in pairs)
    sxy = sum(x * y for x, y in pairs)
    den = n * sxx - sx * sx
    b = (n * sxy - sx * sy) / den
    a = (sy - b * sx) / n
    mean = sy / n
    ss_tot = sum((y - mean) ** 2 for _, y in pairs)
    ss_res = sum((y - a - b * x) ** 2 for x, y in pairs)
    return a, b, 1 - ss_res / ss_tot if ss_tot else 0.0


def report_fits(label, calls, work_of, metrics):
    print(f"--- {label} ---")
    fits = {}
    for mname, mget in metrics:
        pts = [(work_of(ev), mget(ev)) for ev in calls]
        a, b, r2 = fit(pts)
        fits[mname] = (a, b, r2)
        print(f"{mname}: intercept {a/1e6:.3f} ms, slope {b*1000:.4f} ns per unit "
              f"({b:.6e}), R^2 {r2:.3f}, n {len(pts)}")
    return fits


def quantile(pairs, q):
    ys = sorted(y for _, y in pairs)
    return ys[min(len(ys) - 1, int(q * len(ys)))]


def main():
    aps = load("queued_aps")
    rho_f = load("folded_rho")
    rho_u = load("unfolded_rho")
    assert len(aps) == len(rho_f) == len(rho_u) == 240

    # ---- APS work decomposition from the cell ledger ----
    print(f"records: queued_aps {len(aps)}, folded_rho {len(rho_f)}, unfolded_rho {len(rho_u)}")
    cell_rows = []
    witness_cells = completed_cells = 0
    spec_total = cell_total = 0
    exhausted = []
    for ev in aps:
        r = ev["native_report"]
        q = r["queue"]
        cells = q["cells"]
        s3 = sum(c["s3_pairs"] for c in cells)
        rows = sum(c["rows_started"] for c in cells)
        cand = sum(c["signed_candidates"] for c in cells)
        for c in cells:
            cell_rows.append((c["status"], c["s3_pairs"], c["rows_started"],
                              c["matched_x"], c["batch_inversions"]))
            if c["status"] == "witness":
                witness_cells += 1
            elif c["status"] == "completed":
                completed_cells += 1
        total = r["parallel_s3_pairs_including_speculation"]
        spec_total += total - s3
        cell_total += s3
        if r["complete_target_scalar_recovered"] is not True:
            exhausted.append((ev["case"], ev["replicate"], total, rows,
                              ev["external_cold_wall_ns"]))
    print(f"APS cells: witness {witness_cells}, completed {completed_cells}")
    print(f"APS speculation beyond cell ledgers: {spec_total} pairs "
          f"({spec_total/(cell_total+spec_total)*100:.1f}% of all S3 work)")
    print("exhausted calls (case, replicate, total_s3, rows_started, wall_ms):")
    for case, rep, total, rows, wall in exhausted:
        print(f"  {case} rep{rep}: s3 {total}, rows {rows}, wall {wall/1e6:.2f} ms")

    # per-cell work by status
    by_status = {}
    for status, s3, rows, mx, bi in cell_rows:
        by_status.setdefault(status, []).append((s3, rows, mx, bi))
    for status, rows_ in sorted(by_status.items()):
        s3s = [r[0] for r in rows_]
        print(f"cell status {status}: n {len(rows_)}, s3_pairs median {statistics.median(s3s)}, "
              f"max {max(s3s)}, batch_inversions median {statistics.median([r[3] for r in rows_])}")

    # ---- fits ----
    def aps_work(ev):
        return ev["native_report"]["parallel_s3_pairs_including_speculation"]

    def rho_work(ev):
        return ev["native_report"]["walk_steps"]

    aps_metrics = [
        ("external_cold_wall_ns", lambda ev: ev["external_cold_wall_ns"]),
        ("native cold_wall_ns", lambda ev: ev["native_report"]["cold_wall_ns"]),
        ("child_cpu_ns", lambda ev: ev["child_cpu_ns"]),
    ]
    rho_metrics = [
        ("external_cold_wall_ns", lambda ev: ev["external_cold_wall_ns"]),
        ("native cold_wall_ns", lambda ev: ev["native_report"]["cold_wall_ns"]),
        ("child_cpu_ns", lambda ev: ev["child_cpu_ns"]),
    ]
    aps_fits = report_fits("queued_aps vs total S3 pairs", aps, aps_work, aps_metrics)
    rho_fits = report_fits("folded_rho vs walk_steps", rho_f, rho_work, rho_metrics)

    # ---- what the fixed overhead means at the median call ----
    aps_x = statistics.median([aps_work(ev) for ev in aps])
    aps_wall = statistics.median([ev["external_cold_wall_ns"] for ev in aps])
    rho_x = statistics.median([rho_work(ev) for ev in rho_f])
    rho_wall = statistics.median([ev["external_cold_wall_ns"] for ev in rho_f])
    a_ap = aps_fits["external_cold_wall_ns"][0]
    b_ap = aps_fits["external_cold_wall_ns"][1]
    a_rho = rho_fits["external_cold_wall_ns"][0]
    b_rho = rho_fits["external_cold_wall_ns"][1]
    print("--- decomposition at medians (external wall) ---")
    print(f"APS : median work {aps_x} S3 pairs; fixed {a_ap/1e6:.3f} ms "
          f"({a_ap/aps_wall*100:.1f}% of median wall {aps_wall/1e6:.3f} ms), "
          f"work phase {b_ap*aps_x/1e6:.3f} ms")
    print(f"rho : median work {rho_x} steps; fixed {a_rho/1e6:.3f} ms "
          f"({a_rho/rho_wall*100:.1f}% of median wall {rho_wall/1e6:.3f} ms), "
          f"work phase {b_rho*rho_x/1e6:.3f} ms")
    print(f"per-unit: APS {b_ap:.3f} ns per S3 pair; rho {b_rho:.3f} ns per walk step")

    # ---- robustness: refit without the top decile of wall ----
    print("--- robustness (drop calls above the 90th percentile of external wall) ---")
    for label, calls, work, metrics in (("APS", aps, aps_work, aps_metrics),
                                        ("rho", rho_f, rho_work, rho_metrics)):
        walls = sorted(ev["external_cold_wall_ns"] for ev in calls)
        cap = walls[int(0.9 * len(walls))]
        kept = [ev for ev in calls if ev["external_cold_wall_ns"] <= cap]
        a, b, r2 = fit([(work(ev), ev["external_cold_wall_ns"]) for ev in kept])
        print(f"{label}: kept {len(kept)}, intercept {a/1e6:.3f} ms, slope {b:.3e} ns/unit, R^2 {r2:.3f}")


if __name__ == "__main__":
    main()
