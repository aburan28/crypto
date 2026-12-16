"""Speedup over the index-calculus baseline: the current yardstick (see CLAUDE.md).

Baseline: index calculus as usually stated. The factor base is every point with x < 2^ell;
each target R = aG + bQ is a fresh pair of scalar multiplications; each target is decomposed
exhaustively (every sorted, signed (m-1)-subset, the last point looked up by abscissa);
relations are collected up to |F| + 9 before the linear algebra (registered in rhogap.py as
"ic-baseline").

For every row of results/rhogap.jsonl (a decomposer at some ell, m, k on the standard curve
of its size), two speedups are reported, in curve additions and in wall time:
- same parameters: the baseline at the row's ell and m (where m <= 4, beyond which the
  exhaustive baseline is impractically slow), over the same number of targets;
- tuned against tuned: the baseline at its own best (ell, m), chosen by a cost model and
  runs on two other curves, exactly as tune.py chooses the attack's parameters.
speedup = baseline cost / attack cost; above 1 means faster than the baseline.

    python3 -m pdpsat.icgap grid       # baseline rows into results/icbase.jsonl
    python3 -m pdpsat.icgap report     # results/ICGAP.md
"""

from __future__ import annotations

import json
import math
import statistics
import sys
from pathlib import Path

from .ecc import factor_base
from .rhogap import attack, curve
from .tune import TUNE_LABELS

BASE_PATH = "results/icbase.jsonl"
COST_CAP = 3e7  # baseline cells modelled above this many additions are not run (marked "-")
GAP_PATH = "results/rhogap.jsonl"


def baseline_model(bits: int, ell: int, m: int, F: int, N: int) -> float:
    lam = math.comb(F, m) * 2 ** (m - 1) / N
    if lam < 0.02:
        return math.inf
    hit = -math.expm1(-lam)
    attempts = (F + 9) / hit
    per_attempt = math.comb(F, m - 1) * 2 ** (m - 1) * (1 - hit / 2) + 3 * bits  # enumeration + aG + bQ
    return attempts * per_attempt


def tune_baseline(bits: int, top: int = 3, log=print) -> tuple[int, int] | None:
    E, N, _, _ = curve(bits, TUNE_LABELS[0])
    ranked = []
    for ell in range(3, min(bits, 13)):
        F = len(factor_base(E, ell))
        for m in (2, 3, 4):
            if F >= m:
                ranked.append((baseline_model(bits, ell, m, F, N), ell, m))
    ranked.sort()
    if not ranked or ranked[0][0] > COST_CAP:
        return None
    best = None
    for cost, ell, m in ranked[:top]:
        if math.isinf(cost):
            continue
        adds = sum(attack("ic-baseline", bits, ell, m, None, label=lab)["adds"] for lab in TUNE_LABELS)
        log(f"  tune baseline {bits}b ell={ell} m={m}: {adds:,} adds on the tuning curves")
        if best is None or adds < best[0]:
            best = (adds, ell, m)
    return best[1:]


def baseline(bits: int, ell: int, m: int, reps: int) -> dict:
    runs = [attack("ic-baseline", bits, ell, m, None, rep=i) for i in range(reps)]
    return {"bits": bits, "ell": ell, "m": m, "reps": reps, "fb": runs[0]["fb"],
            "adds": statistics.fmean(r["adds"] for r in runs), "time": statistics.fmean(r["time"] for r in runs),
            "adds_runs": [r["adds"] for r in runs]}


def _load(path):
    return [json.loads(l) for l in open(path)] if Path(path).exists() else []


def grid(log=print) -> None:
    rows = [r for r in _load(GAP_PATH) if r["status"] == "done"]
    have = {(b["bits"], b["ell"], b["m"], b["reps"], b.get("tuned", False)) for b in _load(BASE_PATH)}
    need = set()
    for r in rows:
        if r["m"] <= 4:
            E, N, _, _ = curve(r["bits"])
            F = len(factor_base(E, r["ell"]))
            if baseline_model(r["bits"], r["ell"], r["m"], F, N) * r.get("reps", 1) <= COST_CAP:
                need.add((r["bits"], r["ell"], r["m"], r.get("reps", 1), False))
    with open(BASE_PATH, "a") as f:
        for key in sorted(need - {(b, e, m, n, False) for b, e, m, n, t in have if not t}):
            bits, ell, m, reps, _ = key
            b = baseline(bits, ell, m, reps)
            f.write(json.dumps(b) + "\n")
            f.flush()
            log(f"baseline {bits}b ell={ell} m={m} x{reps}: {b['adds']:,.0f} adds, {b['time']:.2f} s")
        for bits in sorted({r["bits"] for r in rows}):
            if any(t and b == bits for b, e, m, n, t in have):
                continue
            choice = tune_baseline(bits, log=log)
            if choice is None:
                log(f"baseline {bits}b tuned: modelled cost above the cap, not run")
                continue
            ell, m = choice
            b = dict(baseline(bits, ell, m, 3), tuned=True)
            f.write(json.dumps(b) + "\n")
            f.flush()
            log(f"baseline {bits}b tuned ell={ell} m={m} x3: {b['adds']:,.0f} adds, {b['time']:.2f} s")


def report() -> str:
    rows = [r for r in _load(GAP_PATH) if r["status"] in ("done", "timeout")]
    base = _load(BASE_PATH)
    same = {(b["bits"], b["ell"], b["m"], b["reps"]): b for b in base if not b.get("tuned")}
    tuned = {b["bits"]: b for b in base if b.get("tuned")}
    lines = ["Speedup over the index-calculus baseline (baseline cost / attack cost; above 1 is faster). "
             "Same parameters: the baseline at the attack's ell and m. Tuned: the baseline at its own best "
             "(ell, m), chosen on other curves. A timeout bounds the speedup from above.", "",
             "| decomposer | bits | ell, m, k | attack adds | attack time | same-params baseline adds | "
             "speedup (adds) | speedup (time) | tuned baseline (ell, m) | speedup vs tuned (adds) | speedup vs tuned (time) |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in sorted(rows, key=lambda r: (r["name"], r.get("tuned", False), r["bits"])):
        name = r["name"] + (" (tuned)" if r.get("tuned") else "")
        s = same.get((r["bits"], r["ell"], r["m"], r.get("reps", 1)))
        t = tuned.get(r["bits"])
        if r["status"] == "timeout":
            cells = ["-", f"> {r['attack_time']:.0f} s", f"{s['adds']:,.0f}" if s else "-", "-",
                     f"< {s['time'] / r['attack_time']:.3g}" if s else "-",
                     f"{t['ell']}, {t['m']}" if t else "-", "-",
                     f"< {t['time'] / r['attack_time']:.3g}" if t else "-"]
        else:
            cells = [f"{r['attack_adds']:,.0f}", f"{r['attack_time']:.2f} s",
                     f"{s['adds']:,.0f}" if s else "-",
                     f"{s['adds'] / r['attack_adds']:.3g}" if s else "-",
                     f"{s['time'] / r['attack_time']:.3g}" if s else "-",
                     f"{t['ell']}, {t['m']}" if t else "-",
                     f"{t['adds'] / r['attack_adds']:.3g}" if t else "-",
                     f"{t['time'] / r['attack_time']:.3g}" if t else "-"]
        lines.append(f"| {name} | {r['bits']} | {r['ell']}, {r['m']}, {r['k'] or '-'} | " + " | ".join(cells) + " |")
    return "\n".join(lines)


if __name__ == "__main__":
    if sys.argv[1] == "grid":
        grid()
        print("GRID-DONE icgap", flush=True)
    elif sys.argv[1] == "report":
        print(report())
