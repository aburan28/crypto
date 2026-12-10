#!/usr/bin/env python3
"""Iteration 10 track C: amortized shared-setup base sweep at 34-bit.

For each base (A x B) and each of the 20 frozen seeds (742001..742020), run
the iteration-3 parallel runner with a FIXED base seed (24301) so the base and
pair-sum graph are shared across targets; record per-target online_ms and the
run's setup_ms. Amortized cold per target = (median setup_ms + sum online_ms)
/ k, with k = 20 and the shared cost named (AGENTS.md warm-amortization rule).
Ratio against the matched same-point rho cold (median of 5 reps per target).
"""
import json
import statistics
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUNNER = HERE.parent / "prime_ic_parallel_20261209" / "runner"
P = 17179869143
SEEDS = list(range(742001, 742021))
# Iteration 11: the generator's sharded builder carries a 32/32-bit
# packing (shift parameter), lifting the N <= 2048 cap for build > 1; the
# mirror path (build <= 1) stays 11-bit. Sweep spans both regimes.
BASES = [(48, 32), (64, 32), (96, 32), (128, 32)]

out = {}
for A, B in BASES:
    online, setup, rho = [], [], []
    for seed in SEEDS:
        cmd = ["bash", "-c",
               f"ulimit -v 1048576; exec timeout 300s {RUNNER} {seed} {P} {A} {B} "
               f"4 4 par {A + 1} 24301"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        rows = [json.loads(ln) for ln in r.stdout.splitlines() if ln.startswith("{")]
        ic = next((x for x in rows if x.get("arm") == "icpar"), None)
        if ic is None or not ic.get("verified") or not ic.get("fixture_match"):
            print(f"FAIL {A}x{B} seed {seed}: {r.stdout[:200]} {r.stderr[:200]}",
                  file=sys.stderr)
            continue
        online.append(ic["online_ms"])
        setup.append(ic["setup_ms"])
        rho.append(statistics.median([x["online_ms"] for x in rows
                                      if x.get("arm") == "rho" and x.get("verified")]))
    k = len(online)
    if k == 0:
        print(f"{A}x{B}: ALL SEEDS FAILED", file=sys.stderr)
        continue
    amort = (statistics.median(setup) + sum(online)) / k
    ratio = amort / statistics.median(rho)
    out[f"{A}x{B}"] = {"k": k, "setup_ms": statistics.median(setup),
                       "online_ms": statistics.median(online),
                       "amortized_cold_ms": amort, "rho_ms": statistics.median(rho),
                       "ratio": ratio}
    print(f"{A}x{B}: k={k} setup={statistics.median(setup):.1f} "
          f"online={statistics.median(online):.2f} amortized={amort:.2f} "
          f"rho={statistics.median(rho):.2f} ratio={ratio:.3f}")

(HERE / "base_sweep_34bit.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
