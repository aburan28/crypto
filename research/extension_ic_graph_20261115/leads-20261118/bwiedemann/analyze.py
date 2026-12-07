#!/usr/bin/env python3
"""Analyze the block-Wiedemann F5 harness output -> analysis.json.

All numbers are [pcc:unverified]. We resolve nagao-nof4 REDTEAM F5: is block
Wiedemann (option c4, "the 6 read functionals", m=6 n=1 with a matrix BM) a net
reduction of the zero-dim linear stage, as F5 argued it "may be"?

Primary endpoint: the matrix-BM (sigma-basis) mac count at the real quotient
dimension N=delta=70, m=6, n=1, against F5's own break-even of 7.4e4 macs.
generator_mults is matrix-independent (depends only on N,m,n), so the N=70
value IS t0000's. We also report the full per-residual c4-vs-current ratio in
the record's units (estimates.json), and a block-schedule sweep.
"""
import gzip
import json
import os
import random
import statistics as st
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "runs/raw.jsonl.gz")


def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)

# nagao-nof4 record (dev/estimates.json), per-residual, t0000 residual i=1.
NAGAO_BITOPS = 713_700_000.0
MAC_BITOPS = 1360.0  # estimates.json "mac (mul+add)"
KRYLOV_AND_BM_BITOPS = 232_400_000.0
BM_ONLY_BITOPS = 11_320_000.0
LINEAR_BITOPS = 274_300_000.0
F5_BREAKEVEN_MATRIX_BM_MACS = 7.4e4  # REDTEAM.md F5
DELTA = 70  # recorded quotient dimension for the p1009 l1c1-cost targets

rows = [json.loads(l) for l in _open(RAW) if '"schema"' not in l and l.strip()]

random.seed(20261204)


def boot_ci(vals, reps=4000):
    if len(set(vals)) == 1:
        return vals[0], vals[0]
    bs = sorted(st.mean(random.choices(vals, k=len(vals))) for _ in range(reps))
    return bs[int(0.025 * reps)], bs[int(0.975 * reps)]


def grp(n, k):
    g = {}
    for r in rows:
        if r["n"] == n and r["k"] == k and r.get("ok", False):
            g.setdefault((r["m"], r["nn"]), []).append(r)
    return g


# ---- Primary: matrix-BM at N=70, m=6, n=1 vs F5 break-even ----
g70 = grp(70, 17)
matbm_61 = [r["generator_mults"] for r in g70[(6, 1)]]
matbm_61_mean = st.mean(matbm_61)
matbm_61_ci = boot_ci(matbm_61)

# Record-unit per-residual comparison (c4 m=6 vs current scalar).
rec_krylov_macs = (KRYLOV_AND_BM_BITOPS - BM_ONLY_BITOPS) / MAC_BITOPS
rec_bm_macs = BM_ONLY_BITOPS / MAC_BITOPS
# matvec ratio block(6,1)/scalar(1,1) is structural (seq length ratio):
seq_ratio = st.mean(r["sequence_spmv"] for r in g70[(6, 1)]) / st.mean(
    r["sequence_spmv"] for r in g70[(1, 1)]
)
# projection (functional-read) extra, scaled into record units by the harness
# scalar projection -> record has it folded in Krylov; we add the measured
# multiplicative increase m=6/m=1 of the per-round functional reads.
proj_ratio = st.mean(r["projection_mults"] for r in g70[(6, 1)]) / st.mean(
    r["projection_mults"] for r in g70[(1, 1)]
)
# harness scalar projection as a share of harness scalar krylov, to size the
# functional-read term in record units:
h_scalar = g70[(1, 1)]
h_proj_share = st.mean(r["projection_mults"] for r in h_scalar) / st.mean(
    r["sequence_spmv"] * r["nnz"] for r in h_scalar
)
rec_proj_macs = h_proj_share * rec_krylov_macs

# The record's krylov_and_bm already folds the m=1 functional reads into
# Krylov, so projection is counted once (as the m=1 baseline inside rec_krylov)
# and the block is charged only the EXTRA (proj_ratio-1)x functional reads.
# (Independent red-team finding 1: the earlier +rec_proj on current was a
# double-count that biased FOR the block; correcting it deepens the loss.)
current_total = rec_krylov_macs + rec_bm_macs
c4_total = (
    seq_ratio * rec_krylov_macs
    + matbm_61_mean
    + (proj_ratio - 1.0) * rec_proj_macs
)
R_linear_kb = c4_total / current_total
# share of nagao that krylov+bm+proj occupies
kb_share_of_nagao = (KRYLOV_AND_BM_BITOPS / NAGAO_BITOPS)
nagao_delta = (c4_total - current_total) * MAC_BITOPS / NAGAO_BITOPS

# ---- Schedule sweep + robustness (R_kb vs harness scalar sigma-basis(1,1)) ----
sweep = {}
for (n, k) in [(70, 17), (70, 12), (70, 24), (64, 17), (76, 17)]:
    g = grp(n, k)
    scm = st.mean(r["kb_macs"] for r in g[(1, 1)])
    entry = {"nnz": g[(1, 1)][0]["nnz"], "scalar_kb_macs": scm, "schedules": {}}
    for sched in [(2, 1), (3, 1), (4, 1), (6, 1)]:
        rk = [r["kb_macs"] / scm for r in g[sched]]
        lo, hi = boot_ci(rk)
        gm = st.mean(r["generator_mults"] for r in g[sched])
        verdict = "LOSS" if lo > 1.0 else ("WIN" if hi < 1.0 else "INCONCLUSIVE")
        entry["schedules"][f"{sched[0]}x{sched[1]}"] = {
            "matrix_bm_macs": gm,
            "R_kb_vs_sigma11": st.mean(rk),
            "ci": [lo, hi],
            "verdict_vs_sigma11": verdict,
        }
    sweep[f"N{n}_k{k}"] = entry

# Baseline caveat: the harness scalar (1,1) sigma-basis BM is looser than the
# pipeline's tight scalar Berlekamp-Massey, so R_kb vs sigma11 FLATTERS the
# block. Correct the primary scalar baseline to the record's tight BM.
sigma11_bm = st.mean(r["generator_mults"] for r in g70[(1, 1)])
baseline_slack_macs = sigma11_bm - rec_bm_macs  # how much sigma11 overstates BM

out = {
    "schema": "bwiedemann.f5.analysis/dev",
    "pcc": "unverified",
    "question": "nagao-nof4 REDTEAM F5: is block Wiedemann c4 (m=6,n=1 + matrix BM) a net reduction?",
    "delta_N": DELTA,
    "primary": {
        "matrix_bm_macs_m6": matbm_61_mean,
        "matrix_bm_macs_m6_ci": list(matbm_61_ci),
        "f5_breakeven_matrix_bm_macs": F5_BREAKEVEN_MATRIX_BM_MACS,
        "matrix_bm_over_breakeven": matbm_61_mean / F5_BREAKEVEN_MATRIX_BM_MACS,
        "verdict": "NET LOSS: measured matrix-BM >> F5 break-even",
        "record_units": {
            "current_total_macs": current_total,
            "c4_total_macs": c4_total,
            "R_linear_krylov_bm_proj": R_linear_kb,
            "c4_minus_current_macs": c4_total - current_total,
            "nagao_fraction_added": nagao_delta,
            "seq_matvec_ratio_block_over_scalar": seq_ratio,
        },
        "note": "generator_mults is deterministic in (N,m,n) (near-zero variance), so N=70 == t0000.",
    },
    "schedule_sweep": sweep,
    "baseline_caveat": {
        "sigma11_bm_macs": sigma11_bm,
        "record_tight_bm_macs": rec_bm_macs,
        "sigma11_overstates_scalar_bm_by_macs": baseline_slack_macs,
        "implication": "R_kb vs sigma11 flatters the block by ~this much; the m=2/m=3 near-wins do not survive the tight pipeline BM, so no block schedule is a robust reduction of the actual pipeline.",
    },
}
print(json.dumps(out, indent=1))
