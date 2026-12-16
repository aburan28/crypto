# Plumbing only: builds ecbench.spec/v1 files from the frontier-campaign templates and the generated curves.
# Frozen parameters are copied from research/ic_frontier_campaign_20261015/{params.json,phase1/spec-*.json}.
import json
import sys

PAIR = {20: (32, 1410236), 24: (162, 4243777), 28: (407, 26479085)}  # size, max_trials (spec-P20/P24/P28)
PKM_T = {22: 9, 24: 9, 26: 10}  # spec-PKM20/22/24/26
PKM_TRIALS = 2000000
TARGETS, ROUNDS = 8, 2
SEEDS = {"target": 20261216100, "measure": 20261216201}


def curves(design, n):
    seen, out = set(), []
    for line in open(f"curves/design-{design}-{n}.jsonl"):
        r = json.loads(line)
        out.append({k: r[k] for k in ("kind", "p", "a", "b", "group_order", "r", "gx", "gy")})
        seen.add(r["p"])
    return out


def spec(design, n):
    if design == "A":
        size, trials = PAIR[n]
        arms = [
            ("rho-neg", "reference", {"id": "rho.negation"}),
            ("ic-pair", "candidate", {"id": "ic.pipeline", "params": {"factor_base": f"prime-abscissa:size={size}", "oracle": "mitm:negation_folded=1", "max_trials": str(trials)}}),
            ("ic-pair-quarter", "candidate", {"id": "ic.pipeline", "params": {"factor_base": f"prime-abscissa:size={max(2, size // 4)}", "oracle": "mitm:negation_folded=1", "max_trials": str(trials)}}),
            ("rho-neg-aa", "control", {"id": "rho.negation"}),
        ]
    else:
        t = PKM_T[n]
        arms = [
            ("rho-neg", "reference", {"id": "rho.negation"}),
            ("ic-pkm", "candidate", {"id": "ic.pipeline", "params": {"factor_base": f"prime-kummer:t={t}", "oracle": "rootfind-mitm:m=3", "max_trials": str(PKM_TRIALS)}}),
            ("ic-pkm-lowt", "candidate", {"id": "ic.pipeline", "params": {"factor_base": f"prime-kummer:t={max(2, t - 3)}", "oracle": "rootfind-mitm:m=3", "max_trials": str(PKM_TRIALS)}}),
            ("rho-neg-aa", "control", {"id": "rho.negation"}),
        ]
    return {
        "schema": "ecbench.spec/v2",
        "curve_policy": {"mode": "diagnostic", "off_panel_reason": "Primes of Solinas-type, residue-matched and generic roles chosen for a structural comparison; not the canonical curve ladder."},
        "label": f"Solinas IC yield, design B replication, {n}-bit",
        "description": "Counts only (PROTOCOL.md of research/solinas_ic_yield_b_replication_20261216). Public synthetic; no security claim.",
        "arms": [{"name": a, "role": r, "method": m} for a, r, m in arms],
        "measurement": {"rounds": ROUNDS, "warmup": 1, "order": "alternate", "seed": SEEDS["measure"], "isolation_required": "L0", "timeout_seconds": 3600},
        "workloads": {"targets_per_curve": TARGETS, "target_seed": SEEDS["target"], "target_kind": "public", "curves": curves(design, n)},
    }


if __name__ == "__main__":
    for d, n in (a.split(":") for a in sys.argv[1:]):
        s = spec(d, int(n))
        json.dump(s, open(f"specs/spec-{d}{n}.json", "w"), indent=1)
        print(d, n, len(s["workloads"]["curves"]), "curves")
