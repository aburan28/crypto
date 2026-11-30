#!/usr/bin/env python3
"""Deterministic complete-cost analysis for the reusable Kummer experiment."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any


COHORTS = (1, 64, 1024)
BSGS_M = (32768, 262144, 1048576)


def load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rounded(value: float) -> float:
    return round(value, 9)


def prefix(report: dict[str, Any], target_count: int) -> dict[str, Any]:
    return next(row for row in report["prefixes"] if row["target_count"] == target_count)


def candidate_paths(root: Path, arm: str) -> tuple[Path, Path]:
    directory = root / f"complete-candidate-{arm}-t1024"
    stem = directory / "prime31-kummer-complete-candidate-topology-t1024"
    return Path(f"{stem}.json"), Path(f"{stem}.resource.json")


def bsgs_paths(root: Path, m: int) -> tuple[Path, Path]:
    directory = root / f"complete-bsgs-m{m}-t1024"
    stem = directory / f"prime31-kummer-complete-bsgs-m{m}-t1024"
    return Path(f"{stem}.json"), Path(f"{stem}.resource.json")


def markdown(report: dict[str, Any]) -> str:
    rows = report["cohort_comparison"]
    table = [
        "| Targets | Kummer point-add calls | Best BSGS (`m`) | Work ratio | Kummer wall A–B | BSGS wall | RSS ratio |",
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in rows:
        table.append(
            "| {targets:,} | {candidate:,} | {baseline:,} (`{m:,}`) | {work:.2f}× | "
            "{wall_min:.3f}–{wall_max:.3f} s | {baseline_wall:.3f} s | {rss:.2f}× |".format(
                targets=row["target_count"],
                candidate=row["candidate"]["point_add_calls"],
                baseline=row["selected_bsgs"]["point_add_calls"],
                m=row["selected_bsgs"]["m"],
                work=row["ratios"]["candidate_to_bsgs_point_add_calls"],
                wall_min=row["candidate"]["wall_seconds_min"],
                wall_max=row["candidate"]["wall_seconds_max"],
                baseline_wall=row["selected_bsgs"]["wall_seconds"],
                rss=row["ratios"]["candidate_to_bsgs_peak_rss_min"],
            )
        )
    table_text = "\n".join(table)
    return f"""# Complete Prime31 Kummer tensor result

## Outcome

The explicit sparse-Kummer/ordered-MTDD lead is exhausted under the registered
Prime31 protocols. Its held-out structural exponents remain essentially four,
and the surviving one-half stage constant does **not** become a complete
discrete-log speed lead.

The strongest complete implementation was tested: one immutable B31 index,
multiple relations from one known target, rank-31 modular elimination, and
first-hit online stopping. It recovered and independently replayed all 31
factor-base logs and all 1,024 unknown target logs. It nevertheless loses to a
cohort-tuned shared signed BSGS table at every registered cohort:

{table_text}

Point-add calls and RSS are the primary matched metrics. Wall values are shown
descriptively: candidate A/B bracket the baseline panel, but each BSGS table
has one timing row and candidate wall spread is substantial. There is no wall
speed claim.

## What survived—and why it was not enough

- B31 tensor construction uses 14,784,024 `Curve::point_add` calls and retains
  353,251,056 payload bytes. That is about one half of the exact signed-affine
  B31 4+4 stage, as the held-out protocol predicted.
- One known target produced 31 independent rows after 2,061 compatibility
  probes. All 31 first decoded rows were independent. Linear algebra used only
  18,763 modular multiplications, 16,376 additions/subtractions, and 31
  inversions.
- The 1,024 online solves used 75,023 compatibility probes, no shifted retry,
  and 0.509 / 0.810 seconds in candidate A/B. Relation yield and online
  stopping are therefore not the failure.
- Setup is the failure: it consumes more than 92% of the candidate's 1,024-
  target point-add ledger and 6.86 / 8.97 seconds before online recovery.
  BSGS can choose 32,768, 262,144, or 1,048,576 retained baby steps according
  to cohort, rather than materializing roughly 14.7 million four-slot Kummer
  states.

The complete tensor uses 16,063,720 charged point-add calls for 1,024 logs,
which improves the historical W8 generic-grader control's 44,516,323 group
additions by about 2.77×. This is a useful generic-control improvement, not a
cryptanalytic breakthrough: the matched BSGS winner uses only 1,664,685 calls.

## Correctness and controls

- Candidate A and B are identical after timing fields are removed.
- Separate Python/BigInt arithmetic replayed 62 accepted relations, solved both
  31×31 systems, checked 62 factor logs, replayed 2,048 candidate target logs,
  and replayed 3,072 BSGS target logs.
- Six deleted-row, corrupted-log, and sign mutations were rejected.
- All five complete solvers return the identical frozen 1,024-scalar stream.
- All rows ran from the source-bound binary under Git-only custody; no S3
  checkpoint or result was used.

## Lead disposition

| Mechanism | Evidence | Disposition |
|---|---|---|
| Explicit sparse Kummer messages | B12→16 and B16→31 support/work exponents ≈4 below 1/32 occupancy | Structural lead rejected |
| Ordered MTDD | Frozen-order transition exponents 3.96–3.98; only tiny B31 prefix collisions | Structural lead rejected |
| Direct Kummer quotient | ≤0.5 construction-add and RSS ratios versus B31 affine MITM | Stage constant retained |
| Reusable B31 complete IC | Full rank and 1,024/1,024 logs, but 9.65× best BSGS work and ≥6.62× RSS at 1,024 | Complete speed lead rejected |
| Full-coordinate and Kummer SAT encodings | Frozen B2 solver rows timed out; no decoded model | Exhausted under caps, mathematically inconclusive |
| RR9/F4 and prior RR5/B677 lanes | Registered timeout/memory/cap outcomes, no relation extractor | Exhausted under tested resources, not universal lower bounds |

## Baseline context

The repository's independently replayed historical 1,024-target rows are
cross-run context only: optimized shared BSGS 0.170 s, mixed IC 2.221 s, and
unfolded rho 2.246 s. Both candidate rows (7.389 / 9.810 s internally;
7.43 / 9.86 s externally) are slower even before treating those historical
numbers as matched measurements. The new local BSGS panel is sufficient for
the formal rejection and avoids cross-host inference.

## What a next tensor/Boolean lead must change

Do not continue tuning the materialized B31 support or its merge order. Merely
matching the local frontier requires at least a 9.65× reduction in complete
point-add work and a 6.62× RSS reduction at 1,024 targets; cold one requires
about 400× less work. Another factor-of-two quotient cannot cross that gap.

A credible successor must avoid compiling the Θ(B⁴) half support. It should
produce rank rows through an implicit batch contraction, algebraic certificate,
or SAT/XOR learned representation whose total reusable setup stays below the
cohort-tuned BSGS ledger. It must first pass exact toy equivalence, mutation
controls, held-out scaling, independent witness replay, and this same full
rank/1,024-log gate. This result is not a lower bound against such implicit
methods, unrestricted SAT, or prime-field index calculus generally.

All claims remain producer-side `[pcc:unverified]`; no signed PCC certificate
was obtained.
"""


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-json", type=Path)
    parser.add_argument("--output-markdown", type=Path)
    arguments = parser.parse_args()

    study = Path(__file__).resolve().parent
    root = study / "results" / "kummer-tensor-git-only-20261129"
    candidate_file_pairs = [candidate_paths(root, arm) for arm in ("a", "b")]
    bsgs_file_pairs = [bsgs_paths(root, m) for m in BSGS_M]
    candidate_reports = [load(pair[0]) for pair in candidate_file_pairs]
    candidate_resources = [load(pair[1]) for pair in candidate_file_pairs]
    bsgs_reports = {m: load(pair[0]) for m, pair in zip(BSGS_M, bsgs_file_pairs, strict=True)}
    bsgs_resources = {m: load(pair[1]) for m, pair in zip(BSGS_M, bsgs_file_pairs, strict=True)}

    replay_path = root / "complete-independent-replay-v1.json"
    heldout_path = root / "holdout-metrics-v1.json"
    historical_audit_path = (
        study.parent
        / "prime31_ic_20261115"
        / "mixed_base"
        / "SHARED_BSGS_1024Q_INDEPENDENT_AUDIT_20261117.json"
    )
    w8_matched_path = (
        study.parent
        / "prime31_ic_20261115"
        / "rr9"
        / "W8_MATCHED_SIGNED_BSGS_SUMMARY_20261119.json"
    )
    w8_complete_path = (
        study.parent
        / "prime31_ic_20261115"
        / "rr9"
        / "W8_WINDOWED_B8_RANK_SUMMARY_20261118.json"
    )
    replay = load(replay_path)
    heldout = load(heldout_path)
    historical_audit = load(historical_audit_path)
    w8_matched = load(w8_matched_path)
    w8_complete = load(w8_complete_path)

    if not replay["all_checks_pass"] or not replay["candidate_ab_nontiming_identical"]:
        raise SystemExit("independent complete replay is absent or failed")
    if heldout["gates"]["structural_gate_pass"] or heldout["gates"]["dd_gate_pass"]:
        raise SystemExit("held-out structural verdict unexpectedly changed")
    if not heldout["gates"]["constant_factor_b16_b31_pass"]:
        raise SystemExit("held-out stage constant-factor gate unexpectedly failed")
    if any(resource["exit_status"] != 0 for resource in candidate_resources):
        raise SystemExit("a candidate process did not complete")
    if any(resource["exit_status"] != 0 for resource in bsgs_resources.values()):
        raise SystemExit("a BSGS process did not complete")

    candidate_exact = {
        cohort: prefix(candidate_reports[0], cohort)["fully_charged_point_add_calls"]
        for cohort in COHORTS
    }
    for report in candidate_reports[1:]:
        if any(
            prefix(report, cohort)["fully_charged_point_add_calls"] != candidate_exact[cohort]
            for cohort in COHORTS
        ):
            raise SystemExit("candidate A/B exact work differs")

    cohort_rows: list[dict[str, Any]] = []
    for cohort in COHORTS:
        selected_m = min(
            BSGS_M,
            key=lambda m: prefix(bsgs_reports[m], cohort)["fully_charged_point_add_calls"],
        )
        selected = prefix(bsgs_reports[selected_m], cohort)
        candidate_prefixes = [prefix(report, cohort) for report in candidate_reports]
        candidate_walls = [row["fully_charged_elapsed_ns"] / 1e9 for row in candidate_prefixes]
        selected_wall = selected["fully_charged_elapsed_ns"] / 1e9
        candidate_rss = [int(resource["max_rss_kib"]) for resource in candidate_resources]
        baseline_rss = int(bsgs_resources[selected_m]["max_rss_kib"])
        candidate_calls = candidate_exact[cohort]
        baseline_calls = int(selected["fully_charged_point_add_calls"])
        cohort_rows.append(
            {
                "target_count": cohort,
                "candidate": {
                    "point_add_calls": candidate_calls,
                    "wall_seconds": candidate_walls,
                    "wall_seconds_min": min(candidate_walls),
                    "wall_seconds_max": max(candidate_walls),
                    "peak_rss_kib": candidate_rss,
                    "peak_rss_kib_min": min(candidate_rss),
                    "peak_rss_kib_max": max(candidate_rss),
                },
                "selected_bsgs": {
                    "m": selected_m,
                    "point_add_calls": baseline_calls,
                    "wall_seconds": selected_wall,
                    "peak_rss_kib": baseline_rss,
                },
                "ratios": {
                    "candidate_to_bsgs_point_add_calls": rounded(candidate_calls / baseline_calls),
                    "candidate_to_bsgs_wall_min": rounded(min(candidate_walls) / selected_wall),
                    "candidate_to_bsgs_wall_max": rounded(max(candidate_walls) / selected_wall),
                    "candidate_to_bsgs_peak_rss_min": rounded(min(candidate_rss) / baseline_rss),
                    "candidate_to_bsgs_peak_rss_max": rounded(max(candidate_rss) / baseline_rss),
                },
                "candidate_work_pass": candidate_calls <= baseline_calls,
                "candidate_rss_pass": max(candidate_rss) <= baseline_rss,
            }
        )

    candidate = candidate_reports[0]
    setup_calls = int(candidate["setup"]["construction_point_add_calls"])
    online_1024 = prefix(candidate, 1024)
    historical_bsgs = next(
        row for row in historical_audit["same_runner_ns"]["bsgs"] if row["m"] == 1048576
    )
    evidence_paths = [
        path
        for pair in candidate_file_pairs + bsgs_file_pairs
        for path in pair
    ] + [
        replay_path,
        heldout_path,
        historical_audit_path,
        w8_matched_path,
        w8_complete_path,
    ]
    report = {
        "schema": "prime31.kummer-complete-analysis/v1",
        "protocol": "PROTOCOL_KUMMER_COMPLETE_IC_20261130.md",
        "cohort_comparison": cohort_rows,
        "candidate": {
            "rank": candidate["relation_collection"]["rank"],
            "relation_queries": candidate["relation_collection"]["query_count"],
            "decoded_rows": candidate["relation_collection"]["decoded_rows"],
            "dependent_rows": candidate["relation_collection"]["dependent_rows"],
            "verified_factor_logs": len(candidate["relation_collection"]["factor_base_logs"]),
            "verified_targets": candidate["verified_target_count"],
            "failed_online_queries": sum(
                recovery["failed_prior_queries"] for recovery in candidate["recoveries"]
            ),
            "setup_point_add_calls": setup_calls,
            "setup_fraction_of_1024_work": rounded(
                setup_calls / online_1024["fully_charged_point_add_calls"]
            ),
            "online_1024_compatibility_probes": online_1024["compatibility_probes"],
            "linear_algebra_modular_work": candidate["relation_collection"]["modular_work"],
            "candidate_ab_nontiming_identical": replay["candidate_ab_nontiming_identical"],
        },
        "gates": {
            "heldout_sparse_structural": False,
            "heldout_mtdd_structural": False,
            "heldout_stage_constant_factor": True,
            "complete_correctness": True,
            "complete_work_at_all_cohorts": all(row["candidate_work_pass"] for row in cohort_rows),
            "complete_rss_at_all_cohorts": all(row["candidate_rss_pass"] for row in cohort_rows),
            "complete_speed_lead": False,
            "wall_claim_admitted": False,
        },
        "historical_context": {
            "shared_bsgs_1024_seconds": historical_bsgs["full"] / 1e9,
            "mixed_ic_1024_seconds": historical_audit["same_runner_ns"]["ic_full"] / 1e9,
            "rho_unfolded_1024_seconds": historical_audit["same_runner_ns"]["rho_unfolded_full"] / 1e9,
            "same_runner_w8_signed_bsgs_seconds": w8_matched["means_ms"]["bsgs"] / 1000,
            "same_runner_w8_old_ic_seconds": w8_matched["means_ms"]["old_generic_ic"] / 1000,
            "same_runner_w8_ternary_ic_seconds": w8_matched["means_ms"]["ternary_generic_ic"] / 1000,
            "w8_complete_group_additions": w8_complete["ec_operations"]["total_group_additions"],
            "candidate_to_w8_complete_add_ratio": rounded(
                online_1024["fully_charged_point_add_calls"]
                / w8_complete["ec_operations"]["total_group_additions"]
            ),
            "comparison_boundary": "historical rows are cross-run context, not matched wall evidence",
        },
        "decision": {
            "explicit_sparse_kummer_and_mtdd_exhausted": True,
            "stage_constant_retained_but_complete_lead_rejected": True,
            "materialized_b31_support_should_continue": False,
            "sat_encodings_exhausted_under_registered_caps": True,
            "sat_or_implicit_tensor_universal_lower_bound": False,
            "next_mechanism_requirement": "avoid materializing the B^4 half support and beat cohort-tuned full BSGS setup, work, and memory",
        },
        "independent_replay": {
            "path": str(replay_path.relative_to(study)),
            "sha256": digest(replay_path),
            "all_checks_pass": replay["all_checks_pass"],
            "accepted_relations_replayed": replay["accepted_relations_replayed"],
            "factor_logs_replayed": replay["factor_logs_replayed"],
            "target_logs_replayed": replay["candidate_targets_replayed"]
            + replay["bsgs_targets_replayed"],
        },
        "evidence_sha256": {
            str(path.relative_to(study.parent) if path.is_relative_to(study.parent) else path): digest(path)
            for path in evidence_paths
        },
        "registered": False,
        "checkpoint_s3_admitted": False,
        "pcc": "unverified",
    }
    rendered_json = json.dumps(report, indent=2) + "\n"
    rendered_markdown = markdown(report)
    if arguments.output_json:
        arguments.output_json.write_text(rendered_json, encoding="utf-8")
    else:
        print(rendered_json, end="")
    if arguments.output_markdown:
        arguments.output_markdown.write_text(rendered_markdown, encoding="utf-8")


if __name__ == "__main__":
    main()
