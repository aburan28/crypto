#!/usr/bin/env python3
"""Recompute frozen held-out Kummer tensor gates from raw Git evidence."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any


BASE_SIZES = (12, 16, 31)
KUMMER_DOMAIN_CLASSES = 1_073_723_416
EXPECTED_TOPOLOGY = "(((0,1),(2,7)),((3,4),(5,6)))"
EXPECTED_DD_ORDERS = ([0, 1, 2, 7], [3, 4, 5, 6])


def load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def evidence_label(path: Path, study: Path) -> str:
    try:
        return str(path.relative_to(study))
    except ValueError:
        return str(path)


def exponent(old: int, new: int, old_b: int, new_b: int) -> float:
    return round(math.log(new / old) / math.log(new_b / old_b), 9)


def rounded(value: float) -> float:
    return round(value, 12)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    parser.add_argument("--independent-replay", type=Path)
    arguments = parser.parse_args()

    study = Path(__file__).resolve().parent
    root = study / "results" / "kummer-tensor-git-only-20261129"
    replay_path = arguments.independent_replay or root / "holdout-independent-replay-v1.json"
    replay = load(replay_path)
    if replay.get("schema") != "prime31.kummer-tensor-independent-holdout-replay/v1" or not replay.get("all_checks_pass"):
        raise SystemExit("independent held-out replay is absent or failed")

    evidence: dict[str, str] = {evidence_label(replay_path, study): digest(replay_path)}
    rows: list[dict[str, Any]] = []
    raw: dict[int, dict[str, dict[str, Any]]] = {}

    for base_size in BASE_SIZES:
        prefix = f"prime31-w8-b{base_size}"
        paths = {
            "tensor_natural": root / f"b{base_size}-tensor-natural-00" / f"{prefix}-natural-00.tensor.json",
            "tensor_planted": root / f"b{base_size}-tensor-planted-00" / f"{prefix}-planted-00.tensor.json",
            "tensor_resource": root / f"b{base_size}-tensor-natural-00" / f"{prefix}-natural-00.tensor.resource.json",
            "generic_natural": root / f"b{base_size}-generic-natural-00" / f"{prefix}-natural-00.generic.json",
            "generic_planted": root / f"b{base_size}-generic-planted-00" / f"{prefix}-planted-00.generic.json",
            "generic_resource": root / f"b{base_size}-generic-natural-00" / f"{prefix}-natural-00.generic.resource.json",
            "dd": root / f"b{base_size}-dd-run-natural-00" / f"{prefix}-natural-00.dd-run.json",
            "dd_resource": root / f"b{base_size}-dd-run-natural-00" / f"{prefix}-natural-00.dd-run.resource.json",
        }
        records = {name: load(path) for name, path in paths.items()}
        raw[base_size] = records
        for path in paths.values():
            evidence[str(path.relative_to(study))] = digest(path)

        tensor = records["tensor_natural"]
        tensor_planted = records["tensor_planted"]
        generic = records["generic_natural"]
        generic_planted = records["generic_planted"]
        dd = records["dd"]
        dd_selected = [half["selected"] for half in dd["halves"]]
        tensor_four = [message for message in tensor["messages"] if len(message["slots"]) == 4]
        tensor_planted_four = [message for message in tensor_planted["messages"] if len(message["slots"]) == 4]
        generic_adds = sum(int(half["point_add_calls"]) for half in generic["halves"])
        generic_bytes = sum(int(half["retained_bytes"]) for half in generic["halves"])

        checks = {
            "frozen_topology": tensor["topology_canonical"] == tensor_planted["topology_canonical"] == EXPECTED_TOPOLOGY,
            "target_independent_tensor_support": [
                (row["slots"], row["unique_entries"], row["support_sha256"])
                for row in tensor_four
            ] == [
                (row["slots"], row["unique_entries"], row["support_sha256"])
                for row in tensor_planted_four
            ],
            "target_independent_generic_support": [
                (row["slots"], row["distinct_affine_states"], row["support_sha256"])
                for row in generic["halves"]
            ] == [
                (row["slots"], row["distinct_affine_states"], row["support_sha256"])
                for row in generic_planted["halves"]
            ],
            "generic_projections_match": all(
                row["candidate_projection_equal"]
                for row in generic["halves"] + generic_planted["halves"]
            ),
            "all_witnesses_replay": all(
                report["query"]["relation_present"] and report["query"]["replay_ok"]
                for report in (tensor, tensor_planted, generic, generic_planted)
            ),
            "dd_frozen_orders": all(
                half["orders_scored"] == 1
                and len(half["orders"]) == 1
                and half["selected"]["slots"] == EXPECTED_DD_ORDERS[index]
                for index, half in enumerate(dd["halves"])
            ),
            "dd_no_development_control": all(
                not row["control_executed"] and row["control_words"] == 0
                for row in dd_selected
            ),
            "dd_terminals_match_tensor": [row["unique_terminals"] for row in dd_selected]
            == [tensor["left_entries"], tensor["right_entries"]],
            "processes_succeeded": all(
                records[name]["exit_status"] == 0
                for name in ("tensor_resource", "generic_resource", "dd_resource")
            ),
        }
        if not all(checks.values()):
            raise SystemExit(f"B{base_size} held-out check failed: {checks}")

        candidate_rss = int(records["tensor_resource"]["max_rss_kib"])
        generic_rss = int(records["generic_resource"]["max_rss_kib"])
        row: dict[str, Any] = {
            "base_size": base_size,
            "topology": tensor["topology_canonical"],
            "tensor_half_entries": [tensor["left_entries"], tensor["right_entries"]],
            "tensor_construction_pair_probes": tensor["construction_pair_probes"],
            "tensor_construction_point_add_calls": tensor["construction_point_add_calls"],
            "tensor_retained_bytes": tensor["retained_bytes"],
            "tensor_peak_rss_kib": candidate_rss,
            "tensor_root_compatibility_probes": tensor["query"]["compatibility_probes"],
            "tensor_lookup_hits": tensor["query"]["lookup_hits"],
            "dd_transitions": [row["transition_evaluations"] for row in dd_selected],
            "dd_edges": [row["retained_edges"] for row in dd_selected],
            "dd_peak_rss_kib": int(records["dd_resource"]["max_rss_kib"]),
            "generic_affine_states": [row["distinct_affine_states"] for row in generic["halves"]],
            "generic_point_add_calls": generic_adds,
            "generic_retained_bytes": generic_bytes,
            "generic_peak_rss_kib": generic_rss,
            "generic_fair_root_probes": min(row["distinct_affine_states"] for row in generic["halves"]),
            "ratios": {
                "tensor_to_generic_point_add_calls": rounded(tensor["construction_point_add_calls"] / generic_adds),
                "tensor_to_generic_retained_bytes": rounded(tensor["retained_bytes"] / generic_bytes),
                "tensor_to_generic_peak_rss": rounded(candidate_rss / generic_rss),
                "tensor_to_generic_fair_root_probes": rounded(tensor["query"]["compatibility_probes"] / min(row["distinct_affine_states"] for row in generic["halves"])),
                "tensor_to_generic_wall_descriptive": rounded(records["tensor_resource"]["elapsed_seconds"] / records["generic_resource"]["elapsed_seconds"]),
            },
            "kummer_domain_occupancy": [
                rounded(tensor["left_entries"] / KUMMER_DOMAIN_CLASSES),
                rounded(tensor["right_entries"] / KUMMER_DOMAIN_CLASSES),
            ],
            "checks": checks,
        }
        if rows:
            prior = rows[-1]
            row["local_exponents_from_previous"] = {
                "tensor_support": [
                    exponent(prior["tensor_half_entries"][index], row["tensor_half_entries"][index], prior["base_size"], base_size)
                    for index in range(2)
                ],
                "construction_pair_probes": exponent(prior["tensor_construction_pair_probes"], row["tensor_construction_pair_probes"], prior["base_size"], base_size),
                "dd_transitions": [
                    exponent(prior["dd_transitions"][index], row["dd_transitions"][index], prior["base_size"], base_size)
                    for index in range(2)
                ],
            }
        rows.append(row)

    structural_intervals = []
    dd_intervals = []
    for row in rows[1:]:
        exponents = row["local_exponents_from_previous"]
        occupancy_ok = all(value < 1 / 32 for value in row["kummer_domain_occupancy"])
        structural_intervals.append(
            all(value < 3.75 for value in exponents["tensor_support"])
            and exponents["construction_pair_probes"] < 3.75
            and occupancy_ok
        )
        dd_intervals.append(
            all(value < 3.75 for value in exponents["dd_transitions"])
            and occupancy_ok
        )

    constant_rows = [row for row in rows if row["base_size"] in (16, 31)]
    constant_factor_pass = all(
        row["ratios"]["tensor_to_generic_peak_rss"] <= 0.5
        and row["ratios"]["tensor_to_generic_point_add_calls"] <= 0.5
        for row in constant_rows
    )
    report = {
        "schema": "prime31.kummer-tensor-holdout-analysis/v1",
        "protocol": "PROTOCOL_KUMMER_TENSOR_20261129.md",
        "amendment": "amendment-kummer-tensor-holdout-v1.json",
        "base_sizes": list(BASE_SIZES),
        "rows": rows,
        "gates": {
            "structural_interval_passes": structural_intervals,
            "structural_gate_pass": all(structural_intervals),
            "dd_interval_passes": dd_intervals,
            "dd_gate_pass": all(dd_intervals),
            "constant_factor_b16_b31_pass": constant_factor_pass,
            "constant_factor_metric": "same primitive Curve::point_add call count plus measured process peak RSS",
        },
        "decision": {
            "explicit_sparse_kummer_structural_lead_survives": all(structural_intervals),
            "ordered_mtdd_structural_lead_survives": all(dd_intervals),
            "stage_constant_factor_survives": constant_factor_pass,
            "next_gate": "complete rank-31 relation collection, sparse linear algebra, and cold/64/1024 target accounting",
            "claim_boundary": "no asymptotic lower bound and no complete ECDLP speedup claim",
        },
        "independent_replay": {
            "path": evidence_label(replay_path, study),
            "sha256": digest(replay_path),
            "all_checks_pass": True,
            "witnesses_replayed": replay["witnesses_replayed"],
        },
        "evidence_sha256": dict(sorted(evidence.items())),
        "registered": False,
        "checkpoint_s3_admitted": False,
        "pcc": "unverified",
    }
    rendered = json.dumps(report, indent=2) + "\n"
    if arguments.output:
        arguments.output.write_text(rendered, encoding="utf-8")
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
