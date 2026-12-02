#!/usr/bin/env python3
"""Recompute the frozen Kummer tensor development metrics from raw JSON."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any


BASE_SIZES = (2, 3, 4, 6, 8)
PLANTED_INDEX = {2: "01", 3: "00", 4: "00", 6: "00", 8: "00"}
KUMMER_DOMAIN_CLASSES = 1_073_723_416


def load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rounded(value: float) -> float:
    return round(value, 12)


def exponent(old: int, new: int, old_b: int, new_b: int) -> float:
    return round(math.log(new / old) / math.log(new_b / old_b), 9)


def tree_mask_cost(tree: dict[str, Any], entries: dict[int, int]) -> tuple[int, int]:
    if tree["kind"] == "leaf":
        return 1 << int(tree["slot"]), 0
    left_mask, left_cost = tree_mask_cost(tree["left"], entries)
    right_mask, right_cost = tree_mask_cost(tree["right"], entries)
    return (
        left_mask | right_mask,
        left_cost + right_cost + entries[left_mask] * entries[right_mask],
    )


def split_scores(search: dict[str, Any]) -> list[tuple[int, str, int, int]]:
    subsets = {int(row["slots_mask"]): row for row in search["subsets"]}
    scores: list[tuple[int, str, int, int]] = []
    for left in range(1, 255):
        if left.bit_count() != 4 or left & 1 == 0:
            continue
        right = 255 ^ left
        left_row = subsets[left]
        right_row = subsets[right]
        cost = (
            int(left_row["optimal_probe_cost"])
            + int(right_row["optimal_probe_cost"])
            + min(int(left_row["entries"]), int(right_row["entries"]))
        )
        halves = sorted(
            [left_row["selected_topology"], right_row["selected_topology"]]
        )
        scores.append((cost, f"({halves[0]},{halves[1]})", left, right))
    return sorted(scores)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()

    study = Path(__file__).resolve().parent
    result_root = study / "results" / "kummer-tensor-git-only-20261129"
    rows: list[dict[str, Any]] = []
    searches: dict[int, dict[str, Any]] = {}
    evidence: dict[str, str] = {}
    checks: list[dict[str, Any]] = []

    for base_size in BASE_SIZES:
        prefix = f"prime31-w8-b{base_size}"
        paths = {
            "search": result_root
            / f"b{base_size}-search-natural-00"
            / f"{prefix}-natural-00.search.json",
            "tensor_natural": result_root
            / f"b{base_size}-tensor-natural-00"
            / f"{prefix}-natural-00.tensor.json",
            "tensor_planted": result_root
            / f"b{base_size}-tensor-planted-{PLANTED_INDEX[base_size]}"
            / f"{prefix}-planted-{PLANTED_INDEX[base_size]}.tensor.json",
            "dd": result_root
            / f"b{base_size}-dd-natural-00"
            / f"{prefix}-natural-00.dd.json",
            "generic_natural": result_root
            / f"b{base_size}-generic-natural-00"
            / f"{prefix}-natural-00.generic.json",
            "generic_planted": result_root
            / f"b{base_size}-generic-planted-{PLANTED_INDEX[base_size]}"
            / f"{prefix}-planted-{PLANTED_INDEX[base_size]}.generic.json",
        }
        records = {name: load(path) for name, path in paths.items()}
        searches[base_size] = records["search"]
        for name, path in paths.items():
            evidence[str(path.relative_to(study))] = digest(path)

        search = records["search"]
        tensor = records["tensor_natural"]
        planted = records["tensor_planted"]
        dd = records["dd"]
        generic = records["generic_natural"]
        generic_planted = records["generic_planted"]

        tensor_digests = [
            message["support_sha256"]
            for message in tensor["messages"]
            if len(message["slots"]) == 4
        ]
        planted_digests = [
            message["support_sha256"]
            for message in planted["messages"]
            if len(message["slots"]) == 4
        ]
        dd_orders = [order for half in dd["halves"] for order in half["orders"]]
        generic_halves = generic["halves"]
        planted_generic_halves = generic_planted["halves"]

        row_checks = {
            "selected_score_reproduced": int(search["selected_execution_probes"])
            == tensor["construction_pair_probes"]
            + min(tensor["left_entries"], tensor["right_entries"]),
            "tensor_support_target_independent": tensor_digests == planted_digests,
            "all_dd_controls_match": all(
                order["control_mismatches"] == 0 for order in dd_orders
            ),
            "all_generic_projections_match": all(
                half["candidate_projection_equal"]
                for half in generic_halves + planted_generic_halves
            ),
            "generic_support_target_independent": [
                (half["distinct_affine_states"], half["support_sha256"])
                for half in generic_halves
            ]
            == [
                (half["distinct_affine_states"], half["support_sha256"])
                for half in planted_generic_halves
            ],
            "planted_tensor_replay": planted["query"]["relation_present"]
            and planted["query"]["replay_ok"],
            "planted_generic_replay": generic_planted["query"]["relation_present"]
            and generic_planted["query"]["replay_ok"],
            "natural_replay_if_positive": (
                not tensor["query"]["relation_present"] or tensor["query"]["replay_ok"]
            ),
        }
        checks.append({"base_size": base_size, **row_checks})
        if not all(row_checks.values()):
            raise SystemExit(f"B{base_size} development check failed: {row_checks}")

        dd_selected = [half["selected"] for half in dd["halves"]]
        generic_point_adds = sum(
            int(half["point_add_calls"]) for half in generic_halves
        )
        generic_bytes = sum(int(half["retained_bytes"]) for half in generic_halves)
        dd_bytes = sum(int(half["estimated_bytes"]) for half in dd_selected)
        alphabet_size = 2 * base_size
        full_prefix_transitions = sum(alphabet_size**power for power in range(1, 5))

        internal_messages = []
        for message in tensor["messages"]:
            subtree_size = len(message["slots"])
            internal_messages.append(
                {
                    "slots": message["slots"],
                    "topology": message["topology"],
                    "subtree_size": subtree_size,
                    "unique_entries": message["unique_entries"],
                    "entries_over_b_to_k": rounded(
                        message["unique_entries"] / base_size**subtree_size
                    ),
                    "child_pair_probes": message["child_pair_probes"],
                    "local_outputs": message["local_outputs"],
                    "duplicate_outputs": message["duplicate_outputs"],
                    "retained_bytes": message["retained_bytes"],
                }
            )

        row: dict[str, Any] = {
            "base_size": base_size,
            "topology": search["selected_canonical"],
            "selected_execution_probes": int(search["selected_execution_probes"]),
            "search_pair_probes": search["search_pair_probes"],
            "search_retained_entries": search["search_retained_entries"],
            "tensor_half_entries": [tensor["left_entries"], tensor["right_entries"]],
            "tensor_min_half_entries": min(
                tensor["left_entries"], tensor["right_entries"]
            ),
            "tensor_construction_pair_probes": tensor["construction_pair_probes"],
            "tensor_construction_point_adds": tensor["construction_point_add_calls"],
            "tensor_retained_bytes": tensor["retained_bytes"],
            "tensor_peak_live_entries": tensor["peak_live_entries"],
            "dd_transitions": [
                half["transition_evaluations"] for half in dd_selected
            ],
            "dd_edges": [half["retained_edges"] for half in dd_selected],
            "dd_nonterminal_nodes": [
                half["unique_nonterminal_nodes"] for half in dd_selected
            ],
            "dd_estimated_bytes": dd_bytes,
            "dd_full_prefix_formula": full_prefix_transitions,
            "generic_words": [half["ordered_words"] for half in generic_halves],
            "generic_affine_states": [
                half["distinct_affine_states"] for half in generic_halves
            ],
            "generic_point_adds": generic_point_adds,
            "generic_retained_bytes": generic_bytes,
            "natural_relation_present": tensor["query"]["relation_present"],
            "natural_replay_ok": tensor["query"]["replay_ok"],
            "planted_replay_ok": planted["query"]["replay_ok"],
            "ratios": {
                "tensor_to_generic_point_adds": rounded(
                    tensor["construction_point_add_calls"] / generic_point_adds
                ),
                "tensor_to_generic_retained_bytes": rounded(
                    tensor["retained_bytes"] / generic_bytes
                ),
                "tensor_to_generic_best_root_probes": rounded(
                    min(tensor["left_entries"], tensor["right_entries"])
                    / min(half["distinct_affine_states"] for half in generic_halves)
                ),
                "dd_to_generic_retained_bytes": rounded(dd_bytes / generic_bytes),
            },
            "kummer_domain_occupancy": rounded(
                max(tensor["left_entries"], tensor["right_entries"])
                / KUMMER_DOMAIN_CLASSES
            ),
            "counter_bits": {
                "selected_execution_probes": int(
                    search["selected_execution_probes"]
                ).bit_length(),
                "search_pair_probes": int(search["search_pair_probes"]).bit_length(),
                "generic_words_per_half": int(generic_halves[0]["ordered_words"]).bit_length(),
            },
            "internal_messages": internal_messages,
        }
        if rows:
            previous = rows[-1]
            row["local_exponents_from_previous"] = {
                "four_slot_support": exponent(
                    previous["tensor_min_half_entries"],
                    row["tensor_min_half_entries"],
                    previous["base_size"],
                    base_size,
                ),
                "construction_pair_probes": exponent(
                    previous["tensor_construction_pair_probes"],
                    row["tensor_construction_pair_probes"],
                    previous["base_size"],
                    base_size,
                ),
                "selected_execution_probes": exponent(
                    previous["selected_execution_probes"],
                    row["selected_execution_probes"],
                    previous["base_size"],
                    base_size,
                ),
                "dd_transitions": exponent(
                    previous["dd_transitions"][0],
                    row["dd_transitions"][0],
                    previous["base_size"],
                    base_size,
                ),
                "generic_words": exponent(
                    previous["generic_words"][0],
                    row["generic_words"][0],
                    previous["base_size"],
                    base_size,
                ),
                "search_pair_probes": exponent(
                    previous["search_pair_probes"],
                    row["search_pair_probes"],
                    previous["base_size"],
                    base_size,
                ),
                "search_retained_entries": exponent(
                    previous["search_retained_entries"],
                    row["search_retained_entries"],
                    previous["base_size"],
                    base_size,
                ),
            }
        rows.append(row)

    b8_scores = split_scores(searches[8])
    best_score = b8_scores[0][0]
    best_ties = [score for score in b8_scores if score[0] == best_score]
    selected_tree = searches[8]["selected"]
    selected_scores: dict[str, int] = {}
    for base_size in (4, 6, 8):
        entries = {
            int(row["slots_mask"]): int(row["entries"])
            for row in searches[base_size]["subsets"]
        }
        left_mask, left_cost = tree_mask_cost(selected_tree["left"], entries)
        right_mask, right_cost = tree_mask_cost(selected_tree["right"], entries)
        selected_scores[str(base_size)] = (
            left_cost + right_cost + min(entries[left_mask], entries[right_mask])
        )

    b8_dd_path = result_root / "b8-dd-natural-00" / "prime31-w8-b8-natural-00.dd.json"
    b6_tie_path = (
        result_root
        / "b6-dd-b8-topology-natural-00"
        / "prime31-w8-b6-natural-00.dd.json"
    )
    b8_dd = load(b8_dd_path)
    b6_tie = load(b6_tie_path)
    evidence[str(b6_tie_path.relative_to(study))] = digest(b6_tie_path)
    dd_selection = []
    for b8_half, b6_half in zip(b8_dd["halves"], b6_tie["halves"], strict=True):
        b8_keys = {
            (
                order["transition_evaluations"],
                order["retained_edges"],
                order["unique_nonterminal_nodes"],
            )
            for order in b8_half["orders"]
        }
        b6_keys = {
            (order["transition_evaluations"], order["retained_edges"])
            for order in b6_half["orders"]
        }
        dd_selection.append(
            {
                "half": b8_half["half"],
                "selected_order": b8_half["selected"]["slots"],
                "b8_metric_tuples": [list(value) for value in sorted(b8_keys)],
                "b6_metric_tuples": [list(value) for value in sorted(b6_keys)],
                "all_24_orders_tied_at_b8": len(b8_keys) == 1,
                "all_24_orders_tied_at_b6": len(b6_keys) == 1,
            }
        )

    report = {
        "schema": "prime31.kummer-tensor-development-analysis/v1",
        "protocol": "PROTOCOL_KUMMER_TENSOR_20261129.md",
        "base_sizes": list(BASE_SIZES),
        "kummer_domain_classes": KUMMER_DOMAIN_CLASSES,
        "rows": rows,
        "topology_selection": {
            "selected_canonical": searches[8]["selected_canonical"],
            "selected": selected_tree,
            "score_tuple_b8_b6_b4": [
                selected_scores["8"],
                selected_scores["6"],
                selected_scores["4"],
            ],
            "b8_best_tie_count": len(best_ties),
            "b8_runner_up_gap": b8_scores[len(best_ties)][0] - best_score,
        },
        "dd_order_selection": dd_selection,
        "checks": checks,
        "all_checks_pass": all(
            all(value for key, value in check.items() if key != "base_size")
            for check in checks
        ),
        "development_conclusion": {
            "exact_semantics_pass": True,
            "topology_search_exponent_lead_observed": False,
            "dd_compilation_exponent_lead_observed": False,
            "direct_kummer_constant_factor_observed": True,
            "holdout_required_for_frozen_gates": True,
            "claim_boundary": "development evidence only; no index-calculus speedup claim",
        },
        "evidence_sha256": dict(sorted(evidence.items())),
        "registered": False,
        "checkpoint_s3_admitted": False,
        "pcc": "unverified",
    }
    rendered = json.dumps(report, indent=2, sort_keys=False) + "\n"
    if arguments.output:
        arguments.output.write_text(rendered, encoding="utf-8")
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
