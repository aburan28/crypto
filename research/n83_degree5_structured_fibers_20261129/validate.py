#!/usr/bin/env python3
"""Independent aggregate validator for the structured degree-five artifact.

This replay intentionally does not claim to re-execute the Rust geometry. It
checks registration, exhaustive denominators, all emitted count identities,
fiber summaries, witnesses, aggregate digests and the producer's zero-failure
flags from the compact certificate.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from statistics import mean

Q = 512
R = 127
CLASS_CANDIDATES = Q * (Q - 1)
PRIMARY_CANDIDATES = (R - 1) * CLASS_CANDIDATES


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def total_variation(counts: list[int]) -> float:
    total = sum(counts)
    expected = total / len(counts)
    return sum(abs(value - expected) for value in counts) / (2.0 * total)


def pearson_uniform(counts: list[int]) -> float:
    total = sum(counts)
    expected = total / len(counts)
    return sum((value - expected) ** 2 / expected for value in counts)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()

    root = Path(__file__).resolve().parent
    certificate = json.loads(args.certificate.read_text())
    checks: dict[str, bool] = {}

    registration = certificate["protocol_registration"]
    checks["protocol_hash"] = sha256(root / "PROTOCOL.md") == registration["PROTOCOL.md"]
    checks["requirements_hash"] = (
        sha256(root / "REQUIREMENTS.md") == registration["REQUIREMENTS.md"]
    )
    checks["schema"] = certificate["schema"] in {
        "crypto.n83-degree5-structured-fiber-audit/v1",
        "crypto.n83-degree5-structured-fiber-audit/v2",
        "crypto.n83-degree5-structured-fiber-audit/compact-v1",
    }
    checks["compact_source_hash"] = (
        certificate["schema"] != "crypto.n83-degree5-structured-fiber-audit/compact-v1"
        or (
            len(certificate.get("source_full_certificate_sha256", "")) == 64
            and certificate.get("compaction", {}).get("removed")
            == "per-label first-witness vectors"
        )
    )
    checks["primary_mode"] = certificate["mode"] == "registered_primary"
    checks["field_and_group"] = (
        certificate["field_degree"] == 9
        and certificate["field_cardinality"] == Q
        and certificate["modulus_nonleading_terms"] == [0, 1]
        and certificate["target_group_order"] == 508
        and certificate["subgroup_order"] == R
        and certificate["cofactor"] == 4
        and certificate["unique_subgroup_multiples"] == R
    )
    checks["primary_denominator"] = (
        certificate["expected_primary_candidates"] == PRIMARY_CANDIDATES
        and certificate["actual_candidates"] == PRIMARY_CANDIDATES
        and certificate["class_start"] == 1
        and certificate["class_count"] == R - 1
        and certificate["k1_count"] == Q - 1
    )

    classes = certificate["classes"]
    checks["scalar_coverage"] = [entry["scalar"] for entry in classes] == list(range(1, R))
    class_checks = []
    actual_tv = []
    random_tv = []
    actual_pearson = []
    random_pearson = []
    first_hit_actual = []
    first_hit_random = []
    aggregate_types: dict[str, int] = {}
    aggregate_digest = hashlib.sha256()

    for entry in classes:
        factor_total = sum(entry["factorization_type_counts"].values())
        two_three = entry["two_plus_three"]
        random = entry["matched_random_control"]
        actual_counts = two_three["counts_by_degree_two_label"]
        random_counts = random["counts_by_degree_two_label"]
        actual_missing = [index for index, value in enumerate(actual_counts) if value == 0]
        random_missing = [index for index, value in enumerate(random_counts) if value == 0]
        actual_hist: dict[str, int] = {}
        random_hist: dict[str, int] = {}
        for value in actual_counts:
            actual_hist[str(value)] = actual_hist.get(str(value), 0) + 1
        for value in random_counts:
            random_hist[str(value)] = random_hist.get(str(value), 0) + 1

        witness_ok = True
        for fiber, counts, first_hits in (
            (two_three, actual_counts, first_hit_actual),
            (random, random_counts, first_hit_random),
        ):
            witnesses = fiber.get("first_witness_by_degree_two_label")
            if witnesses is not None:
                for label, witness in enumerate(witnesses):
                    if witness is None:
                        witness_ok &= counts[label] == 0
                        continue
                    expected_scan = (witness["k1"] - 1) * Q + witness["k0"]
                    witness_ok &= (
                        counts[label] > 0
                        and witness["scan_index"] == expected_scan
                        and 0 <= witness["k0"] < Q
                        and 1 <= witness["k1"] < Q
                    )
                    first_hits.append(witness["scan_index"])
            else:
                witness = fiber["maximum_first_witness"]
                label = witness["label"]
                expected_scan = (witness["k1"] - 1) * Q + witness["k0"]
                witness_ok &= (
                    counts[label] > 0
                    and witness["scan_index"] == expected_scan
                    and 0 <= witness["k0"] < Q
                    and 1 <= witness["k1"] < Q
                )
                first_hits.append(witness["scan_index"])

        class_checks.append(
            entry["candidates"] == CLASS_CANDIDATES
            and entry["admitted_degree_five"] == CLASS_CANDIDATES
            and not entry["rejection_counts"]
            and factor_total == CLASS_CANDIDATES
            and entry["factorization_type_counts"].get("2+3", 0)
            == two_three["total_candidates"]
            and sum(actual_counts) == two_three["total_candidates"]
            and sum(random_counts) == random["total_candidates"]
            and two_three["total_candidates"] == random["total_candidates"]
            and two_three["distinct_labels"] == R - len(actual_missing)
            and random["distinct_labels"] == R - len(random_missing)
            and two_three["missing_labels"] == actual_missing
            and random["missing_labels"] == random_missing
            and two_three["fiber_size_histogram"] == actual_hist
            and random["fiber_size_histogram"] == random_hist
            and entry["reconstruction_failures"] == 0
            and entry["norm_sum_failures"] == 0
            and entry["projected_sum_failures"] == 0
            and witness_ok
        )
        actual_tv.append(total_variation(actual_counts))
        random_tv.append(total_variation(random_counts))
        actual_pearson.append(pearson_uniform(actual_counts))
        random_pearson.append(pearson_uniform(random_counts))
        for signature, count in entry["factorization_type_counts"].items():
            aggregate_types[signature] = aggregate_types.get(signature, 0) + count
        aggregate_digest.update(entry["scalar"].to_bytes(2, "little"))
        aggregate_digest.update(entry["candidate_digest_sha256"].encode())

    checks["every_class"] = all(class_checks)
    checks["aggregate_types"] = aggregate_types == certificate["aggregate_factorization_type_counts"]
    checks["aggregate_two_plus_three"] = (
        sum(entry["two_plus_three"]["total_candidates"] for entry in classes)
        == certificate["aggregate_two_plus_three_candidates"]
        == certificate["aggregate_random_two_plus_three_candidates"]
    )
    checks["aggregate_digest"] = (
        aggregate_digest.hexdigest() == certificate["aggregate_class_digest_sha256"]
    )
    checks["producer_flags"] = (
        certificate["status"] == "pass"
        and certificate["all_reconstruction_checks_pass"]
        and certificate["all_norm_sum_checks_pass"]
        and certificate["all_projected_sum_checks_pass"]
        and certificate["exhaustive_primary_completed"]
    )

    result = {
        "schema": "crypto.n83-degree5-structured-fiber-validation/v1",
        "status": "pass" if all(checks.values()) else "fail",
        "claim_scope": "independent aggregate replay of compact producer certificate; geometry not re-executed; pcc_unverified",
        "certificate": str(args.certificate),
        "certificate_sha256": sha256(args.certificate),
        "checks": checks,
        "metrics": {
            "classes": len(classes),
            "candidates": certificate["actual_candidates"],
            "two_plus_three_candidates": certificate["aggregate_two_plus_three_candidates"],
            "actual_mean_total_variation_from_uniform": mean(actual_tv),
            "random_mean_total_variation_from_uniform": mean(random_tv),
            "actual_mean_pearson_uniform": mean(actual_pearson),
            "random_mean_pearson_uniform": mean(random_pearson),
            "actual_max_first_hit": max(first_hit_actual),
            "random_max_first_hit": max(first_hit_random),
        },
    }
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")
    if result["status"] != "pass":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
