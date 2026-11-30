#!/usr/bin/env python3
"""Independent verifier for the frozen H116 affine-torsor census.

The pre-run ``--selftest`` path evaluates only AGL(2,2).  The ``--verify``
path independently recomputes the complete AGL(2,Z/4) conjugacy census and is
reserved for the merged, manually dispatched custody workflow.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

PROTOCOL_ID = "H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-001"

Point = tuple[int, int]
Matrix = tuple[int, int, int, int]
Affine = tuple[int, int, int, int, int, int]


def add(left: int, right: int, modulus: int) -> int:
    return (left + right) % modulus


def multiply(left: int, right: int, modulus: int) -> int:
    return (left * right) % modulus


def scalar_inverse(value: int, modulus: int) -> int:
    for candidate in range(modulus):
        if multiply(value, candidate, modulus) == 1:
            return candidate
    raise ValueError("scalar is not a unit")


def determinant(matrix: Matrix, modulus: int) -> int:
    a, b, c, d = matrix
    return (a * d - b * c) % modulus


def matrix_apply(matrix: Matrix, point: Point, modulus: int) -> Point:
    a, b, c, d = matrix
    x, y = point
    return ((a * x + b * y) % modulus, (c * x + d * y) % modulus)


def matrix_compose(left: Matrix, right: Matrix, modulus: int) -> Matrix:
    a, b, c, d = left
    e, f, g, h = right
    return (
        (a * e + b * g) % modulus,
        (a * f + b * h) % modulus,
        (c * e + d * g) % modulus,
        (c * f + d * h) % modulus,
    )


def matrix_inverse(matrix: Matrix, modulus: int) -> Matrix:
    a, b, c, d = matrix
    inverse_determinant = scalar_inverse(determinant(matrix, modulus), modulus)
    return (
        inverse_determinant * d % modulus,
        -inverse_determinant * b % modulus,
        -inverse_determinant * c % modulus,
        inverse_determinant * a % modulus,
    )


def affine_matrix(element: Affine) -> Matrix:
    return element[:4]  # type: ignore[return-value]


def affine_translation(element: Affine) -> Point:
    return element[4:]  # type: ignore[return-value]


def affine_apply(element: Affine, point: Point, modulus: int) -> Point:
    x, y = matrix_apply(affine_matrix(element), point, modulus)
    u, v = affine_translation(element)
    return (add(x, u, modulus), add(y, v, modulus))


def affine_compose(left: Affine, right: Affine, modulus: int) -> Affine:
    matrix = matrix_compose(affine_matrix(left), affine_matrix(right), modulus)
    moved = matrix_apply(affine_matrix(left), affine_translation(right), modulus)
    u, v = affine_translation(left)
    return (*matrix, add(moved[0], u, modulus), add(moved[1], v, modulus))


def affine_inverse(element: Affine, modulus: int) -> Affine:
    matrix = matrix_inverse(affine_matrix(element), modulus)
    moved = matrix_apply(matrix, affine_translation(element), modulus)
    return (*matrix, (-moved[0]) % modulus, (-moved[1]) % modulus)


def affine_reduce(element: Affine, modulus: int) -> Affine:
    return tuple(value % modulus for value in element)  # type: ignore[return-value]


def points(modulus: int) -> list[Point]:
    return [(first, second) for first in range(modulus) for second in range(modulus)]


def point_index(point: Point, modulus: int) -> int:
    return point[0] * modulus + point[1]


def enumerate_matrices(modulus: int) -> list[Matrix]:
    matrices: list[Matrix] = []
    for a in range(modulus):
        for b in range(modulus):
            for c in range(modulus):
                for d in range(modulus):
                    matrix = (a, b, c, d)
                    try:
                        scalar_inverse(determinant(matrix, modulus), modulus)
                    except ValueError:
                        continue
                    matrices.append(matrix)
    return matrices


def enumerate_affine(modulus: int) -> list[Affine]:
    return sorted(
        (*matrix, *translation)
        for matrix in enumerate_matrices(modulus)
        for translation in points(modulus)
    )


def action_permutation(element: Affine, modulus: int) -> list[int]:
    permutation = [point_index(affine_apply(element, point, modulus), modulus) for point in points(modulus)]
    if sorted(permutation) != list(range(modulus * modulus)):
        raise ValueError("affine action is not a permutation")
    return permutation


def permutation_cycles(permutation: list[int]) -> list[list[int]]:
    seen = [False] * len(permutation)
    cycles: list[list[int]] = []
    for start in range(len(permutation)):
        if seen[start]:
            continue
        cycle: list[int] = []
        current = start
        while not seen[current]:
            seen[current] = True
            cycle.append(current)
            current = permutation[current]
        if current != start:
            raise ValueError("permutation traversal entered an earlier cycle")
        cycles.append(cycle)
    return sorted(cycles, key=lambda cycle: (len(cycle), cycle[0]))


def format_counts(cycles: list[list[int]]) -> str:
    counts = Counter(map(len, cycles))
    return ",".join(f"{length}x{counts[length]}" for length in sorted(counts))


def full_cycle_type(element: Affine, modulus: int) -> str:
    return format_counts(permutation_cycles(action_permutation(element, modulus)))


def quotient_decorated_signature(element: Affine, modulus: int) -> str:
    if modulus < 4 or modulus % 2:
        raise ValueError("quotient signature requires an even modulus at least four")
    quotient_modulus = modulus // 2
    full_points = points(modulus)
    full_cycles = permutation_cycles(action_permutation(element, modulus))
    quotient_cycles = permutation_cycles(
        action_permutation(affine_reduce(element, quotient_modulus), quotient_modulus)
    )

    quotient_orbit_of: dict[int, int] = {}
    for orbit_index, orbit in enumerate(quotient_cycles):
        for point in orbit:
            quotient_orbit_of[point] = orbit_index
    if len(quotient_orbit_of) != quotient_modulus * quotient_modulus:
        raise ValueError("quotient orbit lookup is incomplete")

    leaf_counts: list[Counter[int]] = [Counter() for _ in quotient_cycles]
    for cycle in full_cycles:
        first = full_points[cycle[0]]
        quotient_point = (first[0] % quotient_modulus, first[1] % quotient_modulus)
        orbit_index = quotient_orbit_of[point_index(quotient_point, quotient_modulus)]
        for full_index in cycle:
            point = full_points[full_index]
            quotient = (point[0] % quotient_modulus, point[1] % quotient_modulus)
            if quotient_orbit_of[point_index(quotient, quotient_modulus)] != orbit_index:
                raise ValueError("a leaf cycle crosses quotient orbits")
        leaf_counts[orbit_index][len(cycle)] += 1

    fiber_size = (modulus // quotient_modulus) ** 2
    profiles: list[str] = []
    for orbit_index, orbit in enumerate(quotient_cycles):
        counts = leaf_counts[orbit_index]
        weighted = sum(length * count for length, count in counts.items())
        if weighted != fiber_size * len(orbit):
            raise ValueError("quotient profile does not partition its leaf fibers")
        formatted = ",".join(f"{length}x{counts[length]}" for length in sorted(counts))
        profiles.append(f"q{len(orbit)}[{formatted}]")
    return f"full={format_counts(full_cycles)}|parents={';'.join(sorted(profiles))}"


def validate_group(elements: list[Affine], modulus: int) -> None:
    identity: Affine = (1, 0, 0, 1, 0, 0)
    element_set = set(elements)
    if len(element_set) != len(elements):
        raise ValueError("affine enumeration contains duplicates")
    for element in elements:
        inverse = affine_inverse(element, modulus)
        if affine_compose(element, inverse, modulus) != identity:
            raise ValueError("right affine inverse identity failed")
        if affine_compose(inverse, element, modulus) != identity:
            raise ValueError("left affine inverse identity failed")
        if inverse not in element_set:
            raise ValueError("affine inverse is absent from the enumeration")
        action_permutation(element, modulus)
        if modulus >= 4:
            quotient_modulus = modulus // 2
            reduced = affine_reduce(element, quotient_modulus)
            for point in points(modulus):
                acted = affine_apply(element, point, modulus)
                quotient_point = (point[0] % quotient_modulus, point[1] % quotient_modulus)
                quotient_acted = (acted[0] % quotient_modulus, acted[1] % quotient_modulus)
                if affine_apply(reduced, quotient_point, quotient_modulus) != quotient_acted:
                    raise ValueError("affine action does not commute with reduction")


def format_representative(element: Affine) -> dict[str, Any]:
    a, b, c, d, u, v = element
    return {"m": [[a, b], [c, d]], "c": [u, v]}


def census(modulus: int, quotient_signature: bool) -> dict[str, Any]:
    matrices = enumerate_matrices(modulus)
    elements = enumerate_affine(modulus)
    validate_group(elements, modulus)
    element_index = {element: index for index, element in enumerate(elements)}
    inverses = [affine_inverse(element, modulus) for element in elements]
    signatures = [
        quotient_decorated_signature(element, modulus)
        if quotient_signature
        else full_cycle_type(element, modulus)
        for element in elements
    ]
    full_cycle_types = {full_cycle_type(element, modulus) for element in elements}

    unassigned = set(range(len(elements)))
    classes: list[dict[str, Any]] = []
    while unassigned:
        representative_index = min(unassigned)
        representative = elements[representative_index]
        members: set[int] = set()
        for conjugator, conjugator_inverse in zip(elements, inverses, strict=True):
            conjugate = affine_compose(
                affine_compose(conjugator, representative, modulus),
                conjugator_inverse,
                modulus,
            )
            members.add(element_index[conjugate])
        if representative_index not in members:
            raise ValueError("conjugacy class omits its representative")
        signature = signatures[representative_index]
        if any(signatures[index] != signature for index in members):
            raise ValueError("signature is not conjugacy invariant")
        if any(index not in unassigned for index in members):
            raise ValueError("conjugacy classes overlap")
        unassigned.difference_update(members)
        classes.append(
            {"representative": representative, "members": sorted(members), "signature": signature}
        )

    if sum(len(record["members"]) for record in classes) != len(elements):
        raise ValueError("conjugacy classes do not partition the affine group")
    signature_classes: dict[str, list[int]] = defaultdict(list)
    for class_index, record in enumerate(classes):
        signature_classes[record["signature"]].append(class_index)

    collisions: list[dict[str, Any]] = []
    collision_pairs = 0
    for signature in sorted(signature_classes):
        class_indices = signature_classes[signature]
        if len(class_indices) <= 1:
            continue
        collision_pairs += len(class_indices) * (len(class_indices) - 1) // 2
        collisions.append(
            {
                "signature": signature,
                "classes": [
                    {
                        "class_id": class_index,
                        "size": len(classes[class_index]["members"]),
                        "representative": format_representative(classes[class_index]["representative"]),
                    }
                    for class_index in class_indices
                ],
            }
        )

    return {
        "schema": "h116-affine-torsor-conjugacy-result/v1",
        "protocol_id": PROTOCOL_ID,
        "modulus": modulus,
        "matrix_candidates": modulus**4,
        "invertible_matrices": len(matrices),
        "affine_elements": len(elements),
        "conjugacy_classes": len(classes),
        "full_cycle_types": len(full_cycle_types),
        "quotient_decorated_signatures": len(signature_classes),
        "collided_signatures": len(collisions),
        "collision_pairs": collision_pairs,
        "maximum_classes_per_signature": max(map(len, signature_classes.values()), default=0),
        "class_size_checksum": sum(len(record["members"]) for record in classes),
        "conjugator_applications": len(elements) * len(classes),
        "point_evaluations": len(elements) * modulus**2,
        "collisions": collisions,
    }


def selftest() -> None:
    if add(3, 3, 4) != 2 or multiply(3, 3, 4) != 1:
        raise ValueError("modular arithmetic fixture failed")
    if scalar_inverse(3, 4) != 3:
        raise ValueError("unit inverse fixture failed")
    control = census(2, False)
    expected = {
        "invertible_matrices": 6,
        "affine_elements": 24,
        "conjugacy_classes": 5,
        "full_cycle_types": 5,
        "quotient_decorated_signatures": 5,
        "collided_signatures": 0,
        "class_size_checksum": 24,
    }
    observed = {key: control[key] for key in expected}
    if observed != expected:
        raise ValueError(f"AGL(2,2) control failed: {observed!r}")
    print("h116 independent verifier selftest: pass mod2_elements=24 mod2_classes=5 cycle_types=5")


def verify(result_path: Path, output_path: Path) -> None:
    raw = result_path.read_bytes()
    observed = json.loads(raw)
    expected = census(4, True)
    if observed != expected:
        differing = sorted(
            key for key in set(observed) | set(expected) if observed.get(key) != expected.get(key)
        )
        raise ValueError(f"independent census mismatch in fields: {differing}")
    receipt = {
        "schema": "h116-affine-torsor-independent-verification/v1",
        "protocol_id": PROTOCOL_ID,
        "producer_result_sha256": hashlib.sha256(raw).hexdigest(),
        "independent_recomputation": True,
        "matched": True,
        "affine_elements": expected["affine_elements"],
        "conjugacy_classes": expected["conjugacy_classes"],
        "quotient_decorated_signatures": expected["quotient_decorated_signatures"],
        "collided_signatures": expected["collided_signatures"],
    }
    output_path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("h116 independent verifier: pass")


def main() -> None:
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--selftest", action="store_true")
    group.add_argument("--verify", nargs=2, metavar=("RESULT", "RECEIPT"))
    arguments = parser.parse_args()
    if arguments.selftest:
        selftest()
    else:
        result, receipt = arguments.verify
        verify(Path(result), Path(receipt))


if __name__ == "__main__":
    main()
