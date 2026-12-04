#!/usr/bin/env python3
"""Recheck the deterministic A5/A8/A9 desk calculations.

This checker deliberately uses only the Python standard library.  It consumes
the committed S5 support summary from the earlier A9 experiment; that summary
was independently regenerated in this session with python-flint 0.8.0 and
SciPy, but those packages are not needed for replay.
"""

from __future__ import annotations

import ast
import itertools
import json
import math
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
S5_SUMMARY = (
    ROOT
    / "research/prime_field_ic_closure_20261112/bkk_a9_msolve_20261118"
    / "out/check_semaev.txt"
)


def permanent(matrix: list[list[int]]) -> int:
    """Exact permanent by permutations; dimensions here are at most five."""

    n = len(matrix)
    assert all(len(row) == n for row in matrix)
    return sum(
        math.prod(matrix[row][column] for row, column in enumerate(perm))
        for perm in itertools.permutations(range(n))
    )


def s5_bound() -> dict[str, object]:
    text = S5_SUMMARY.read_text(encoding="utf-8")
    match = re.search(r"S5\(xR fixed\) terms (\d+) degs (\[[^\n]+\]) tot (\d+)", text)
    if match is None:
        raise ValueError(f"cannot parse S5 summary: {S5_SUMMARY}")
    terms = int(match.group(1))
    degrees = ast.literal_eval(match.group(2))
    total_degree = int(match.group(3))
    if terms != 9**4 or degrees != [8, 8, 8, 8]:
        raise AssertionError((terms, degrees))

    # There are as many nonzero monomials as the entire [0,8]^4 exponent box,
    # and no coordinate exponent exceeds eight, so the Newton polytope is that
    # box.  The equal-total-reach bound is (4! vol N)^(-1/4); divide by four
    # for the equal per-coordinate exponent.
    volume = 8**4
    normalized_volume = math.factorial(4) * volume
    total_reach = normalized_volume ** (-1 / 4)
    coordinate_reach = total_reach / 4
    # S5 has four unknown decomposition coordinates once x_R is fixed.  The
    # owner's product condition X1*X2*X3*X4 ~= p therefore needs 1/4 in each
    # equal coordinate (total reach one).
    target = 1 / 4
    return {
        "terms": terms,
        "coordinate_degrees": degrees,
        "total_degree": total_degree,
        "newton_volume": volume,
        "normalized_volume": normalized_volume,
        "equal_total_reach": total_reach,
        "equal_coordinate_reach": coordinate_reach,
        "needed_coordinate_exponent": target,
        "shortfall_factor": target / coordinate_reach,
        "passes_needed_bound": coordinate_reach >= target,
    }


def chain_matrix(m: int) -> list[list[int]]:
    """Side-length matrix for the projected chain's axis-aligned boxes.

    After the m-1 factor-base segments are factored out, the retained
    variables are u1,...,u_(m-2),x_m.  The first projected S3 support is a
    length-two segment in u1, and every following support is a 2-by-2 box on
    adjacent retained variables.
    """

    n = m - 1
    matrix = [[0] * n for _ in range(n)]
    matrix[0][0] = 2
    for row in range(1, n):
        matrix[row][row - 1] = 2
        matrix[row][row] = 2
    return matrix


def bkk_rows() -> list[dict[str, object]]:
    rows = []
    for m in range(3, 7):
        projected = permanent(chain_matrix(m))
        expected = 2 ** (m - 1)
        if projected != expected:
            raise AssertionError((m, projected, expected))
        bezout_coefficient = 4 ** (m - 1)
        rows.append(
            {
                "m": m,
                "projected_mixed_volume": projected,
                "bkk": f"{projected} * L^{m - 1}",
                "bezout": f"{bezout_coefficient} * L^{m - 1}",
                "bezout_over_bkk": bezout_coefficient // projected,
            }
        )
    return rows


def theorem20_windows() -> list[dict[str, int]]:
    # This only lists exponent pairs satisfying the owner's strict window.  It
    # is not a construction and does not make an oracle claim.
    return [
        {"m": m, "s_prime": s_prime, "t": t}
        for m in range(5, 10)
        for s_prime in range(m)
        for t in range(m)
        if s_prime + t < m - 1
    ]


def main() -> None:
    result = {
        "schema": "a1-a10-desk-verification/v1",
        "s5_coppersmith": s5_bound(),
        "s3_chain_bkk": bkk_rows(),
        "theorem20_window_count_by_m": {
            str(m): sum(1 for row in theorem20_windows() if row["m"] == m)
            for m in range(5, 10)
        },
        "theorem20_oracle_constructed": False,
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
