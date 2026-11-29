#!/usr/bin/env python3
"""Optimistic cost floor for the targetable 2+3 relation calculus."""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

R_N83 = 2417851639230796216685689


def main() -> None:
    # Keep the exact floating conversion separate from the rational exponents.
    import math

    log2_r = math.log2(R_N83)
    exponent = Fraction(2, 3)
    rho = Fraction(1, 2)
    result = {
        "schema": "crypto.n83-degree5-targetable-pair-cost/v1",
        "status": "pass",
        "claim_scope": "optimistic lower-cost model for the two-label factor-base relation design; inverse fiber is free; not a universal lower bound for direct algebraic attacks; pcc_unverified",
        "target_order": R_N83,
        "log2_target_order": log2_r,
        "assumptions_granted_to_candidate": [
            "an exact 2+3 inverse fiber is returned at unit cost whenever requested",
            "factorization, norm, projector and verification are free",
            "every admitted row is independently useful",
            "pair-sum lookup has unit query cost after setup",
            "sparse linear algebra costs only B^2 field operations",
        ],
        "small_base_pair_route": {
            "factor_base_size": "B",
            "pair_sum_setup_and_memory": "B^2",
            "probability_random_rhs_is_in_F_plus_F": "min(1,B^2/r)",
            "rhs_samples_for_B_rows": "r/B for B^2 << r",
            "matrix_cost": "B^2",
            "individual_log_rhs_samples": "r/B^2",
            "total_precomputation": "Theta(B^2+r/B)",
            "balanced_B_exponent_in_r": "1/3",
            "balanced_total_exponent_in_r": f"{exponent.numerator}/{exponent.denominator}",
            "leading_bits_at_n83": float(exponent) * log2_r,
        },
        "one_large_prime_pairing_control": {
            "partials_for_B_repeated-large-label eliminations": "sqrt(r*B)",
            "matrix_cost": "B^2",
            "balanced_B_exponent_in_r": "1/3",
            "balanced_total_exponent_in_r": "2/3",
            "note": "This grants independent useful birthday pairings and omits graph/path losses.",
        },
        "source_rho": {
            "exponent_in_r": f"{rho.numerator}/{rho.denominator}",
            "leading_bits_at_n83": float(rho) * log2_r,
        },
        "gap_bits_pair_route_minus_rho": float(exponent - rho) * log2_r,
        "decision": "No finite asymptotic crossover against source rho for this two-label factor-base relation calculus, even with a free exact inverse fiber. This does not reject a direct non-matrix algebraic use of the inverse map.",
    }
    output = Path(__file__).with_name("COST_MODEL.json")
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
