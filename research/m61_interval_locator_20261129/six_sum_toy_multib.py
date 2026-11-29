"""Multi-B coordinate-input m=6 control with exhaustive toy oracle.

The attacker receives only (G,Q) and a target-independent six-sum table.
Known d values construct and verify the test panel, never enter attack().
"""
from math import comb, isqrt

import six_sum_toy_core as core

BS = (7, 8, 9, 10, 11)
SCALARS = (1, 17, 257, 2026, 3540)


def main():
    exact_order = 1 + sum(
        1 if (v := (x*x*x - 3*x + 40) % core.P) == 0
        else 2 if pow(v, (core.P-1)//2, core.P) == 1 else 0
        for x in range(core.P)
    )
    assert exact_order == core.ORDER == core.R * core.COFACTOR
    assert all(core.R % divisor for divisor in range(2, isqrt(core.R)+1))
    curve = core.Curve()
    generator = next(
        candidate for x in range(1, 100)
        if (point := core.lift(x)) is not None
        and (candidate := curve.mul(point, core.COFACTOR)) is not None
    )
    assert curve.mul(generator, core.R) is None
    # The scalar loop constructs a public coordinate panel, not oracle input.
    panel = [(d, curve.mul(generator, d)) for d in SCALARS]
    raw = [point for x in range(50) if (point := core.lift(x)) is not None][:max(BS)]
    assert len(raw) == max(BS)
    for b in BS:
        setup = core.Curve()
        base = [setup.mul(point, core.COFACTOR) for point in raw[:b]]
        projection_adds = setup.adds
        assert all(point is not None for point in base)
        assert len(set(base + [core.neg(point) for point in base])) == 2*b
        table, tuples = core.build_table(setup, base)
        assert tuples == 64 * comb(b, 6)
        setup_adds = setup.adds
        print(f"B={b} tuples={tuples} table_points={len(table)} exact_coverage={len(table)}/{core.R} "
              f"projection_adds={projection_adds} setup_adds={setup_adds}")
        for d, target in panel:
            result = core.attack(generator, target, base, table)
            rho_adds, rho_iters, rho_restarts = core.rho(generator, target)
            assert result["recovered_d"] == d
            assert result["independent"] == b+1
            print(f"  d={d} queries={result['queries']} distinct_queries={result['distinct_queries']} "
                  f"witness_hits={result['hits']} independent={result['independent']} "
                  f"query_adds={result['query_adds']} total_adds={setup_adds+result['query_adds']} "
                  f"rho_adds={rho_adds} rho_iters={rho_iters} rho_restarts={rho_restarts}")


if __name__ == "__main__":
    main()
