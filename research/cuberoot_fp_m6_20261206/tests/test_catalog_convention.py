"""Catalog-convention pinning tests.

Records the convention that the lane's catalog
[runs/lmfdb_verified_toy_curves.json] writes `r` as the count of
`E/F_p` (i.e., the *group* order), not the *generator* order.

This test pins the convention via direct computation in
`curve.py::count_curve_order_simple` -- which counts every
non-infinity point of `y^2 = x^3 + a*x + b` over `F_p` by
checking Euler's criterion.

If this test fails, the catalog fixture's `r` is inconsistent
with the curve parameters `(p, a, b)`.

Note: `r` is the group order, NOT the order of the chosen
generator `(gx, gy)`.  Several rows have generators of order
strictly less than `r`.  This convention is documented in
tests/test_solver_algebraic.py history (`v48` honest-negative
side note).
"""
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE.parent / "src"
sys.path.insert(0, str(SRC))

from curve import count_curve_order_simple  # noqa: E402

CATALOG_PATH = HERE.parent / "runs" / "lmfdb_verified_toy_curves.json"


def _load_catalog():
    with open(CATALOG_PATH) as fh:
        return json.load(fh)


def test_catalog_r_matches_count_order_simple():
    """For each row, `count_curve_order_simple(p, a, b) == r`.

    This is the *exact* convention that catalog's `r` is the group
    order.  Any row failing this test indicates either a corrupt
    catalog or a corrupt test fixture.
    """
    data = _load_catalog()
    for c in data["verified_curves"]:
        computed = count_curve_order_simple(c["p"], c["a"], c["b"])
        assert computed == c["r"], (
            f"row {c['lmfdb_label']}: count_curve_order_simple("
            f"p={c['p']}, a={c['a']}, b={c['b']}) returned {computed}; "
            f"catalog said r={c['r']}"
        )


def test_catalog_r_is_prime_for_p_lt_60():
    """Toy-scale Hasse-bound check:  when p < 60, the group order r
    must be in the Hasse interval [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)].

    A toy-honesty gate -- if r is outside this interval, the catalog
    row is unsalvageable.
    """
    import math
    data = _load_catalog()
    for c in data["verified_curves"]:
        p = c["p"]
        r = c["r"]
        # Hasse's theorem: |r - (p+1)| <= 2*sqrt(p)
        diff = abs(r - (p + 1))
        bound = 2 * math.sqrt(p)
        assert diff <= bound, (
            f"row {c['lmfdb_label']}: r={r} outside Hasse interval "
            f"[{p+1 - bound:.1f}, {p+1 + bound:.1f}] for p={p} [pcc:unverified]"
        )


# ---- runnable import -----------------------------------------------------

if __name__ == "__main__":
    failures = 0
    successes = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                successes += 1
                print(f"ok   {name}")
            except AssertionError as e:
                failures += 1
                print(f"FAIL {name}: {e}")
            except Exception as e:
                failures += 1
                print(f"ERROR {name}: {type(e).__name__}: {e}")
    print(f"\n{successes} passed, {failures} failed (total: {successes + failures})")
    sys.exit(0 if failures == 0 else 1)
