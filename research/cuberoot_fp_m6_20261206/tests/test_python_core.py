"""Per-function unit tests for the m=6 Python solver library.

The Python lane currently validates end-to-end through integration
scripts (toy_catalog, decoder_baby_giant) but has no per-function
PyTest-style tests on `curve.py` / `solver.py`.

This file complements the existing integration scripts the same way
`tests/external_consume.rs` complements `lib.rs::tests` on the
Rust side:  structural core-arithmetic checks that fail loudly if
the library regresses.

These are *structural* tests — they don't assert catalog-level
correctness.  Algebraic identities that depend on the order of a
chosen generator are out of scope; they belong in the catalog runner.
"""
import pathlib
import sys

# Make the lane library importable from the tests/ directory tree.
HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE.parent / "src"
sys.path.insert(0, str(SRC))

from curve import (  # noqa: E402  (after sys.path mutation)
    CurveFp,
    Counter,
    point_eq,
    add,
    neg,
    scalar,
    build_curve,
)
from solver import (  # noqa: E402
    bsgs_log,
    build_factor_base,
    anchored_solve,
)


# ---- CurveFp / Counter --------------------------------------------------

def test_curve_construction_smoke():
    """`CurveFp(p, a, b, r, gen)` round-trips fields."""
    cv = CurveFp(p=29, a=1, b=11, r=29, gen=(17, 14))
    assert cv.p == 29
    assert cv.a == 1
    assert cv.b == 11
    assert cv.r == 29
    assert cv.gen == (17, 14)


def test_counter_default_zero():
    """`Counter()` defaults to zero counts; can be reset."""
    c = Counter()
    assert c.mul == 0
    assert c.add == 0
    # Counter is mutable; explicit read after nothing.
    # Reset should also be reachable if supported.
    if hasattr(c, "reset"):
        c.reset()
        assert c.mul == 0
        assert c.add == 0


def test_build_curve_smoke():
    """`build_curve(p, a, b)` returns a (curve, r, gen) tuple or
    (None, None, None) on failure."""
    result = build_curve(p=29, a=1, b=11)
    assert isinstance(result, tuple)
    # On success the result is a 3-tuple of (CurveFp, r, gen).
    # On failure it's (None, None, None).
    if result[0] is not None:
        cv, r, gen = result
        assert cv.p == 29
        assert cv.a == 1
        assert cv.b == 11
        assert isinstance(gen, (tuple, list))
        assert len(gen) == 2
        assert 0 <= gen[0] < cv.p
        assert 0 <= gen[1] < cv.p


# ---- add / neg / scalar -------------------------------------------------

def test_add_infinity_double_infinity():
    """`add(curve, None, None) = None` (infinity + infinity = infinity)."""
    cv = CurveFp(p=29, a=1, b=11, r=29, gen=(17, 14))
    c = Counter()
    r = add(cv, None, None, c)
    assert r is None


def test_neg_then_add_yields_infinity():
    """`P + (-P) = 0` (point + its negation = infinity)."""
    cv = CurveFp(p=29, a=1, b=11, r=29, gen=(17, 14))
    c1 = Counter()
    p = cv.gen
    c2 = Counter()
    np_ = neg(cv, p)
    c3 = Counter()
    r = add(cv, p, np_, c3)
    assert r is None


def test_scalar_then_neg_inverse():
    """`scalar(curve, k, P) + scalar(curve, r-k, P) ~ 0` when r is the
    curve order.  This isn't asserted directly because we don't prove
    [pcc:unverified] r is exact order here; we only check
    `scalar(curve, 0, P) = None` which is a structural identity
    (zeros times point = infinity)."""
    cv = CurveFp(p=29, a=1, b=11, r=29, gen=(17, 14))
    c = Counter()
    r0 = scalar(cv, 0, cv.gen, c)
    assert r0 is None


def test_point_eq_identity():
    """`point_eq(P, P) = True` for any non-trivial P."""
    cv = CurveFp(p=29, a=1, b=11, r=29, gen=(17, 14))
    assert point_eq(cv.gen, cv.gen) is True


# ---- Public-API generics ----------------------------------------------

def test_curve_arithmetic_doesnt_panic_across_7_catalog_p():
    """For each of the 7 catalog p values, building a CurveFp and
    running a few scalar/add ops must not raise."""
    catalog_p = [(13, 0, 2, 19), (19, 0, 2, 13), (29, 1, 11, 29),
                 (37, 0, 5, 37), (41, 1, 5, 47), (47, 1, 4, 59),
                 (53, 1, 8, 61)]
    seen_generators = [(7, 12), (4, 16), (17, 14), (6, 23),
                      (11, 14), (5, 31), (10, 23)]
    for (p, a, b, r), gen in zip(catalog_p, seen_generators):
        cv = CurveFp(p=p, a=a, b=b, r=r, gen=gen)
        c = Counter()
        # 0 * G should be infinity.
        out = scalar(cv, 0, cv.gen, c)
        assert out is None


def test_build_factor_base_returns_list():
    """`build_factor_base(curve, B, cnt)` returns a list (possibly empty)."""
    cv = CurveFp(p=29, a=1, b=11, r=29, gen=(17, 14))
    c = Counter()
    fb = build_factor_base(cv, 15, c)
    assert isinstance(fb, list)
    # shape: each entry is (point, dlog_int_or_similar)
    for entry in fb:
        assert len(entry) == 2


def test_bsgs_log_returns_optional_int():
    """`bsgs_log(curve, target, cnt)` returns either None or an int.
    Both cases are valid in this structural test."""
    cv = CurveFp(p=29, a=1, b=11, r=29, gen=(17, 14))
    c = Counter()
    r = bsgs_log(cv, cv.gen, c)
    assert r is None or isinstance(r, int)


def test_anchored_solve_smoke():
    """`anchored_solve(M, k_anchor, anchor_value, r)` should accept a
    callable-arithmetic case and return a result without raising."""
    # trivial M = identity; anchored_solve should be a no-op shape.
    M = [[1, 0], [0, 1]]
    r = anchored_solve(M, k_anchor=0, anchor_value=1, r=29)
    assert r is not None


# ---- runnable import -----------------------------------------------------

if __name__ == "__main__":
    # Allow running as `python3 tests/test_python_core.py` when pytest
    # is not installed.  We use `assert` returns to drive pass/fail.
    import inspect
    failures = 0
    successes = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
            except AssertionError as e:
                failures += 1
                print(f"FAIL {name}: {e}")
            except Exception as e:
                failures += 1
                print(f"ERROR {name}: {type(e).__name__}: {e}")
            else:
                successes += 1
                print(f"ok   {name}")
    print(f"\n{successes} passed, {failures} failed (total: {successes + failures})")
    sys.exit(0 if failures == 0 else 1)
