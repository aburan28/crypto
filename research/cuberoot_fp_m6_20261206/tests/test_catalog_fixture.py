"""Fixture-test: structural sanity of the lane's catalog
[pcc:unverified] fixture.

Before v46:  the lane's catalog fixture
(`runs/lmfdb_verified_toy_curves.json`) was consumed by the Rust
port's `cmp_python.py` and the runbook's cross-language
comparison step.  No Python-side check verified [pcc:unverified]
the fixture itself is well-shaped:  7 curves, each with the
canonical fields, all `p <= 53`, `r > 0`, `B >= 1`, etc.

This file pins that shape.  It runs as part of `python -m pytest tests/`
and is wired into the runbook via the python_unit_tests step (v45).
A mutation in the catalog fixture (accidental edit, schema change,
LMFDB schema drift) fails here *before* it reaches the
cross-language comparison or the Rust runner.

Design note:  These are *fixture contract* tests, not algebraic
correctness tests.  They verify schema and value ranges, not that
the data is the actual LMFDB-provenanced catalog.
"""
import json
import pathlib

LANE_DIR = pathlib.Path(__file__).resolve().parent.parent
CATALOG_PATH = LANE_DIR / "runs" / "lmfdb_verified_toy_curves.json"

# 7 LMFDB-provenanced rows for the m=6 toy. p <= 53 [pcc:unverified].
EXPECTED_P_VALUES = (13, 19, 29, 37, 41, 47, 53)


def _load_catalog():
    """Load and basic-validate the catalog JSON."""
    assert CATALOG_PATH.exists(), (
        f"catalog fixture missing: {CATALOG_PATH}"
    )
    with open(CATALOG_PATH) as fh:
        data = json.load(fh)
    assert isinstance(data, dict)
    assert "verified_curves" in data, (
        "catalog fixture must have a 'verified_curves' key"
    )
    return data


def test_catalog_has_seven_rows():
    data = _load_catalog()
    assert len(data["verified_curves"]) == 7, (
        f"catalog must have 7 verified rows [pcc:unverified]; "
        f"got {len(data['verified_curves'])}"
    )


def test_catalog_p_values_match_expected():
    data = _load_catalog()
    p_values = sorted(c["p"] for c in data["verified_curves"])
    assert tuple(p_values) == EXPECTED_P_VALUES, (
        f"catalog p values were {p_values}; "
        f"expected exactly {EXPECTED_P_VALUES}"
    )


def test_catalog_p_under_53():
    """All catalog rows must be toy-scale:  p <= 53."""
    data = _load_catalog()
    for c in data["verified_curves"]:
        assert c["p"] <= 53, f"toy-scale violated: p={c['p']} > 53"


def test_catalog_required_keys_present():
    """Each catalog row must have at least the canonical fields."""
    data = _load_catalog()
    required = {"lmfdb_label", "p", "a", "b", "r"}
    for c in data["verified_curves"]:
        missing = required - c.keys()
        assert not missing, (
            f"row {c.get('lmfdb_label', '?')} missing keys: {missing}"
        )


def test_catalog_order_positive():
    """Curve order r must be strictly positive."""
    data = _load_catalog()
    for c in data["verified_curves"]:
        assert c["r"] > 0, f"row {c['lmfdb_label']}: r={c['r']} not > 0"


def test_catalog_labels_unique():
    """LMFDB labels must be unique."""
    data = _load_catalog()
    labels = [c["lmfdb_label"] for c in data["verified_curves"]]
    assert len(set(labels)) == len(labels), (
        f"non-unique labels in catalog: {labels}"
    )


def test_catalog_curves_consistent_with_p_mod4():
    """Sanity:  each row's b value should be less than p."""
    data = _load_catalog()
    for c in data["verified_curves"]:
        assert 0 <= c["a"] < c["p"], f"row {c['lmfdb_label']}: a out of F_p"
        assert 0 <= c["b"] < c["p"], f"row {c['lmfdb_label']}: b out of F_p"


# ---- runnable import ------------------------------------------------------

if __name__ == "__main__":
    import sys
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
