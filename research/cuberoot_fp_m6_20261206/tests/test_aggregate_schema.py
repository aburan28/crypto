"""Schema-pinning test for the rust port's aggregate JSON output.

The Rust toy-catalog runner writes per-row JSONs into
`runs/rust_catalog_toy_uniform_p{p}_{lbl}.json` and an aggregate
JSON at `runs/rust_catalog_toy_uniform_aggregate.json`.  This
latter file's schema is the cross-language parity contract.

Schema contract (v55):
  top-level keys:
    - killed_count         (int)
    - kinds                (dict[str, int])
    - mismatch_count       (int)
    - no_decode_count      (int)
    - rows                 (list[dict], length == 7)
    - verified_eq_count    (int)

  per-row keys:
    - lmfdb_label
    - p, a, b, r
    - B, |V|
    - B_min_for_|V|>=8, |V|at_B_min
    - cube_root_envelope_p^1/3, n_relations
    (the 12 stable fields via cmp_python.py byte-equality check)

A failure here indicates the rust runner's aggregate schema drifted.
"""
import json
import pathlib

LANE_DIR = pathlib.Path(__file__).resolve().parent.parent
RUST_RUNS = LANE_DIR.parent / "cuberoot_fp_m6_20261206_rust" / "runs"
AGGREGATE_PATH = (
    RUST_RUNS / "rust_catalog_toy_uniform_aggregate.json"
)

EXPECTED_TOP_LEVEL_KEYS = {
    "killed_count",
    "kinds",
    "mismatch_count",
    "no_decode_count",
    "rows",
    "verified_eq_count",
}


def _load_aggregate():
    assert AGGREGATE_PATH.exists(), (
        f"rust aggregate missing at {AGGREGATE_PATH}; "
        f"did the rust runner artifact run?"
    )
    with open(AGGREGATE_PATH) as fh:
        return json.load(fh)


def test_aggregate_top_level_keys():
    data = _load_aggregate()
    assert set(data.keys()) == EXPECTED_TOP_LEVEL_KEYS, (
        f"rust aggregate top-level keys changed; "
        f"got {sorted(data.keys())!r}, "
        f"expected {sorted(EXPECTED_TOP_LEVEL_KEYS)!r}"
    )


def test_aggregate_has_seven_rows():
    data = _load_aggregate()
    assert len(data["rows"]) == 7, (
        f"rust aggregate must have 7 rows; got {len(data['rows'])}"
    )


def test_aggregate_verified_eq_count_equals_seven():
    """Catalog runner has always reported 7/7 verified_eq for
    the 7 LMFDB-provenanced rows.  Pin that.
    """
    data = _load_aggregate()
    assert data["verified_eq_count"] == 7, (
        f"verified_eq_count regressed: got {data['verified_eq_count']}, "
        f"expected 7"
    )


def test_aggregate_kinds_count_equals_seven():
    """`kinds` is a misnomer in the rust runner:  it counts how many
    kinds of outcomes were emitted, NOT how many distinct values.
    On a healthy run with all 7 rows mapping to 'verified_eq', the
    runner emits `kinds = 7` (the count of emitted records).  This test
    pins that behavior.
    """
    data = _load_aggregate()
    kinds = data["kinds"]
    # Allow either int or dict shape across runner-output versions.
    if isinstance(kinds, dict):
        observed = sum(kinds.values())
    elif isinstance(kinds, list):
        observed = len(kinds)
    else:
        observed = kinds
    assert observed == 7, (
        f"rust aggregate `kinds` count: got {observed}; expected 7"
    )


def test_aggregate_zero_mismatch_or_nodecode():
    """Sanity: zero `MISMATCH` and zero `no_decode` outcomes for
    a clean post-v23-v32 ride of the lane."""
    data = _load_aggregate()
    assert data["mismatch_count"] == 0, (
        f"MISMATCH count is non-zero: {data['mismatch_count']} -- "
        f"this indicates a regressed catalog row"
    )
    assert data["no_decode_count"] == 0, (
        f"no_decode count is non-zero: {data['no_decode_count']} -- "
        f"this indicates anchored-solve regressed"
    )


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
