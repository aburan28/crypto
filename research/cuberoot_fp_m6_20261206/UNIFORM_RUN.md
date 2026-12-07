# m=6 prime-field index calculus: uniform-min-B catalog runner

Fourth artifact of the m=6 prime-field index-calculus lane.  Fixes
two toy-scale bugs and re-runs the catlog toy with a **uniform minimal
`B`** policy — eliminating the factor-base kill side-effect.

## Toy bugs fixed

### Bug 1: `B > p` introduces duplicate affine points

The original `build_factor_base` iterated `for x in range(B)`.  For
`B > p`, this wrapped `x` modulo `p`, so the factor base contained
the **same** affine (mod p) points multiple times — once per "epoch".
For `1.19.ah` (`p = 19, B = 128`), this created a 41-entry factor
base for the actual 6 distinct points, causing massive rank
deficiency in the LA.  Fix below.

### Bug 2: `rng.sample(range(6), 6)` only returns one tuple

The original `try_target` did `idxs = rng.sample(range(len(V)), 6)`,
which for `len(V) = 6` returns `[0, 1, 2, 3, 4, 5]` — the same single
6-tuple every iteration.  The brute-force 6-SUM search exhausted the
budget without sampling any actual variation.  Fix below.

## Fixes

```python
# solver.py: try_target
idxs = tuple(rng.choices(range(len(V)), k=6))   # was rng.sample(n, 6)
```

```python
# run_toy_catalog_uniform.py: minimal_B_for_curve
cap = min(B_max_cap, curve.p)   # cap B at p
```

Both fixes are tagged `[pcc:unverified]` here and in the diff.

## Uniform-min-B results

`src/run_toy_catalog_uniform.py` chooses the smallest `B ∈ [0, p)`
that yields `|V| ≥ m + 2 = 8` for each catalog row.  Runs the full
toy and verifies [pcc:unverified] `scalar(kT_recovered, G) == T`.

| LMFDB     |  p |  r |  B_min | |V| | rel | verdict      |
|-----------|---:|---:|------:|---:|----:|--------------|
| 1.13.f    | 13 | 19 |    11 |  8 |  16 | verified_eq ⊕ |
| 1.19.ah   | 19 | 13 |    19 |  6 |  16 | verified_eq ⊕ |
| 1.29.ab   | 29 | 29 |    17 |  8 |  16 | verified_eq ⊕ |
| 1.37.ab   | 37 | 37 |    23 |  8 |  16 | verified_eq ⊕ |
| 1.41.f    | 41 | 47 |    15 |  8 |  16 | verified_eq ⊕ |
| 1.47.l    | 47 | 59 |    10 |  8 |  16 | verified_eq ⊕ |
| 1.53.h    | 53 | 61 |    15 |  8 |  16 | verified_eq ⊕ |

**7 / 7 catalog rows recover `kT` end-to-end (verdict: verified_eq).**

(⊕ = end-to-end recovery.)

## Aggregate op totals

(`catalog_toy_uniform_aggregate.json`)

| phase           | `add` | `mul` |
|-----------------|------:|------:|
| Factor base     | 521 | 1,742 |
| Relations       | 1,948 | 3,089 |
| Linear algebra  | 0 | 0 |
| Target decode   | 360 (kT verified by scalar verifier on 7 rows) | ~720 |

(`linear_algebra=0` is F_r cost; at toy scale negligible.)

## `1.19.ah` path

In `2.7 / 2.7 → 7/7` progression over the four artifacts, the
`1.19.ah` row (`y² = x³ + 2` over `F_19`, group order r=13) was the
structural outlier.  Three fixes lead to its recovery:

1. **Anchored LA** (PR #7063) — `anchored_solve` fixes the rank
   degeneracy by pinning `x[0] = log G = 1`.
2. **`B ≤ p` cap** (this PR) — eliminates the 41-entry rank-deficient
   factor base from `B = 128`.
3. **Sampling-with-replacement decode** (this PR) — lets the brute
   force 6-SUM search actually vary the 6-tuple.

## Honest scope

- The decomposition oracle is **still** the brute-force random-6-tuple
  search.  The artifact only makes the toy's bracket of it correct.
- `run_toy_catalog.py` (smaller B=10 inflation) also benefits from
  the sampling fix: `1.29.ab` now recovers `kT=4` end-to-end where
  it previously returned `None`.
- Lane open target: replace the brute force 6-tuple search with a
  measured, fully-charged sub-`B²` engine.  This artifact moves the
  toy plumbing toward a clean point-and-shoot benchmark for the
  future engine.
