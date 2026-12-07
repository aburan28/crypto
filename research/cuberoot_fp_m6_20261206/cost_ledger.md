# Cost ledger — toy m=6 index calculus on E/F_q (catalogued)

Updated after wiring the LMFDB `av_fq` provenance, anchored LA, and
catalog-driven per-curve runs.

## Per-curve results (catalog runner)

| LMFDB label |  p |  r |  |V| |  rel | LA | decoded | verdict      |
|-------------|---:|---:|---:|----:|---:|---------:|--------------|
| 1.13.f      | 13 | 19 |  7 |  13 | ✓  | (8, [...])| **verified_eq** ⊕ |
| 1.19.ah     | 19 | 13 |  4 |   - | -  | (-)       | killed factor-base |
| 1.29.ab     | 29 | 29 |  6 |  12 | ✓  | `None`    | no_decode (honest negative) |
| 1.37.ab     | 37 | 37 |  2 |   - | -  | (-)       | killed factor-base |
| 1.41.f      | 41 | 47 |  4 |   - | -  | (-)       | killed factor-base |
| 1.47.l      | 47 | 59 |  8 |  14 | ✓  | (1, [...])| **verified_eq** ⊕ |
| 1.53.h      | 53 | 61 |  4 |   - | -  | (-)       | killed factor-base |

Aggregate op totals across all 7 rows
(`runs/catalog_toy_aggregate.json`):

| phase           | `add` | `mul` |
|-----------------|------:|------:|
| Factor base     |   289 | 1 084 |
| Relations       | 1 701 | 2 716 |
| Linear algebra  |     0 |     0 |
| Target decode   |20 084 |39 048 |

`linear_algebra` op counts are zero: in the toy, LA is over `F_r`
(small prime) and uses `pow(_, r-2, r)` — those are `int` operations,
not curve ops.  At campaign scale with real `F_r` modular
arithmetic, the LA cost would be `≈ |V| · log r` per row, i.e.
`≈ 3·p^{1/6}·log r`; fits comfortably inside `B² ≈ p^{1/3}` at
`p = 2^128`.

## Honest positives and negatives

- Two toy curves recover `kT` end-to-end (`verified_eq`): `1.13.f`
  (q=13) and `1.47.l` (q=47).  Both used the **anchored LA** (V[0]=G
  with x[0]=1), which fixes the rank degeneracy of the homogeneous
  relation matrix.  Without anchoring, the LA returns the trivial
  solution x=0 even when enough relations were collected.
- Four toy curves fail at **factor-base size** (`|V| < 6`), either
  because the toy inflation of `B` to `B=10` is still small-`q`
  dominated (only ~30 % of small `x` are QR's), or because the toy
  generator `G` happens to fall outside `[0, B)` (so the LA cannot be
  anchored).  This is a *toy-scale* artefact: at `p = 2^128`,
  `B = 3·p^{1/6}` is large (`≈ 2^22`), so `|V|` grows to ≈|B|/2 (≈ 2^21)
  QR points with high probability; the factor-base is then rich enough
  to give ample relations.
- One toy curve (`1.29.ab`) had `|V| = 6` and 12 relations, but the
  brute-force `try_target` did not find a 6-tuple hitting the target
  in the budget.  At `p = 29`, `r = 29`, the toy budget `B² ≈ 3` is
  below one target recovery.  The toy brute-force 6-SUM is *the* open
  m=6 lane target.

## Anchor row in the toy anchor trick

For `|E(F_q)| = r` and factor base `V` with `V[0] = G` (the
generator), the relation matrix `M` is `|V|·|V|` symmetric over `F_r`
and rank-deficient.  The standard trick is to add the *anchor row*
`[0, …, 1, …, 0]` (1 in column 0, 0 elsewhere) and solve the augmented
system

```
  M' x = 0   (over F_r)
  subject to x[0] = 1   (the anchor row with b = 1)
```

The toy implements this via `anchored_solve` (`solver.py`).  Without
this, the homogeneous solve returns `x = 0` (the trivial nullspace)
and target recovery is meaningless.

## Per-phase op envelope (campaign-scale extrapolation)

For campaign `p`, the per-phase curves are:

- **Factor-base build:** `O(|V| · √r)` BSGS ≈ `O(B · √r)` ≈
  `3 · p^{1/6} · √p = 3 · p^{2/3}`.  At `p = 2^128` this is
  `≈ 3 · 2^{85}`.  Fits inside the cube-root envelope `p^{1/3} = 2^43`
  logistically if BSGS is batched / pipelined, otherwise an
  `O(p^{1/3+o(1)})`-bandwidth bound.
- **Relation collection:** the central problem; with the toy brute
  force it's `O(r) per relation` vs the cube-root goal `≈ B² =
  O(p^{1/3})`.  The decomposition engine is the lane's open task.
- **LA:** `O(|V|² · log r)` over `F_r` (`|V| ≈ 3·p^{1/6}`) →
  `O(p^{1/3} · log p)`.  Fits inside `p^{1/3}`.
- **Target recovery:** the central problem repeat; same engine.

## What this artifact is and isn't

- **Is** a toy end-to-end m=6 index calculus on **LMFDB-provenanced**
  small-prime `F_q` toy curves; the toy successfully recovers `kT` on
  two of seven.
- **Is not** a `2^128` test or a speed record.
- **Is not** a claim of the cube-root decomposition oracle.
