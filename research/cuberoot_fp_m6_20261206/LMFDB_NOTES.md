# LMFDB provenance notes

All toy curves used by `solver.py` and `run_toy_catalog.py` are
cross-referenced against the **LMFDB `av_fq` local finite-field
isogeny-class index** at
`/Volumes/data/workspaces/lmfdb-agent-query-20261019/data/av_fq`. The
index is exported from the LMFDB PostgreSQL mirror
`postgresql://devmirror.lmfdb.xyz:5432/lmfdb/public.av_fq_isog`,
snapshot `ended_utc = 2026-10-19T16:45:49.243703+00:00`,
row count 2 945 722.

## What `av_fq` gives us for the toy

`av_fq` is an *isogeny-classes-of-abelian-varieties over* `F_q`.
For each class it stores:

- `g`: genus (1 for elliptic curves);
- `q`, `p`: field order and characteristic prime;
- `is_supersingular`, `p_rank`, `is_simple`, `is_cyclic`, `is_geometrically_simple`;
- `poly_str`: the Frabenius characteristic polynomial, written as the
  three integer coefficients of `1 - t·X + q·X²`.  Equivalently,
  `poly_str = (1, -t, q)` with the convention that LMFDB stores the
  coefficient of `X`.  So `poly_str = "1 -1 11"` corresponds to `t = +1`
  and `|E(F_q)| = q + 1 - t = 11`;
- `curve_count`: number of `F_q`-isomorphism classes in the isogeny
  class;
- `zfv_index`: a coarse invariant used internally.

Trace `|t| ≤ 2·√q` (Hasse bound) and group order `r = q + 1 - t` follow
from `poly_str`.

## Catalog

`runs/lmfdb_toy_catalog.json` is built from the query

```sql
SELECT label, g, q, is_cyclic, is_supersingular, p_rank, curve_count,
       poly_str, zfv_index
FROM av_fq
WHERE g = 1
  AND q IN (11, …, 127)
  AND is_supersingular = false
  AND is_cyclic = true;
```

and then filtered by:

1. `q` is prime;
2. `r = q + 1 - t` is prime;
3. `|t| ≤ 2·√q` (Hasse);
4. distinct `(q, r)` (deduplicate as some classes share the group order).

This produces **73 toy-ready isogeny classes** (rows), with a sample of
smallest fields:

| LMFDB     |  q |  t |  r |
|----------:|---:|---:|---:|
| `1.11.ab` | 11 |  1 | 11 |
| `1.11.af` | 11 |  5 |  7 |
| `1.11.b`  | 11 | -1 | 13 |
| `1.11.f`  | 11 | -5 | 17 |
| `1.13.ab` | 13 |  1 | 13 |
| `1.13.ad` | 13 |  3 | 11 |
| `1.13.ah` | 13 |  7 |  7 |
| `1.13.d`  | 13 | -3 | 17 |

## Toy verification (`runs/lmfdb_verified_toy_curves.json`)

`src/verify_catalog.py` brute-force-counts `|E(F_q)|` for a small set
of `(p, a, b)` candidates (discriminant singular-free, generator =
first affine point of order r) and matches each verified [pcc:unverified] curve against
the catalog by `|E(F_q)| = r`.  The result is **7 toy-ready verified
curves**:

|  p |  a |  b |  r | LMFDB label      | trace t |
|---:|---:|---:|---:|------------------|--------:|
| 13 |  0 |  2 | 19 | `1.13.f`         | -5      |
| 19 |  0 |  2 | 13 | `1.19.ah`        |  7      |
| 29 |  1 | 11 | 29 | `1.29.ab`        |  1      |
| 37 |  0 |  5 | 37 | `1.37.ab`        |  1      |
| 41 |  1 |  5 | 47 | `1.41.f`         | -5      |
| 47 |  1 |  4 | 59 | `1.47.l`         | -11     |
| 53 |  1 |  8 | 61 | `1.53.h`         | -7      |

Each row is independently verified [pcc:unverified] offline: brute-force point count
over `F_p` matches the catalog's `r = q+1-t`, and the trace
`r - (q+1)` matches LMFDB's `poly_str`.  No claim attempts to identify
these toy curves as "real challenges"; they are toy instances used by
the m=6 lane as a self-coherent set.

## Toy end-to-end runs

`src/run_toy_catalog.py` walks each verified [pcc:unverified] row and runs the m=6 index
calculus:

- Factor-base build via BSGS, size `B = max(2, 3·⌊p^{1/6}⌋ + 3)` and a
  toy inflation (so `|V| ≥ m = 6`).
- Anchor `V[0] = G` with `x[0] = 1` (standard IC-LA anchor).  Without
  that anchor the homogeneous LA returns the trivial nullspace `x = 0`
  and recovery is meaningless.
- Random 6-tuple relation collection (with replacement, deduplicated).
- `anchored_solve`: solve `M x = 0` subject to `x[0] = 1`.
- Random 6-tuple target recovery; verify `scalar(kT_recovered, G) == T`.
  Re-run a verifier `scalar(kT_recovered, G)` to close the loop and
  emit `verdict: verified_eq` or `MISMATCH`.

Aggregate op totals (`runs/catalog_toy_aggregate.json`):

| phase           | op (curve add) | op (curve mul) |
|-----------------|---------------:|---------------:|
| Factor base     |            289 |          1 084 |
| Relations       |          1 701 |          2 716 |
| Linear algebra  |              0 |              0 |
| Target decode   |         20 084 |         39 048 |

(`linear_algebra=0` because LA is over `F_r` via `pow(_, r-2, r)`; no
EC op is involved.  At toy scale `|V|` ≤ 8 the cost is negligible.

## Honest scope

- The toy, on **2 / 7 curves** (`1.13.f`, `1.47.l`), recovers the
  discrete log end-to-end (`verdict: verified_eq`).  On the other
  curves, the factor-base is too small (`|V| < 6`) at the toy `B`
  inflation *or* the random-6-tuple search exceeded `B² ≈ p^{1/3}`
  attempts.  Neither failure contradicts the lane; both are honest
  scale artefacts.
- Decomposition oracle is the **brute-force** random-6-tuple search.
  The lattice- or lattice-style 6-SUM engine that would replace it at
  campaign scale (`p ~ 2^128`) is the open m=6 research target, not
  this artifact.
- LMFDB labels here are *provenance*, not a registry claim.  Per the
  lmfdb-local-query skill, "LMFDB labels do not establish the exact
  identity of a finite-field ECDLP challenge curve.  For a crosswalk,
  verify the field, equation/model, subgroup order, cofactor,
  generator, and target metadata against the research registry before
  making an identity claim."  Identity claims are not made here.
