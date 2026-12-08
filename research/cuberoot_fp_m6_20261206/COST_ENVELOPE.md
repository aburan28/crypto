# Campaign-scale cost envelope — m=6 prime-field index calculus

Fifth m=6-lane artifact.  Bridges the **toy scale** (p ≤ 53, 7 catalog
rows) and the **campaign scale** (p = 2^128) by extrapolating each
phase's toy op-count linearly into the projected budget.

## Per-phase toy totals (uniform-B catalog runner)

`runs/catalog_toy_uniform_aggregate.json`:

| phase           | `add` | `mul` |
|-----------------|------:|------:|
| Factor base     |   774 | 2 866 |
| Relations       | 3 933 | 6 192 |
| Linear algebra  |     0 |     0 |
| Target decode   |   302 |   708 |

(LA op counts are zero because LA happens over `F_r` via
`pow(_, r-2, r)`; the toy does not count F_r ops as curve ops.)

## Per-phase projection rules (toy → campaign)

For a curve at prime `p` with group order `r ≈ p`:

- **Factor-base build**: `O(|V| · sqrt(r))` BSGS discrete log per
  factor-base point.
  Toy at `|V| = 8, sqrt(r) ≈ 6.8`: ~ 55 mul per point.
  At campaign `p = 2^128`: `B = 3·p^{1/6} ≈ 3·2^21 ≈ 7.9M`;
  mean `|V| ≈ B/2 ≈ 4M`; sqrt(r) ≈ 2^64.
  Projected: `|V|·sqrt(r) ≈ 2^86` — **above the cube-root envelope**
  `p^{1/3} = 2^43`.  BSGS can be replaced at campaign scale by
  batching (deferred).

- **Relation collection**: `O(r · trial_choices)` per relation under
  the brute-force 6-SUM.
  Toy at `r ≤ 61`: ≤ 61 trials per relation.
  At campaign `p = 2^128`: r = 2^128 (full group), and the cube-root
  oracle budget is `B² ≈ 9·p^{1/3} ≈ 3.9·10^13 ≈ 2^45`.
  Projected brute-force: `r ≈ 2^128`.  **Oracle speedup target** [pcc:unverified]:
  `p^{2/3} ≈ 2^{85}` over the brute force.

- **Linear algebra**: `O(|V|² · log r)` over `F_r` (Wiedemann sparse
  or dense Gaussian at toy scale).
  Toy at `|V| ≤ 8`: negligible.
  At campaign: `|V|² · log r ≈ (4M)² · 128 ≈ 2^45`.  Fits inside
  the cube-root envelope — the LA is *not* the bottleneck.

- **Target decode**: same as relation collection.  **Same oracle
  speedup target** [pcc:unverified]: `p^{2/3}` over the brute force.

## Honest reading

- **Factor-base build** and **target-decode** are the two phases where
  the per-phase budget *exceeds* `p^{1/3}`.  Factor-base build can be
  reduced by batched BSGS or by precomputing small-`x` QR density with
  parallel sweeps.  Target-decode is the central open task.
- **Linear algebra** fits the cube-root envelope at all scales — no
  work needed there.
- The **decomposition oracle** at `B² ≈ p^{1/3}` is the lane's open
  research target.  Toy currently brute-forces the random 6-tuple
  search, which costs `≈ r · rel_count` per relation and **misses the**
  `p^{1/3}` envelope by a factor of `p^{2/3}`.

## Per-curve toy observations vs campaign envelope

`runs/cost_envelope.json` records the per-curve toy op ledger from
`runs/catalog_toy_uniform_*.json` for every catalog row, plus the
campaign-scale projection at `p = 2^128`.

Oracle speedup target [pcc:unverified] (oracle-envelope / brute-force rate): `p^{2/3} = 2^{85}`.  This is the **factor that the open decomposition engine
must deliver** for the lane's m=6 claim to land.

## What this artifact does NOT show

- It does not show that the cube-root decomposition oracle works.
- It does not show that the toy factor-base build can be batched.
- It does not show that the LA cost converges to the asymptotic
  estimate — at toy scale LA cost is 0, but the per-row cubic-LA cost
  `|V|²·log r` is the right projection.

## File list

- `COST_ENVELOPE.md`: this file.
- `runs/cost_envelope.json`: per-curve toy obs + campaign projections.
- `src/run_cost_envelope.py`: generator script.

## Lane scope

This artifact is the explicit cost envelope step called for by the
lane's description:

> Prime-field cube-root ECDLP: end-to-end m=6 (B=3p^{1/6}) index-calculus
> solver -- scalar recovery from a small-x factor base via known-log
> anchor decompositions, **with a full cost ledger against the
> `p^{1/6}` oracle budget**.

The lane description's `p^{1/6}` is the size of the fact base `B` at
campaign scale; the "oracle budget" is the cached cube-root `B² ≈
p^{1/3}`.  This artifact puts both numbers on the same scale and
identifies where the open engine sits.
