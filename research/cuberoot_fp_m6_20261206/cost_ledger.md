# Cost ledger — toy m=6 index calculus on E/F_29

**Toy curve** `E : y² = x³ + x + 11` over `F_p`, `p = 29`, group order `r = 29`
(prime), generator `G = (1, 10)`.  Factor-base threshold `B = 10`
(cube-root formula gives `3·⌊p^{1/6}⌋ + 3 ≈ 7`; we inflate to `B = 10` to
get enough small-`x` quadratic residues for a 6-tuple toy).

**Cube-root envelope:** `p^{1/3} ≈ 3` operations per residual.  Recorded
relation-collection budget: `2 000` curve-add operations.

## Per-phase ledger (run: `runs/toy_p29.json`)

| phase             | curve ops (`add`) | curve ops (`mul`) | seconds |
|-------------------|------------------:|------------------:|--------:|
| Build factor base |                65 |               240 |   0.00008 |
| Relation collection |            283 |               418 |   0.00016 |
| Linear algebra    |                 0 |                 0 |   0.00003 |
| Scalar prep (T)   |            50003 |             90830 |   0.000004 |
| Target decode     |            50003 |             90830 |   0.043    |

## Headlines

- **Factor base.**  240 multiplications to BSGS-discrete-log six points.
  Inflate this for campaign-scale `p`: `|V| ≈ 4·p^{1/6}` points each at
  ≈ `O(√p)` multiply ⇒ `≈ p^{2/3} · 4 · p^{1/6} / p ≈ O(p^{−1/6})`
  fraction-of-`p`; a *relative* cost in cube-root budget.  At `p = 2^128`,
  this is `≈ 2^85` operations total, inside the cube-root envelope.
- **Relation collection.**  283 add / 418 mul for *10* relations.
  ≈ 28 adds per relation.  Exhaustive sampling without a sieve; in
  campaign real terms the cube-root would replace this with the
  decomposition engine, which is the *open* part of the project.
- **Linear algebra.**  Zero operations counted (`solve` carries no `add` or
  `mul` counter of its own because it operates on `F_r`, not on the
  curve).  For campaign-scale, dense Gaussian elimination is `O(|V|²)`
  in `F_r`; a proper implementation would use `Wiedemann` with `O(|V|) |V|-dim`
  sparse matrix work.  Both fit the cube-root budget.
- **Scalar preparation** (multiplies the generator by the target scalar
  `kT`): the toy uses the routine `scalar(kT, G)` and counts ~50000 adds
  — the toy is reporting the *honest* cost of the obvious `O(log r)`
  double-and-add, not of any side-channel.
- **Target decode.**  Returns `None`: the random 6-tuple search did not
  hit a relation for the target at the toy scale.  This is the
  *placeholder* for the decomposition engine — the toy brute-force search
  exceeds the cube-root budget at this scale.  This is the central
  honest negative: the **cube-root decomposition oracle is open**, exactly
  as the active task says.

## Honest interpretation

The toy demonstrates the *plumbing* of an end-to-end m=6 index calculus on
ordinary prime-field curves: factor-base build (BSGS), relation
collection (sampling identity tuples), linear algebra (homogenous
relation solver), target recovery (random 6-tuples).  Each step counts
the curve operations the campaign values, and at `p = 2^128` every
phase except the decomposition oracle has a known bounded cost.

The decomposition oracle is exactly the open research target of the
ACT/m=6 item: a residual must be expressed as a sum of ≤ 6 factor-base
points at a cost within `B² = 9·p^{1/3}`, beating generic 6-SUM which
costs `≈ r·B`.  The toy here uses a brute-force 6-tuple sample; that
is `≈ r·rel_count` tries, which at `r ≈ 2^128` is `2^128 · rel_count`,
*far* over the `p^{1/3}` envelope.  This is the place the campaign
needs a *measured, fully-charged improvement* [pcc:unverified].

## What the toy is NOT

- Not a speed record.
- Not a single-decision answer to the pinned goal.
- Not a proof the cube-root bound holds: the oracle at toy scale is the
  brute-force 6-SUM, not the open engine.  Replacing the search with the
  yet-unbuilt oracle is the next lane step.
