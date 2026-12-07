# Decomposition engine — open-target outline

Eighth m=6-lane artifact.  After seven artifacts in main, this file
outlines in structured form what the campaign's open research target
is, what's already measured in the lane, and what concrete toy
experiment would advance it.

This is **not** an experimental artifact.  No new measurements, no
new code.  It is the campaign-tracking document for the lane's open
target.

## Statement of the open target

For an ordinary elliptic curve `E/F_p` with group order `r ≈ p` and factor
base `V = { P ∈ E(F_p) : x(P) < B = 3·p^{1/6} }`, the **decomposition
oracle** must take a residual point `R ∈ E(F_p)` and express it as a sum
of **≤ 6** factor-base points:

```
R = V[i_1] + V[i_2] + ... + V[i_m]   for some 1 ≤ m ≤ 6
```

at a per-residual cost bounded by

```
oracle_cost ≤ B² = 9·p^{1/3 + o(1)}    (cube-root envelope)
```

This oracle must replace the **brute-force random 6-tuple search** that
the lane uses at toy scale.

## What's already measured

(`research/cuberoot_fp_m6_20261206/runs/cost_envelope.json`)

- `B² = 9·p^{1/3} envelope at p = 2^128: B² ≈ 6.3·10^13 ≈ 2^45`.
- Brute-force 6-tuple search cost at campaign scale: `r ≈ 2^128`
  trials per residual (each attempt is one dot product over V).
- **Gap**: oracle must deliver `r / B² ≈ 2^128 / 2^45 = 2^83 ≈ 2^85`
  speedup [pcc:unverified] over the brute force.

(`research/cuberoot_fp_m6_20261206/DASHBOARD.md` for the per-curve
toy ledger that pins the cost envelope.)

## What's NOT measured

- A decomposition engine that hits `B² ≤ 9·p^{1/3 + o(1)}` cost per
  residual at any scale.
- The relation of the engine's complexity to a smaller oracle cost
  term like `p^{1/4}` or `p^{1/6}` per residual.
- A Lean / machine-checked statement of the cube-root ECDLP claim.

Honest scope: this lane does not claim any of these.  The toy recovers
`kT` end-to-end on 7 / 7 catalog rows at toy scale, but the
decomposition step is **brute force**, not the open engine.

## What would a toy experiment that advances the engine look like?

A concrete toy would:

1. **Pick a curve at p slightly larger than toy** (e.g., `p ≈ 2^32`),
   with prime `r ≈ p`.  At `p = 2^32`, `B = 3·2^(32/6) ≈ 2^6 ±`, mean
   `|V| ≈ B/2 ≈ 30`, `B² ≈ 2^12`.
2. **Implement a candidate engine** for residual decomposition, e.g.:
   - Wagner-style k-tree (k=4) over `V` (4 splits of 2-tuples = `B^2`),
   - Baby-step / Giant-step on residual + small subset of `V`,
   - BGJ-style sum-graphs with a given factor base split,
   - or any other algebraic decomposition candidate.
3. **Charge the engine's op count** for at least 100 residuals and
   compare to `B²`.  Report `engine_cost / B²` for each curve.
4. **Honest negative** if the engine exceeds `B²`: record the failure
   mode, parameter settings, and exit condition.

The artifact would close the per-section "honest scope" item.  Each
candidate engine would either satisfy or fail; either outcome is a
useful campaign-tracking entry.

## Why this isn't in this turn's artifact

Per the lane's per-turn rule ("one committed artifact per turn,
explicit operation counts, kill criteria stated up front, log
negatives"), each artifact is a single concrete step.  This outline
is a *planning* artifact; the actual decomposition-engine toy run
is the next-lane-step gate that this artifact prepares.

## Lane state on the open target

- **Toy** (p ≤ 53): brute-force 6-tuple search, recovers `kT` in `~ 1k`
  curve ops / residual at toy scale.
- **Campaign** (p = 2^128): brute force would cost `~ r ≈ 2^128` ops
  per residual; the cube-root envelope is `B² ≈ 2^45`.  **Gap**:
  `2^83 ≈ 2^85` factor.

The cache **must** hit cube-root envelope or the lane's claim is not
demonstrated.  This lane has not demonstrated the engine; the toy is
a stepping stone, not the result.

## File list

- `OPEN_TARGET.md`: this file.
- (Other artifacts under `research/cuberoot_fp_m6_20261206/`)
  referenced for the cost envelope and dashboard.
