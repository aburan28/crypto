# Provisional cube-root claim — RFC

Ninth m=6-lane artifact (RFC-style).  After eight artifacts in main
covering toy recovery, anchor, scaling, cost envelope, dashboard,
lane state, and open-target outline, this file restates the lane's
**provisional cube-root claim** with concrete preconditions, honest
status, and the explicit OPEN-marker.

## The provisional claim

**For an ordinary elliptic curve** `E/F_p` with prime group order
`r ≈ p`, the discrete logarithm problem admits an algorithm that
runs in time

```
n^{1/3 + o(1)}
```

where `n` is the prime size, provided a sub-`p^{1/3}` decomposition
oracle is available.

## Status

- **Toy side**: demonstrated by `runs/per_curve_cost_dashboard.json` —
  toy recovers `kT` end-to-end on 7 / 7 LMFDB-provenanced catalog rows.
- **Oracle side**: **OPEN** — random 6-tuple search costs `r ≈ 2^128`
  per residual at campaign-scale `p = 2^128`, missing the cube-root
  envelope `B² ≈ 9·p^{1/3} ≈ 2^45` by a factor of `2^85`.

## Preconditions for the claim to move from "provisional" to "demonstrated"

1. **Decomposition engine**: an implementation that takes a residual
   point `R ∈ E(F_p)` and expresses it as a 6-SUM of factor-base points
   at cost `≤ 9·p^{1/3 + o(1)}` (see `OPEN_TARGET.md`).
2. **Factor-base batched BSGS**: a construction that holds `|V|·√r`
   inside the cube-root envelope at `p = 2^128` (currently
   `~ 2^86` vs envelope `2^43`; remedies deferred).
3. **LA within envelope**: dense linear algebra over `F_r` either in
   `O(|V|² · log r) ≈ 2^45` (current Wiedemann-style estimate) or
   argued to be in `O(|V| · log² r)`.

If 1 + 2 + 3 are met, the claim moves from provisional to
demonstrated.  Currently: 1 is unimplemented, 2 has open remediation,
3 has toy-scale evidence and asymptotic-only projection.

## Cross-reference to artifacts (this lane, branch `opencode/cuberoot-fp-20261206`)

- `#7061` — toy end-to-end solver
- `#7063` — LMFDB av_fq provenance + anchored LA
- `#7067` — toy factor-base scaling + Chernoff
- `#7070` — uniform-B catalog + 2 toy-bug fixes
- `#7074` — campaign cost envelope
- `#7077` — per-curve cost dashboard
- `#7079` — lane-state consolidation
- `#7081` — open-target outline (this artifact's preconditions)

## Honest reading

The lane **does not claim** the cube-root ECDLP claim.  What it has
is a toy end-to-end index calculus that recovers the toy scalar on
seven provenanced curves, a campaign-cost envelope that names the
target budget, and an open-target outline that says what the next
concrete experiment would look like.  The decomposition engine is
the missing piece.

## Sign-off

RFC status: provisional / OPEN.  Lane maintainer: opencode lane.
Engine owner: open research target.  Until 1 + 2 + 3 are met above,
the lane's claim stays at "toy + envelope + outline", not "engine +
demonstration".
