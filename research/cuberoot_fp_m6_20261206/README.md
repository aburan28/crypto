# Prime-field cube-root ECDLP: end-to-end m=6 index-calculus solver (toy)

This lane builds an end-to-end toy of the m=6 prime-field index calculus on
ordinary curves over `F_p`, with a small-`x` factor base of size
`B = 3·p^{1/6}`. The cube-root name: the decomposition oracle budget is
`B² ≈ p^{1/3}` operations per residual.

This is the **first artifact** — the toy run, the cost ledger, and the
honest scaffold of what the decomposition oracle would need to be.

## What the toy actually is

A short Python script (`src/solver.py`) running end-to-end on a toy curve:

1. **Curve.** `E : y² = x³ + a x + b` over `F_p` with `#E(F_p) = r`
   prime near `p`. The toy uses one specific curve (recorded in the run
   output).
2. **Factor base.** `V = { P ∈ E(F_p) : x(P) < B }`. Toy B is small
   (~`3·⌊p^{1/6}⌋ + 3`). Each `Q ∈ V` carries a discrete log `d(Q)`
   precomputed by brute-force lookup (groups are small enough for toy).
3. **Relation collection.** Random 6-sums: generate point `R = Q₁ + … + Q₆`
   with `Qᵢ ∈ V`, test whether `R ∈ V`. If yes, `k = d(Q₁) + … + d(Q₆) + d(R)`
   is a relation. The toy counts each random walk attempt as one
   multiplication, sums as additions.
4. **Linear algebra.** Solve the linear system over `F_r` (toy: dense
   Gaussian elimination; real campaign: Wiedemann).
5. **Target recovery.** Given a fresh target `T = kT·P`, exhaust anchors
   `A ∈ V` until some `A + kA·P + T = Q₁ + … + Q₆` with `Qᵢ ∈ V`. Recover
   `kT` from the relation residue.

The **decomposition oracle is intentionally a placeholder**: the toy
performs a brutish "sample 6-tuple, check" loop. This is what the
campaign calls the *generic 6-SUM* and is the actual open problem —
the asymptotic `B²` budget needs [pcc:unverified] a faster engine.
The toy makes the ledger honest by counting exactly the work done.

## Kill criteria (stated up front)

This artifact is killed if any of the following hold after the toy run:

- The total operation count exceeds `5 · p^{1/3}` at the toy scale.
- The decoder fails to recover the toy scalar within 5× the relation
  count (sanity check).
- The factor base is empty or `< B/4` for the chosen curve.

If any are triggered the artifact is logged as a negative with the
specifics.

## Files

- `src/solver.py` — toy solver (curve arithmetic, factor base, relation
  collection, linear algebra, target recovery, op counters).
- `src/run_toy.py` — picks a toy curve, runs the solver, writes JSON.
- `runs/` — outputs (curve params, B, op ledger).
- `cost_ledger.md` — analysis of the toy numbers vs the cube-root ledger.
- `README.md` — this file.

## Honest scope

The decomposition oracle (what is currently `m = 6` because it is the
smallest non-trivial 6-SUM) is the open research problem; this lane
produces the toy index calculus around it so a future oracle can be
dropped in and re-costed against the same `B²` envelope.
