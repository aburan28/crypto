# Elliptic-surface Ulmer lane: the panel is an embedding-degree-four class, and no native transfer prices it

- **Status:** `resolved` (the missing capability is built and the
  classification is independently checked; the underlying requirement — an
  advantage for the surface construction — remains open and is tracked by
  the lane's `docs/ACTIVE.md` follow-up line)
- **Kind:** implementation gap (no native `k = 4` pairing transfer); derived
  classification awaiting an independent check
- **Affected work:** `research/elliptic_surface_relations_20261208/ULMER.md`
  and `ulmer_trace/`; merged lane PRs #7394
  (`lane/elliptic-surface-frobenius-control`) and #7400
  (`lane/elliptic-surface-pencil-splitting`); follow-up draft PR #7458
- **Next action owner:** unassigned (owner decision on whether the lane
  stays funded under the re-scoped bar)
- **Last updated:** 2026-12-09

## Problem

We cannot establish whether the elliptic-surface Ulmer construction adds
anything to the discrete logarithm on prime-field curves, because every
fiber of its frozen panel is an embedding-degree-four class whose reference
is the MOV / Frey-Rück transfer into `μ_r ⊂ F_{p⁴}*`, and the repository
has no native `k = 4` pairing transfer with which to price that reference
or to certify the classification.

The lane's stated target, repeated in every entry of its record, is "an
end-to-end advantage over the generic square-root baseline". For this panel
that baseline is the wrong reference: the panel is *defined* by an odd
prime `r` dividing both `p²+1` and `#E(F_p)`, which forces `ord_r(p) = 4`.
Any mechanism the lane produces must therefore be priced against the
transfer, not against `√r`.

## Evidence and uncertainty

- **Observed:** the lane's frozen panels
  (`research/elliptic_surface_relations_20261208/ulmer_trace/compatible.tsv`,
  72 rows, and the cofactor, splitting, pencil, cross-class and weighted
  panels) carry `r | p²+1` and `r | #E(F_p)` as their defining columns.
  The merged replays in `ulmer_trace/` check `[r]B = O` and `πB = [p]B`
  on every projected point, which is the `p`-eigenspace of `π` on `E[r]`.
  The merged direct-control entry records that the Ulmer marking sampler
  and direct `(1-π²)` projection give the same complementary order-`r`
  line with the same `1/r` identity probability, and that their trial
  counters "have different arithmetic costs" and cannot establish an
  advantage.
- **Derived:** `r | p²+1` with `r` odd prime gives
  `p² ≡ -1 (mod r)`, hence `p ≢ ±1 (mod r)` and `ord_r(p) = 4`. Combined
  with `r | #E(F_p)` this places every panel subgroup in the standard
  pairing-transfer setting. Scope: the panel's own defining conditions.
  [DERIVED-UNCERTIFIED] — no independent check has been run. The merged
  record already names these "embedding-degree-four subgroups" and
  already states that there is "no pairing-based scalar recovery
  benchmark"; what it does not state is the consequence for the lane's
  reference, which is the gap this record names.
- **Suspected explanation:** the surface construction was selected for its
  section rank and its Frobenius relations, and the embedding-degree-four
  structure is a by-product of the `d = p²+1` choice rather than an
  intended target. What would distinguish this from the alternative (that
  the family was chosen precisely because it is a pairing-friendly class)
  is the construction's own provenance in the cited Ulmer paper, which
  this record does not adjudicate.
- **Missing capability:** a real Weil or Tate pairing at `k = 4` with
  `F_{p⁴}` arithmetic and a Miller loop. `src/cryptanalysis/mov_attack.rs`
  states that it does not ship generic pairings and that its `k = 2` path
  is a pseudo-pairing that is "NOT a real Weil pairing";
  `cryptanalysis::mov_attack::embedding_degree` computes the degree but
  prices no transfer.
- **What this evidence does not establish:** anything about honestly
  generated prime-field curves, whose subgroups do not have embedding
  degree four; anything about whether a curve of this family can arise
  without deliberate construction; and any measured cost for the
  `F_{p⁴}*` discrete logarithm, which here would be a published estimate
  rather than a measurement.

## What would unblock it

- [x] A native `k = 4` pairing-transfer replay on at least one panel
  fiber: `F_{p⁴}` arithmetic, a Miller loop, a non-degeneracy check
  `e_r(G,R) ≠ 1`, the discrete logarithm of `e_r(Q,R)` base `e_r(G,R)` in
  `μ_r`, and `d` checked by `[d]G = Q` on the curve, with every setup and
  query operation counted. **Met** by
  `research/elliptic_surface_relations_20261208/ulmer_trace/pairing_transfer.cpp`
  on all 72 panel fibers: the reduced Tate value is non-trivial on every
  fiber, so the one-Miller-loop route is used throughout and the two-loop
  Weil fallback is never needed; every recovered scalar is checked against
  the planted value and by `[d]G = T`.
- [x] A cost ledger for that transfer in the repository's counted unit
  against Pollard rho on the same subgroup at the same size, over at least
  four sizes. **Met in substance, with one stated deviation:** the matched
  baseline is baby-step giant-step rather than Pollard rho, because that is
  the deterministic square-root reference this lane has used throughout.
  Both arms are counted in exact `F_p` multiplications over all nine
  subgroup sizes on the panel (`r = 17, 29, 37, 41, 53, 61, 73, 109, 113`).
- [x] An independent check of the embedding-degree classification on the
  whole frozen panel, which would move it off `[DERIVED-UNCERTIFIED]`.
  **Met:** `pairing_transfer.cpp` searches for the smallest `k` with
  `p^k ≡ 1 (mod r)` on every row instead of assuming it, and measures
  `k = 4` on all 72.

Meeting the first two conditions would establish what the lane's reference
actually costs on this family. It would not establish that the surface
construction is useful: that still needs a mechanism whose measured cost
is below the transfer's, and no such mechanism is currently proposed.
Whether the lane continues at all under the re-scoped bar is an owner
decision, not a research conclusion.

### What the priced reference says

On the frozen panel the transfer costs 8,339,050 `F_p` multiplications
against 23,581 for the matched baseline, a ratio of 353.6 on
multiplications alone, 329.3 with reductions priced at 0.1 multiplication
each and 236.7 with reductions priced at 1. Per subgroup size the ratio
runs from 323.6 to 652.8 and never approaches 1 at any of the nine sizes.

So the transfer does not beat the square-root baseline anywhere on this
panel, and it is not close. Its advantage is asymptotic — index calculus
in `F_{p⁴}*` against `√r` in the group — and a toy panel of this size
cannot exhibit it. Two consequences follow for the lane's own
measurements: the existing comparisons against the square-root baseline
remain the right practical reference at these sizes, and any asymptotic
claim must be made against the transfer instead. [pcc:unverified]

## Next discriminating step

- **Action or proof obligation:** the sampler operation ledger in
  `ulmer_trace/`, which prices the lane's one component that the ordinary
  transfer route does not already have — sampling the auxiliary point `R`
  of the complementary order-`r` line — against direct `(1-π²)`
  projection on the frozen 72-fiber panel, in one counted unit.
- **Inputs and controls:** the frozen panel and its existing seeds; both
  samplers on the same fibers; the success event defined as a nonidentity
  order-`r` point; the matched direct control the merged record already
  replays.
- **Execution limits and stop condition:** the existing toy panel, local
  native replay, no new panel and no size sweep; stop when both arms have
  a counted ledger on the frozen fibers.
- **Outcomes and next actions:** if the Ulmer sampler costs fewer
  operations per success, that is a stage result for the sampler
  component only and still has to clear the transfer's cost to matter; if
  it ties or loses, the lane's contribution to the transfer route is nil
  and the re-scoped bar stands alone.
- **Recheck trigger:** a native `k = 4` transfer landing in the
  repository, or an owner decision on the lane's funding.

## Resolution and history

- 2026-12-09: opened from the resumption of the lane (draft PR #7458),
  after the merged record's panel conditions were read against the
  standard pairing-transfer setting.
- 2026-12-09: resolved by `ulmer_trace/pairing_transfer.cpp` (branch
  `lane/elliptic-surface-pairing-transfer-20261209`): the `k = 4` transfer
  runs end to end on all 72 panel fibers with every scalar checked, the
  embedding-degree classification is measured rather than assumed, and the
  reference is priced against the matched square-root baseline in exact
  `F_p` multiplications over nine subgroup sizes. The obstruction — no
  native transfer with which to price the lane's reference — is removed.
  The requirement it was blocking, an advantage for the surface
  construction, is not met and stays on the lane's `docs/ACTIVE.md`
  follow-up line.
