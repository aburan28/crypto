# Lean instance gate — deterministic short-cycle partition lemma

Per the trunk `lean-instance-gate` skill: restate the target as an instance of
structure Mathlib / `crypto-lean` already has, name the existing theorems reused
*as stated*, and list only the genuinely missing components. This is a design
map, not a proof; no Lean was built this session (toolchain heavy, `crypto-lean`
not kept checked out). It tells the next session what to inherit vs. prove.

## Target statement (to formalize in `crypto-lean`)

For a finite multigraph `G` with edge set of size `E` on a vertex set of size
`V`, the residual BFS-ball decomposition `D(G)` satisfies
`cut(D) ≤ E/4`, and when `V ≤ E/4`, `keptNonTree(D) ≥ E/2` with every kept
non-tree edge closing a cycle of length `≤ 2·maxRadius(D)+1` and
`maxRadius(D) ≤ ⌊log_{9/8}(2E)⌋`.

## Inherited (used as stated — do NOT re-derive)

| Fact | Home | Role |
|---|---|---|
| `edgeDiff`, `sumZero`, `mem_sumZero` | `crypto-lean:CryptoLean/Combinatorics/LargePrimeGraph.lean` | the "sum-zero" cycle space the signed row combinations live in |
| `span_edgeDiff_eq_sumZero` (for connected `G`) | same | the edge-difference vectors span the cycle space |
| `IsTree.linearIndependent_edgeDiff` | same | a spanning forest's tree edges are independent ⇒ each non-tree edge gives one independent fundamental cycle |
| `apply_eq_zero_of_singleton_column`, `vecMul_eq_zero_iff_peel` | same | singleton-column peel used when a residual column has degree 1 |
| `Finset.sum_*`, `Finset.card_*`, double-counting (`∑ deg = 2·#edges`) | Mathlib | volume = sum of degrees; the `Σvol ≤ 2E` accounting |
| `Nat` arithmetic / `log` bounds, `Finset` induction | Mathlib | the `3E/4 − V ≥ E/2` step and the `9/8`-growth radius bound |

The cycle-independence and cycle-space payoff is therefore **already owned** by
`LargePrimeGraph.lean`; the kept non-tree edges plug straight into
`IsTree.linearIndependent_edgeDiff`.

## Missing components (prove generically, smallest first)

1. **`BallDecomposition` structure** — a finite partition of the non-isolated
   vertices into balls, each with a BFS tree, recording per-ball
   `vol`, `boundary`, with the invariant `boundary ≤ vol/8` at the stopping
   radius. *No Mathlib analogue; this is the new object.* Build on
   `SimpleGraph.dist` / a `Finset`-indexed sequential construction.
2. **`cut_le_quarter`** : `∑_balls boundary ≤ (∑_balls vol)/8 ≤ 2E/8 = E/4`.
   Pure `Finset.sum` monotonicity over (1) + the double-counting lemma
   `∑ vol = 2·#internal + #cut ≤ 2E`.
3. **`keptNonTree_ge_half`** : `E − cut − tree ≥ E − E/4 − V`, with `tree ≤ V`
   (a forest on `V` vertices has `≤ V` edges) and the hypothesis `V ≤ E/4`.
   `tree ≤ V` is `SimpleGraph`/forest cardinality — likely already in Mathlib
   (`SimpleGraph.IsAcyclic` / `IsTree.card_edgeFinset`), else a 5-line lemma.
4. **`radius_log_bound`** : each failing layer multiplies `vol` by `> 9/8`,
   `vol ≤ 2E` ⇒ radius `< log_{9/8}(2E)`. A `Nat`-geometric-growth induction.

## Non-obligation (the gate's point)

None of the above — and none of the inherited facts — says anything about the
*running time of the weighted-contraction oracle*. The lemma is exact finite
combinatorics; it certifies the cycle-extraction stage, not a speedup. A fully
green formalization would **not** discharge the `T = q^{o(1)}` assumption, exactly
as the audit (PR #6776) found for the five fabricated files. Keep that boundary
explicit in the Lean docstring.
