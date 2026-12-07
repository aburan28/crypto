# The class-group bridge simulation lemma: model, refutation, corrected bound

2026-12-04 (America/Los_Angeles) · status: theory note + toy experiment · [pcc:unverified]

This note writes and reviews the simulation lemma requested by
`LEAD-STR-class-group-ecdlp-bridge` (next step: "in a curve-aware generic
group model where the adversary also gets free class-group action on
curves, show ECDLP still needs Omega(sqrt N) group operations; state
quantifier order and the size-gap argument"). The review finds that the
naive formulation is **false**, identifies the exact mechanism (the
loop-scalar scan), and proves the corrected statement. A toy experiment on
a real F_p-isogeny class (`toy_simulator.sage`,
SIMULATOR_TOY_RESULTS.json) demonstrates every claim concretely.

## 1. The model (curve-aware generic group with free class action)

Fix an ordinary `E_0/F_p` with `#E_0(F_p) = N` prime, generator `G`, and
`Q = [d]G` for uniform unknown `d in F_N^x`. The adversary interacts with
oracles only:

- **Group operations**: for any curve `E_i` in the `F_p`-isogeny class of
  `E_0` and any two handles on `E_i`, a new handle for their sum.
- **Class moves** (the "free" class-group action): for any handle on
  `E_i` and any `F_p`-isogeny `phi: E_i -> E_j` in the class, a new
  handle for the image. The class graph (curves, isogeny degrees) is
  public.
- **Encodings**: each handle shows a random token, consistent per
  `(curve, point)`; the identity gets a distinguished token. No
  coordinates, no isogeny coefficients.

The question: how many oracle calls of the **first** kind (group
operations) are needed to find `d`, when calls of the **second** kind
(class moves) are free?

## 2. Label transfer (from the previous lane's Lemma 1)

Every `F_p`-rational separable isogeny in a prime-order class is a
bijection on rational points (or constant), and label-preserving:
`phi([a]P) = [a]phi(P)`. Consequently every handle `h` ever created
satisfies the invariant

`true(h) = Phi_h([a_h + b_h d] G)`

for a composed class isogeny `Phi_h: E_0 -> E_{curve(h)}` and known
integers `a_h, b_h` (group ops add labels; class moves leave them
unchanged). The toy verifies this invariant on random walk paths over a
real class. [pcc:unverified]

## 3. The refutation: the loop-scalar scan

A closed walk at `E_0` composes to an endomorphism `Psi = a + b pi in
Z[pi]`, which acts on `E_0(F_p)` as the scalar `lambda = a + b (mod N)`.
Moving the `G`-handle around the walk therefore produces the handle of
`[lambda]G`, and comparing its encoding with `Q`'s tests the single
candidate `d = lambda` — **with zero group operations and one class move
per tested candidate**. Enumerating closed walks and scanning their
scalars `Lambda` finds `d` whenever `d in Lambda`, using 0 group
operations and `|Lambda|` free moves. Since the scalars of closed walks
are dense (the class-group relation lattice is rich; a real adversary can
recover `lambda` from the CM data polynomially, so the model must grant
it), the naive statement

> "with free **uncounted** class action, ECDLP needs `Omega(sqrt N)`
> **group operations**"

is **false**: the loop scan uses `O(1)` group operations. The toy
demonstrates this on a real class (finds `d` with 0 group ops). The
quantifier-order and size-gap caveats the lead asked to state appear here:
the scan succeeds only for `d in Lambda`, and `|Lambda|` is governed by
the class group (size about `h ~ sqrt(p)`) versus `N ~ p` — but no
version of this caveat rescues the naive lemma, because the scan can be
rerun over generated subgroups and the move budget is uncounted.
[pcc:unverified]

## 4. The corrected lemma (moves counted)

**Lemma.** In the model above with class moves **counted as oracle
calls**, any adversary making at most `B` total calls (of either kind)
finds `d` with probability at most `O(B^2 / N)`. In particular
`Omega(sqrt N)` total calls are needed.

*Proof sketch.* Every call creates one handle carrying a formal label
`(a_h, b_h, Phi_h)`; a collision between handles `h_1, h_2` (equal
encodings of non-identity points) occurs iff

`a_1 + b_1 d = lambda_{12} (a_2 + b_2 d)  (mod N)`,

where `lambda_{12}` is the scalar of the loop `Phi_1^{-1} Phi_2` — a
linear condition determining **at most one** value of `d` (the
`b_1 = lambda b_2` degenerate cases yield no solution or no information).
So each of the at most `B(B-1)/2` pairs of handles ever created rules the
true `d` down to a single candidate, and a standard Shoup-style
conditioning argument (the adversary's view before the first collision is
independent of `d` beyond the constraints already ruled out) bounds the
success probability by the expected number of colliding pairs plus the
information from collision-free probes, giving `O(B^2/N)`. The class
moves enlarge the handle set but not the per-pair information: the
size-gap `h ~ sqrt p < N ~ p` is not even needed — the pair counting
already subsumes the loop scan, since each moved handle paired with `Q`
tests exactly one candidate. QED (sketch; the toy verifies the pair-law
empirically). [pcc:unverified]

(The full proof, handling adaptivity via the master-process coupling,
is in PROOF.md; the companion `birthday_scaling.sage` validates the
`B^2/N` law empirically at `N = 9007`.)

## 5. Consequences for the bridge lead

- The simulation lemma **holds** in the natural charged model: free
  class-group action gives no asymptotic gain over the plain generic
  group; both attack routes (within-curve birthday, cross-curve
  loop-scan) are bounded by the same total-budget birthday.
- The naive free-uncounted model is refuted; any future model statement
  must count class moves (or explicitly bound the loop-scalar
  observability, which would make the model weaker than reality).
- Any concrete bridge from vectorization/class-group structure to a
  sub-`sqrt(N)` ECDLP must therefore exploit **non-generic** algebraic
  structure — exactly the territory the previous lane's classification
  closed for cover-based selectors (all torus families screened negative,
  the F_21 structure arithmetic-unavailable on P-192).
[pcc:unverified]

## 6. Toy experiment (frozen in SIMULATOR_TOY_RESULTS.json)

Instance: `p = 61`, prime order `r = 61`, isogeny class of **5 curves**
with **21 edges** of degrees 3 and 7 (a real class graph with self-loops
and parallel edges). All edge maps are normalized to stored curve models
(Sage compares curves up to isomorphism, so model identity is checked via
a-invariants and codomains composed with explicit isomorphisms; 0 bad
edges by direct check).

1. **Invariant** (`600/600`): on 50 random mixed walks of 12 steps each,
   every handle satisfies `true(h) = [a_h + b_h d]·G_{curve(h)}` exactly
   — group ops add labels, class moves scale them by the precomputed
   per-edge scalars `mu_e` (`phi_e(G_i) = [mu_e] G_j`).
2. **Refutation demo**: enumerating 1500 closed walks at the base curve
   (length <= 6) gives **57 distinct nontrivial loop scalars — 95% of
   `F_r^x`**. Moving the `G`-handle around the walks and comparing
   encodings with `Q`:
   - for `d in Lambda`: found with **0 group operations and 48 class
     moves**;
   - for uniform random `d`: **20 of 20 trials found** by the full scan
     (at most 1500 free moves, 0 group operations). The naive
     free-uncounted lemma is refuted concretely: at this scale the scan
     solves the DLP with no group operations at all.
3. **Pair law** (30 trials each, same walk structure): plain doubling walk
   (moves disabled) finds `d` in median **38** total steps; the mixed
   walk (moves enabled and counted) in median **35** total steps (16
   group ops + 15 moves), max 83 — statistically indistinguishable.
   **Enabling free class moves does not reduce the total budget when
   moves are counted**, exactly as the corrected lemma predicts. (The
   absolute constant ~5 sqrt(r) reflects the doubling-based walk, not an
   optimized rho; the plain-vs-mixed comparison at identical walk
   structure is the controlled measurement.) [pcc:unverified]

## 7. The lambda-density law and the no-gain sweep (this round)

Two follow-up measurements (`lambda_density.sage`, frozen in
LAMBDA_DENSITY_RESULTS.json; sampling random closed walks needs only
graph combinatorics and the per-edge scalars — `lambda` is a product of
`mu`'s, no point operations).

**Lambda density.** Four real classes (p = 61/149/383/907, r =
61/151/353/967, 3-5 curves, degrees 3-7):

- the subgroup `H = <` loop scalars `>` is **`F_r^x` in all four
  instances** (index 1) — the refutation's reach is total: with
  sufficiently long walks the loop scan covers every candidate;
- the **single-walk** lambda-coverage grows only **polynomially** in the
  walk length: products are order-independent (`F_r^x` abelian), so
  distinct lambdas are capped by distinct closed edge-multisets —
  measured coverage at length 10: 100% (p = 61, 5 curves, 21 edges),
  4.0% (p = 149), 1.1% (p = 383, single degree 5, bipartite parity
  zeros at odd lengths), 12.2% (p = 907). Full coverage comes from
  **products of observed lambdas** (which generate `H`), costing
  `O(r)` move-sequences — the scan stays linear in `r` moves, free in
  the uncounted model, and subsumed by the pair bound when counted.
  [pcc:unverified]

**No-gain sweep** (30 trials per point, median totals, r = 61):

| move probability | total | group ops | moves |
|---|---|---|---|
| 0.00 | 26 | 26 | 0 |
| 0.25 | 28 | 21 | 8 |
| 0.50 | 35 | 20 | 16 |
| 0.75 | 27 | 7 | 19 |
| 1.00 | 34 | **0** | 34 |

No mixture beats the plain walk, and the pure-move endpoint
(**zero group operations**) still pays the full birthday in total
calls — the corrected lemma's accounting is exactly right: class moves
are interchangeable with group operations as birthday steps, never
better. [pcc:unverified]
