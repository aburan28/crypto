# Bounded detector for the forced singular Wiedemann round

## What was missing

The [round-cost audit](ROUND_COST_AUDIT.md) records a gap in the preprint's
singular-block path. The source states the abort branch explicitly:
Algorithm H'' step (iii) says “If `B` is singular modulo `ℓ` (detected by the
solver), end the round” (PDF p. 35). But neither stated solver input covers
that detection step:

- `(W″)` (PDF p. 34) is a solver for a **nonsingular** sparse system. It
  returns a solution with probability at least `1 − O(f)/ℓ`, checked by one
  extra product.
- `(W′)` (PDF p. 33) is a Las Vegas solver for a **consistent** system of
  rank `r`, using `O(r)` products.

A singular block is neither nonsingular nor consistent in general, and the
paper does not state a detection probability, an attempt bound, or a cost for
the “detected by the solver” step. So the abort branch exists, but the cost of
reaching it is unpriced. That is the gap this note addresses.

This note supplies a simple bounded detector for the forced singular block
identified in [the report](README.md), tests it on the same abstract control
that made the uncapped solver hang, and states exactly what remains a
specification obligation.

## Forced block

In the paper's multiplicity model, each accepted decomposition row is a
count vector of `m` factor-base points, so its entries sum to `m`. At the
sampled shift `ν = m` the top block is `B = T′ - mI`. Every row of `B` then
sums to zero, so `B` annihilates the all-ones vector and is singular. If an
ordinary row has right-hand side `r` with entry sum `m`, and `ℓ > ν₀ ≥ m`,
then `m ≠ 0 (mod ℓ)` and the system `x B = -r` has no solution: summing the
coordinates would give `0 = -m`. The abstract implication and the pinned
`multRow` link are kernel-checked in
[`row_sum_obstruction.lean`](row_sum_obstruction.lean) and
[`row_multiplicity_link.lean`](row_multiplicity_link.lean).

## Why the uncapped verified solver does not terminate

A verified Wiedemann attempt either returns an `x` with `x B = r` or it
fails verification. On the inconsistent forced system **every** attempt
fails verification. The upstream toy `wied_solve` retries with a fresh
random `u` until verification succeeds, so it does not terminate. The
earlier [control](singular_path_control.json) observed exactly this: the
sparse helper hit a two-second cap while the dense helper reported the
block singular.

## Capped detector

Change the solver interface by one constant: make at most `K` verified
attempts, and if none verifies, return “failed” and end the round. This
supplies the behavior step (iii) attributes to the solver; it does not need
a singularity **certificate**, only a decision.

Cost of one attempt on a block of size `f` with sparsity `w`:

- at most `2f` products by `B` for the Krylov sequence and `f-1` more
  while building the candidate, each product `O(w)` field operations;
- Berlekamp–Massey on `2f` terms, `O(f²)` field operations;
- candidate construction, `O(f²)` field operations.

So `K` attempts cost `O(K(fw + f²))` field operations and `O(f)` field
elements of working memory (Krylov terms, BM polynomials, one candidate
vector). With fixed `K`, this is the same asymptotic time as the paper's
per-solve budget and is compatible with the paper's `p^{1/m+o(1)}` space
claim. In particular it avoids the `2f²` extra memory of Wiedemann's
deterministic singularity certificate, which would exceed that space claim.

On a **nonsingular** block, the paper's `W″` bound says one attempt fails
with probability at most `C f/ℓ`, but writes only `O(f)/ℓ` and gives no
numerical `C`. `K` independent attempts then fail with probability at most
`(C f/ℓ)^K`. Since the paper uses `ℓ > 4f²`, this is below `(C/(4f))^K`; for
`f ≥ 12` and `C ≤ 8`, three attempts give at most `(8/48)^3 = 1/216`, inside
the `0.048` slack between the paper's chain value `497301/1024000` and its
stated `7/16`. A larger fixed `K` only shrinks this term. For the asymptotic
`p^{2/m+o(1)}` claim no numerical `C` is needed: any fixed finite `C` makes
`(C f/ℓ)^K = O(f^{-K})`, which is absorbed in the paper's `o(1)`. On a
singular block the detector ends the round after at most `K` attempts; on the
forced inconsistent block it always does so, because no attempt can verify.

The detector can in principle return “failed” on a nonsingular block. That
is a false failure, already charged in the probability budget above. It
cannot silently accept a wrong solution: the one extra product is the
verification step, and the final CRT/point check remains in place.

## Reproduced control

The primary control is the dependency-free Rust crate
[`singular_path_native/`](singular_path_native/) (entry `src/main.rs`).
`cargo test --release` passes its five tests, and `cargo run --release`
runs the capped detector on the same 42-dimensional, `F_7057`,
row-sum-seven matrix with `K = 3` and deterministic SplitMix64 streams
(master seed 7):

- forced shift `ν = 7`: the certificate confirms zero shifted row sums and
  right-hand-side sum `-7`; the detector returns `failed` after exactly
  three attempts and 252 matrix–vector products. Each attempt's
  Berlekamp–Massey output has degree 32 with a zero leading coefficient, so
  the candidate-construction branch is skipped and the attempt ends after
  the `2f` Krylov products.
- nonsingular shift `ν = 2`: the native determinant check returns
  `1014 ≠ 0`; the detector returns a verified solution in one attempt and
  116 products.
- a 200-seed sweep of the nonsingular case solves every seed in one attempt,
  with zero failures.

The full native receipt is
[`singular_path_native_receipt.json`](singular_path_native_receipt.json),
and the timed run log is
[`singular_path_native_run_0.log`](singular_path_native_run_0.log). The
earlier [`singular_path_capped_control.py`](singular_path_capped_control.py)
is retained as a historical prototype: its
[`receipt`](singular_path_capped_control.json) records the same forced and
nonsingular outcomes using the pinned upstream Python helpers, but it is no
longer the cited native control.

## Scope

This is a small abstract field control plus an interface argument, not a
curve transcript, not an independent proof of Wiedemann's probability
bound, and not a re-derivation of the paper's Theorem 1. It shows that the
forced singular round has a bounded, terminating handling with the paper's
stated asymptotic time and space. The paper's step (iii) already instructs
the solver to end the round when it detects a singular `B`; what it does not
state is a detection probability or attempt bound. This note supplies one
(`K` capped verified attempts), and its finite `C ≤ 8`, `f ≥ 12` check keeps
the paper's `7/16` constant; for the asymptotic exponent no numerical `C` is
needed. This interface must still be attributed to the algorithm.
It does **not** establish the paper's coverage, generation, counting or
full expected-cost theorem, and it does not produce a finite cube-root
crossover. The cap constant and the `C ≤ 8` check above are finite
sufficient conditions, not claims about the paper's exact hidden constants.
