# The escape criterion for the class-group ECDLP bridge

Founding document of the bridge lane. Status: theory + first measurement
(pairing channel). Everything tagged `[pcc:unverified]` where it is a claim
about the world rather than a citation of machine-checked code.

## 1. What is now machine-checked

The corrected simulation lemma of `research/p192_cg_simulator_20261204/`
is formalized end-to-end in dependency-free core Lean 4 (PRs #6872,
#6874, #6875, #6876, #6878, #6879, #6880; `lean/SimulatorHbad.lean` is
the assembled statement):

> For the curve-aware generic model with counted moves — handles carry
> formal labels `(a, b)`, group operations add labels, class moves scale
> them by public per-edge scalars, points are `[a + b·D]·G_curve`, tokens
> merge by point equality, the adversary is any function of the token
> transcript — the success probability is at most
> `(B²/2 + B + 4)/(N−1) + 1/(N−1)`.

Every layer is machine-checked: Lemma A (label invariant),
Lemma B (token structure), Lemma C (coupling core + adaptive
run-induction), `hsucc` (success ⇒ coincidence or blind match), `hbad`
(coincidence counts via linear-condition fibers), and the two assembled
capstones `simulator_bound_full` / `probability_full`. Axiom audits:
standard plumbing only.

## 2. The model is linear in the challenge

The structural fact this lane is founded on, readable directly from the
machine-checked statements:

- **Lemma A**: a handle's point is `[labA + labB·D]·G` — the D-carrier of
  every handle is an **affine-linear form in D**.
- **Lemma B**: same-curve point equality ⟺ equal values of those linear
  forms mod N — the token world cannot see anything about D beyond
  linear-form values.
- **Lemma C/coupling**: on the no-coincidence event, the true and master
  transcripts coincide — the master's labels ignore D entirely.
- **The counting** (`hbad`): the coincidences are solutions of linear
  congruences `B·u ≡ A (mod N)` with invertible `B` — one scalar each.

So the machine-checked bound governs every adversary whose D-information
flows through **linear** functions of the challenge scalar.

## 3. The escape criterion

**A real-world computation escapes the machine-checked bound only if it
produces an observable that is not a function of (curve, linear-form
value) pairs — i.e. an interaction of D-carriers that is not linear.**

The canonical escape is **bilinearity**: for same-curve handles
`P = [v₁]G`, `Q = [v₂]G` with public linear-form values `v₁, v₂`,

    e(P, Q) = e(G, G)^{v₁·v₂},

and the exponent `v₁·v₂ = (a₁ + b₁D)(a₂ + b₂D)` is a **quadratic** form
in D — outside the model's linear world. Every classical bilinear
channel (Weil, Tate, Frey–Rück) transfers the DLP to the multiplicative
group `F_{p^k}^×`, where `k` is the embedding degree; the price of the
channel **is** the price of the DLP in the transfer field. This round
measures that price at the lane's own instances (CHANNELS.md C2,
`pairing_price.sage`): dead at every measured instance, with the generic
61-bit prime-order instance at the **maximal** embedding degree `k = r−1`
exactly.

## 4. The organization of the bridge search

The criterion splits all candidate bridges into three classes:

1. **Linear label actions** (richer move sets: ray-class levels,
   conductor-n structures, level data): the machine-checked lemmas are
   stated over an abstract spec — nothing in the proofs constrains
   *which* moves exist, only how they act on labels. Adding moves whose
   handle action stays in the linear-form world disturbs no layer of the
   proof. Such a bridge is bounded.
2. **Bilinear interactions** transferring to `F_{p^k}^×`: priced by `k`
   (measured dead here; the lab's K-163 transfer audit records MOV +
   Frey–Rück at +243.9 bits over matched rho).
3. **Non-linear interactions with a different target**: the genuinely
   open class. Candidates: point-to-class encodings (C3 — construct a
   class-side instance from the challenge points whose vectorization
   reveals `D`), self-pairing-type invariants (C4), ray-class fiber
   arithmetic acting non-linearly (C1's escape branch). A bridge in this
   class must transfer the DLP to a group **easier than** `F_{p^k}^×` at
   small `k`.

## 5. Scope and limits

- The criterion governs the model class; it is not a security proof of
  any real curve, and it does not claim all algorithms are in the model.
  It organizes where a sub-√N bridge can and cannot come from.
- The simulator's toy instances include one anomalous curve
  (`p = 61`, trace 1 — Smart-trivial DLP, pairings degenerate) and one
  special-trace curve (`p = 149`, trace −1). Disclosed and flagged in
  this round's frozen results: the toys measure the model's label
  algebra, not instance security.
- The model **undercharges** real crater walks (one unit per move; a real
  walk of length L costs ~L isogeny computations) — the accounting gap
  is conservative, in the safe direction for the bound (C6).

[pcc:unverified]
