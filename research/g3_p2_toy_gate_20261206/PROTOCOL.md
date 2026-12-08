# Genus-3 P2 toy end-to-end + fake-resistant gate — round 1 design

Current goal (the genus-3 HECDLP objective). This is obstruction **O5 / P2** of
`research/g3_affine_isogeny_points_20261202/OBSTRUCTION.md`: in a covered
`(2,2,2)` affine-type case the degree-8 isogeny `Φ : J(C) → B = J/K` must be
**evaluated on the two target classes as concrete divisors on the plane quartic
`X`** (where `B = Jac(X)`), after which Diem's line sieve handles the image DL.
It is the handed-off part (b) of the 2026-12-03 structure-lead item ("not
attempted, stopped before any gate design, left to a fresh narrower session").

This round delivers the **gate design + protocol only** — analytical, local, no
run. Round 2 is the native toy implementation (§6).

**Authorized scope.** Toy/synthetic genus-3 curves at tiny `p` (brute-force DL
feasible) only; academic cryptanalysis of the owner's pinned research goal. No
operational target, no real key, no challenge instance. Every number
`[pcc:unverified]`. New directory; does not edit the owning lane.

## 1. Setting (from THEORY.md Prop 1)

`C/F_p` genus-3 hyperelliptic; `K ⊂ J[2]` an `F_p`-rational maximal isotropic
subgroup (`#K = 2^3 = 8`); `Φ : J → B = J/K` the quotient `(2,2,2)`-isogeny of
degree 8, defined over `F_p`; `G ⊂ J(F_p)` of prime order `r ≈ p^3`, odd. Prop 1:
`K ∩ G = {0}`, `Φ|_G` is a group isomorphism onto `Φ(G) ⊂ B(F_p)`, and
`D_2 = [k]D_1 ⇔ Φ(D_2) = [k]Φ(D_1)`. When `B = Jac(X)` for a plane quartic `X`,
the image DL is `Õ(p)` by Diem — **only if** `Φ(D_1), Φ(D_2)` are produced as
concrete divisor classes on `X`.

## 2. The fake to exclude: the homomorphism-on-G

THEORY.md §1: *"The abstract group side is trivial: on the odd part `Φ|_G` is
literally `D ↦ D + K`, and `G ≅ Φ(G)` canonically."* So there is a free, correct
**group** map that transports the DL and would make any end-to-end check that
works **inside the abstract quotient `J/K`** succeed — while producing **no
concrete divisor on `X`** and therefore nothing Diem's sieve can consume. Call
this the **homomorphism-on-G fake**:

> **Fake F.** Compute in `J(C)(F_p)` and declare `Φ(D) := D + K ∈ J/K`,
> represented by any handle on the coset (e.g. a canonical Mumford rep of `D`
> plus the tag "mod K"), and solve the DL by ordinary arithmetic in `J/K` (or in
> `G` itself). No point of `X` is ever produced.

Fake F is not an attack: it never leaves `J(C)`, so it yields none of Diem's
`Õ(p)` cost reduction; the cost is just the HECDLP on `C` (`Õ(p^{4/3})` or rho
`Õ(p^{3/2})`). A gate that a genuine geometric `Φ` passes **and Fake F fails** is
the object of this round. The danger is a round-2 implementation that
accidentally measures Fake F (working in `J/K`) and reports a false P2 success.

A subtler fake must also be excluded:

> **Fake F'.** A *table* keyed to the planted instance: a function that returns a
> pre-chosen `X`-divisor for the specific `D_1, D_2` (or for the specific `G`),
> encoding the known `k`, without being a single algebraic map valid off `G`.

## 3. Design principles (what makes the gate fake-resistant)

1. **Verifier lives only in `Jac(X)`.** The gate is computed entirely with `X`'s
   own Cantor/Mumford arithmetic on the plane quartic — an implementation that
   never references `J(C)`, `K`, cosets of `J/K`, or any `J(C)`-side discrete
   log. The prover hands the verifier a **concrete effective divisor on `X ⊂ P^2`**
   (a Galois-stable multiset of points on `X` over `F_p` or a named extension);
   anything that cannot be presented as such is rejected at T1. This alone kills
   Fake F, which produces no `X`-divisor.
2. **Tested off `G`.** Every homomorphism/consistency test draws inputs from
   `J(C)(F_p)` at large (and from `J[2]`, `K`, and random non-`G` classes), not
   from `⟨D_1⟩`. A map that is only correct on `G` cannot satisfy additivity in
   `Jac(X)` for random `D, D' ∉ G`.
3. **One public algebraic map, audited on fresh inputs.** The prover commits to a
   single evaluation procedure that is a function of public data only
   (`C`, the model `X`, the theta/Aronhold structure fixing `Φ` — all already in
   the lab's model builder) with **no per-instance constants**. The verifier
   audits it on fresh random inputs the prover did not see when committing. This
   kills Fake F' (a per-instance table cannot answer fresh inputs consistently).
4. **No `J/K` oracle.** The gate never calls a routine that reduces mod `K`;
   the only group law the verifier uses on the image side is `Jac(X)`'s.

## 4. The gate (tests)

Let `Ψ` be the prover's claimed evaluation `D ↦ Ψ(D)`, output as an effective
divisor on `X`. All classes below are taken in `Jac(X)` via `X`'s own arithmetic.

- **T1 — realisation.** `Ψ(D)` is an effective divisor of the expected degree on
  the *actual* quartic `X` (every point satisfies `X`'s defining equation;
  the divisor is `Gal(\bar F_p/F_p)`-stable, i.e. an `F_p`-rational class).
  *Fake F fails here (no `X`-divisor).*
- **T2 — kernel.** For every `κ ∈ K`: `[Ψ(κ)] = 0` in `Jac(X)`, and for random
  `D` and `κ ∈ K`: `[Ψ(D+κ)] = [Ψ(D)]`. (`Φ` factors through `J/K`.)
- **T3 — additivity off `G`.** For random `D, D' ∈ J(C)(F_p)` (drawn broadly,
  incl. `D, D' ∉ G`): `[Ψ(D+D')] = [Ψ(D)] + [Ψ(D')]` in `Jac(X)`, and
  `[Ψ(O)] = 0`. *This is the core separation: Fake F / F' cannot be additive in
  `Jac(X)` on inputs they do not control.*
- **T4 — degree/pairing.** On toy `ℓ`-torsion (`ℓ` odd, small), the induced map
  on pairings satisfies the isogeny relation `e_B(Ψ(x), Ψ(y)) = e_J(x, y)^{deg Φ}`
  with `deg Φ = 8` (equivalently the compatible Weil/Tate relation for the dual).
  A fake cannot reproduce the degree-8 scaling.
- **T5 — order on `G`.** `ord([Ψ(D_1)]) = r` in `Jac(X)` (injective on `G`).
- **T6 — O5 kill test / end-to-end.** Plant `D_2 = [k]D_1` in `G`; compute
  `[Ψ(D_1)], [Ψ(D_2)]` and solve the image HECDLP in `Jac(X)` by brute force
  (toy size), recovering `k'`. Gate passes iff `k' = k` **and** steps T1–T5 held
  **and** the DL used only `Jac(X)` arithmetic. A genuine `Φ` passes; a pipeline
  that silently ran Fake F cannot reach T6 because it fails T1.

**Separation claim (to establish/tighten in round 2).** A procedure `Ψ` that passes
T1 (always lands on `X`), T2 (kills `K`) and T3 (is additive in `Jac(X)` on all
of `J(C)(F_p)`) is, by rigidity of homomorphisms of abelian varieties, the
restriction of a genuine `F_p`-isogeny `J → Jac(X)` with kernel ⊇ `K`; degrees
(T4) then pin it to `Φ` up to automorphism. Hence no map agreeing with Fake F
(defined only on `G`, no `X`-divisor) can pass the gate. Round 2 states this as a
checkable lemma and lists the finite test budget (how many random `D` suffice at
toy `p` for T3 to force additivity, not just sample it).

## 5. Why this is the right kill test for O5

O5's own kill test is "a toy-size end-to-end check (two points, brute-force DL on
`Jac(X)`) that fails." T6 is exactly that, hardened by T1–T5 so that a *pass*
cannot be the abstract Fake F in disguise. A failure localises the gap (which of
realisation / kernel / additivity / degree / DL fails), which is the research
signal O5 asks for.

## 6. Round-2 implementation plan (native Rust, toy)

Reuse the native field-tower + model machinery of
`research/g3_twist_fraction_native_20261204` (the chi_18 evaluator) and
`lean/TwoPointReduction.lean` (Prop 1 group content).

1. Pick a toy affine-type `(2,2,2)` instance at tiny `p` (say `p ≤ 47`) from the
   census where `B = Jac(X)` has an `F_p` plane-quartic model (coverage ≈ 75.8%);
   build `C`, `J(C)` Mumford arithmetic, the rational maximal isotropic `K ⊂ J[2]`,
   a prime-order `G`, and `X` with its theta/Aronhold structure.
2. Implement Route A (THEORY.md §2): Mumford → level-4 theta, Lubicz–Robert
   `(2,2,2)` isogeny step for `K`, theta → effective degree-3 divisor on `X`.
3. Implement `Jac(X)` arithmetic independently (Cantor on the quartic / Mumford
   on its hyperelliptic-if-applicable or general-position divisor reduction).
4. Run the gate T1–T6; keep raw failures. Toy size, no speed or breakthrough
   claim; results `[pcc:unverified]` pending a validator + replay.

If Route A's theta step is too heavy for round 2, fall back to Route B
(THEORY.md §3) for the same gate; the gate (§3–4) is route-agnostic.

## 7. Scope and limits

Toy only; this round is a **design**, not a measurement — no instance has been
built or run here. The separation claim (§4) is argued, not yet machine-checked.
No leaderboard/ecbench row, no speed or headline claim. `[pcc:unverified]`.
