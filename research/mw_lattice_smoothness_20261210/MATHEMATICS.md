# Candidate mathematics: the Mordell–Weil-lattice factor base

These are candidate constructions, not established algorithms. Novelty is
`novelty-unverified`; every forward-looking quantity is `[pcc:unverified]`.
`SOURCES.md` records the closest prior mechanisms found.

## 1. What a smoothness structure must provide (recap)

Let `G = ⟨P0⟩` be a prime-order subgroup of `E(F_p)`, `#G = r`. Per the section
criterion (`research/smoothness_fp_20261205/NOTE.md`) a useful smoothness
structure is a free relation module `M`, a homomorphism `π : M → G`, a smooth
set `D ⊆ E(F_p)`, and a **cheap** section `s : D → M` with `π(s(Q)) = Q`. The
three cost-bearing quantities for the resulting index calculus are the
factor-base size `B`, the amortised decomposition cost `c_D/ρ`, and the sparse
linear algebra `~B²`. A representation that changes coordinates but leaves
`c_D/ρ` and `B` where Semaev puts them is not a result.

## 2. The construction

Let `π : ℰ → C` be an elliptic surface over a number field `K`, with generic
fibre `E/K(C)` and Mordell–Weil group of sections

```
E(K(C)) ≅ E(K(C))_tors × ℤ^ρ ,   ρ = rank,
```

carrying the Mordell–Weil height pairing `⟨·,·⟩` (Shioda). Fix generators
`σ_1, …, σ_ρ` of the free part and a good specialization `t0 ∈ C(K)` reducing
to a prime `p` (Silverman's specialization theorem: `σ_{t0} : E(K(C)) ↪ E_{t0}`
is injective off a thin/bounded-height exceptional set). Reduce mod `p`:

```
τ = φ_p ∘ σ_{t0} : E(K(C)) → Ẽ_{t0}(F_p).
```

**Factor base.** `F = { τ(σ) : σ ∈ Λ, ĥ(σ) ≤ H }`, where `Λ ⊆ E(K(C))` is the
Mordell–Weil lattice and `H` a height bound chosen so `|F| ≈ B`. Equivalently
`F = τ({ Σ n_i σ_i : Σ n_i² · (Gram) ≤ H })` — the image of the bounded-norm
lattice vectors.

**Section (the candidate `s`).** A target `Q ∈ Ẽ_{t0}(F_p)` is *lattice-smooth*
if it is `τ` of a bounded-coefficient lattice combination:

```
Q = τ( Σ n_i σ_i )   with   Σ|n_i| ≤ m  (or  ĥ ≤ H'),
```

and `s(Q) = (n_1, …, n_ρ) ∈ M = ℤ^ρ`. The module map `π = τ ∘ (coordinates)`.
Finding `s(Q)` is a **closest-/bounded-vector decomposition** of `Q` over the
images `τ(σ_i)` in `G` (after the cofactor projection `[h]`).

## 3. Lemma B and the exact measurement target

The honest prior (NOTE Lemma B) is that this **collapses**: because each section
is *rigid* (the unique curve in its divisor class), "find the section through a
prescribed fibre point" is polynomial-time equivalent to the bounded-coefficient
decomposition of that point over the generators' images. So generically the
factor base is the Semaev factor base in different coordinates, with the same
`c_D/ρ`.

The only way out is **quantitative**, and that is what the protocol measures:

> Does the *reduced* Mordell–Weil lattice (short, near-orthogonal generators;
> known relations) make the bounded-coefficient decomposition of a target —
> a CVP/BDD instance in the Gram lattice — strictly cheaper than Semaev
> elimination for the **same** target support, under full cost accounting?

Expectation: no. CVP over the Gram lattice is itself exponential in `ρ` in the
worst case, and the rank available at a good specialization is small (`ρ ≤ 8`
for a rational elliptic surface, `≤ 18` for a singular K3), so `B = |F|` is tiny
unless `H` is pushed, at which point section heights grow and `τ` leaves the
low-support regime (the exact behaviour `gj_section_smoothness` saw: low degree
only for small tower level). The measurement either kills the lead at `C/R > 1`
or surfaces a genuine constant.

## 4. The tangent-cone collision diagnostic (Lemma C residue)

Two sections `σ, σ'` collide on the fibre over `t` iff `σ(t) = σ'(t)`, i.e. the
difference section `δ = σ − σ'` meets the zero section; NOTE Lemma C locates
these by the **tangent cone at `O` of `δ`**. The relations of the lifted factor
base are exactly these collisions. The diagnostic:

- compute, per prime, the collision multiset of the bounded-height section set,
  and compare it to the tangent-cone prediction (the NOTE's positive-control
  blocks: 2,596–6,128 pairs vs chance 6–330 at `p ∈ {1021,…,8191}`);
- test the one preregistered prediction that failed in the NOTE (smooth-set
  coverage vs the 20 random-base arms at `p = 4093, 8191`) on the *reduced* basis
  — is the deviation a collision-block statistic (NOTE §6) or a decomposition-
  cost signal? If the former, it has no bearing on `c_D/ρ` and the lead is
  closed on this axis; if the latter, it is the first real crack.

## 5. Arm A2 — two elliptic fibrations, one Néron–Severi lattice

A K3 (and some rational elliptic) surface admits **distinct** elliptic
fibrations `π_1, π_2`. Each gives a section lattice `Λ_1, Λ_2` sitting in the
same Néron–Severi lattice `NS`, related by a lattice isometry fixing `NS`. This
is the one genuinely new mechanical idea from the pointer: two different section
factor bases — two homomorphisms `π_1, π_2 : M → G` sharing the group `G` — on
the **same** point set.

Falsifiable sub-question: does `π_2` expose relations `π_1` does not, or does
Lemma C force the two collision structures to carry identical decomposition
information (because both difference sections meet the same zero section through
their own tangent cones)? Mezzedimi's *Non-thin rational points for elliptic K3
surfaces* (arXiv:2404.06844) gives the existence/geometry of a **second**
fibration for elliptic K3s (and classifies those lacking one), so the surface
panel can be chosen to *have* two fibrations or, as a control, to lack one.

## 6. Thin sets / the (weak) Hilbert property — the bound on the companion lead

The companion lift-selector lead (L13) asks whether relation-bearing lifts form
a **thin set** (Serre) that a cheap algebraic condition could isolate. The
Gvirtz-Chen–Mezzedimi results answer in the governing direction:

- *Non-thin rational points for elliptic K3 surfaces* (arXiv:2404.06844): an
  elliptic K3 over a number field with a **second** fibration satisfies the
  *potential Hilbert property* — rational points are **not thin** after a finite
  base extension.
- *A Hilbert Irreducibility Theorem for Enriques surfaces* (arXiv:2109.03726):
  via the **over-exceptional lattice** rank bound, Enriques surfaces and most
  Picard-rank > 6 K3s satisfy the **weak** Hilbert property (Campana /
  Corvaja–Zannier) after a uniformly bounded extension.

Read against the lead: where (weak) Hilbert holds, the relation-bearing fibres
are non-thin, hence **not** isolable by a thin algebraic selector — the
theorem-level version of what L13 saw empirically (0 nontrivial successes;
near-orthogonal lift heights). The attacker's only room is where these theorems
**fail**: the classified elliptic-K3 families **without** a second fibration,
and the finite over-exceptional-lattice exceptions. Two caveats, stated so the
lead is not oversold:

1. **Characteristic 0.** The Hilbert-property results govern the `ℚ(t)` /
   number-field *lift*, not the mod-`p` reduction where the factor base lives.
   They constrain the lift-selector lead, not directly the decomposition cost.
2. **Rank jump on reduction.** `ρ` can increase under reduction mod `p`; the
   specializations where it does are themselves a thin set. This both explains
   why extra relations are rare and is the one place the reduced lattice could,
   in principle, be richer than the generic fibre — a phenomenon to record, not
   assume.

## 7. No-go / boundary

- **Lemma A.** A homomorphic (or near-homomorphic) readout out of prime-cyclic
  `G` is constant or is the discrete log itself. No "scalar-linear surface
  coordinate" on a non-anomalous curve escapes this (the anomalous first-order
  readout `research/elliptic_surface_tangent_20261209/` is the only homomorphic
  case, and it only recovers the already-broken `#E = p` curves).
- A new lattice coordinate, a section, or a collision formula is **enabling
  mathematics only**. Positive closure needs actual decomposition witnesses
  recovered by curve arithmetic and a fully-charged `C/R ≤ 0.90` on matched
  development and holdout sizes.
- This is not presented as a sub-`√` ECDLP method. The matched-rho gap is the
  distance remaining, reported per the success criterion, not a pass/fail gate.
