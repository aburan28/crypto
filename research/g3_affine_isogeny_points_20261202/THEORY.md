# Making the affine-type genus-3 (2,2,2) transfer constructive on points

> **Scope correction, 2026-12-04** (`RED_TEAM.md`, `ERRATA.md` E3): coverage figures here refer to prime-order curves with `f` irreducible over `F_p` (about two thirds of prime-order curves; the (5,3) third has no rational `(2,2,2)` kernel); the 18.6% and 75.8% are different populations, so no "lift" is claimed; "a usable kernel exists" means the label function returns +1, whose correctness above `p = 47` rests on the label constant `kappa_p` (see `FOLLOWUPS.md` for the control run since); the twist-only share is 26.4% (no usable kernel) or 25.2% (both kernels twisted), not "about 26% both twisted". `[pcc:unverified]`

**Date:** 2026-12-02. **Standing:** research note; every empirical number is
`[pcc:unverified]` (one cloud session, no independent replay, no pcc claim
filed). **Scope:** public/toy parameters only (odd `p`, prime-order toy
Jacobians); no operational attack on any real key. This note states results and
a pre-registered test; it makes **no speed claim** and claims **no breakthrough**.

Claim classes (controlled-experiment skill): `theorem` (proof given),
`exact_computation` (exact data), `lit` (literature), `heuristic`,
`comparative`, `out_of_scope`.

---

## 0. What is already known, and the one gap this note attacks

For a genus-3 curve `C/F_q` with Jacobian `J = Pic^0(C)` and a prime-order
subgroup `G ⊂ J(F_q)` of order `r`, the cost (`log_q`) of the discrete log is:

| method | exponent α | note |
|:--|:--:|:--|
| Pollard rho on `J` | 3/2 | generic floor `[lit]` |
| GTTD double-large-prime index calculus (`C` hyperelliptic) | 4/3 | `[lit]` Gaudry–Thomé–Thériault–Diem 2007; already beats rho |
| Diem line-sieve index calculus on a **plane quartic** | 1 | `[lit]` Diem, "On the discrete logarithm problem for plane curves" (JTNB 2013): degree-`d` plane model gives `2 − 2/(d−2)`, so `d=4 ⇒ 1`, proven under the hypothesis that some line splits completely into distinct rational points (see `LITERATURE_CHECK.md`, `ERRATA.md` E2) |
| Smith (2,2,2)-isogeny `J(C) → Jac(X)` (pair/tractable kernel) | 4/3 → 1 | `[lit]` Smith 2008/2009; realised over `F_q` by the trigonal construction; density ≈ **18.57 %** of genus-3 hyperelliptic curves |
| **affine-type (2,2,2)-isogeny** [this lab] | 4/3 → 1 (target) | model built over `F_p`; coverage ≈ **75.8 %** of prime-order curves; **map on points open** |

The lab established (`research/g3_affine_twist_20261121`,
`research/g3_affine_isogeny_20261123`, `research/g3_transfer_gates_20261120`),
all `[pcc:unverified]`:

- `[exact_computation]` Every prime-order odd-model genus-3 Jacobian over `F_p` [pcc:unverified]
  (`#J` odd) has **exactly two** `F_p`-rational affine-type Lagrangian kernels
  `K ≅ (Z/2)^3 ⊂ J[2]` (Frobenius-stable, maximal isotropic, "affine type" = not
  Smith's pair/tractable type).
- `[exact_computation]` For `≈ 51.6 %` of affine codomains `B = J/K`, `B` is the
  Jacobian of a **plane quartic `X` over `F_p`** (not its quadratic twist); the
  per-kernel outcome is a coin flip decided by whether `χ_18(B)` is a square in
  `F_p^*` (Lachaud–Ritzenthaler–Zykin over subfields of C; Ritzenthaler, arXiv 0901.2920, Prop 2.3, for finite fields). Because the two kernels are independent,
  **≈ 75.8 % [0.727, 0.786]** of prime-order curves have `≥ 1` kernel whose
  codomain is a genuine `F_p` plane-quartic Jacobian.
- `[exact_computation]` The explicit `F_p` plane-quartic **model** `X` was built
  for such kernels (theta-nulls → Thomae → Jacobi derivative formula → Riemann's
  quartic → Hilbert-90 descent), and verified by point counts on **311/311**
  kernels: `P_X = P_J` on the 159 "Jacobian" kernels, `P_X = P_J(−T)` on the 152
  "twist" kernels.

**The gap.** `g3_affine_isogeny_20261123` says in as many words: *"What this does
NOT give: the isogeny on points (the map `J → Jac(X)`)."* So the 75.8 % figure is
a statement about **codomains**, not a usable transfer: nobody can yet take an
actual class `D ∈ J(C)(F_p)` and produce `Φ(D) ∈ Jac(X)(F_p)` as an object
Diem's line sieve can consume. Closing that is the whole of this lead.

---

## 1. The two-point reduction `[theorem]`

> **Proposition 1.** Let `C/F_p` be genus-3 hyperelliptic, `K ⊂ J[2]` an
> `F_p`-rational maximal isotropic subgroup (`#K = 8`), `Φ : J → B = J/K` the
> quotient isogeny (an `F_p`-isogeny of degree 8), and `G ⊂ J(F_p)` a subgroup
> of prime order `r` (odd). Then:
>
> 1. `K ∩ G = {0}` and `Φ|_G : G → Φ(G) ⊂ B(F_p)` is a group isomorphism onto a
>    subgroup of order `r`.
> 2. For all `D_1, D_2 ∈ G`: `D_2 = [k] D_1 ⇐⇒ Φ(D_2) = [k] Φ(D_1)`.
> 3. Hence the HECDLP of `(D_1, D_2)` in `G` is solved by the HECDLP of
>    `(Φ(D_1), Φ(D_2))` in `Φ(G) ⊂ B(F_p)`, and `Φ` need only be evaluated on the
>    **two** classes `D_1, D_2`.

*Proof.* `ker Φ = K ⊂ J[2]`, so every nonzero element of `K` has order 2; since
`gcd(2, r) = 1`, `K ∩ G = {0}` and `Φ` restricted to `G` is injective. `Φ` is
defined over `F_p`, so it maps `J(F_p) → B(F_p)` and `Φ(G) ⊂ B(F_p)` has order
`r`. `Φ` is a group homomorphism, so `Φ([k]D_1) = [k]Φ(D_1)`; injectivity on
`⟨D_1⟩` gives the equivalence in (2). (3) is immediate: solve the DL in `Φ(G)`,
return the same `k`. ∎

**Lean.** The group-theoretic content of Prop 1 is kernel-checked in
`lean/TwoPointReduction.lean` against Mathlib. The general laws cover any
kernel that is `m`-torsion acting on a subgroup whose element orders are
coprime to `m`: `injOn_of_coprime`, `dlog_transfer_iff` and
`card_map_of_coprime`. The genus-3 endpoints at `m = 2`, odd `#G`, are
`dlog_transfer_iff_two_odd` and `card_map_two_odd`. `tools/lean/proof-gate.sh`
reports PASS on 7 theorems, which use the standard axioms only
(`lean/RECEIPT.md`). The geometric inputs remain hypotheses there: `Φ` is an
`F_p`-isogeny, it maps `J(F_p)` into `B(F_p)`, and `ker Φ ⊆ J[2]`. The
fidelity table is in `lean/PROOF_MAP.md`. Standing `[pcc:unverified]`; pcc
claim `PCC-20261202-e9c501` binds both endpoints and becomes citable once the
`sign` job on `main` has signed its verdict.

**Consequence.** When `B = Jac(X)` for a plane quartic `X/F_p`, Diem's line-sieve [pcc:unverified]
index calculus solves the image DL in heuristic `Õ(p^1)` (`d = 4`, `q ≫ d`),
versus `Õ(p^{4/3})` GTTD on `C` and `Õ(p^{3/2})` rho — but **only if** we can
hand it `Φ(D_1), Φ(D_2)` as divisor classes on `X`. The open problem is now
sharply localised:

> **The crux.** Given `D ∈ J(C)(F_p)` (Mumford form), produce an **effective
> divisor on the plane curve `X ⊂ P^2`** representing `Φ(D) = D + K ∈ J(C)/K`,
> in `poly(log p)` field operations.

The abstract group side of this is trivial: on the odd part, `Φ|_G` is literally
`D ↦ D + K`, and `G ≅ Φ(G)` canonically (Prop 1). The content is **geometric** —
realising the abstract class `D + K` of the quotient ppav as a concrete divisor
on the specific plane model `X` that the lab's theta construction produced. Two
routes below.

---

## 2. Route A — theta-coordinate (2,2,2)-isogeny evaluation

Realise `Φ` on **theta coordinates** of the Kummer varieties, à la
Lubicz–Robert (general `g`) and Cosset–Robert / `AVIsogenies` (`g = 2`,
`(ℓ,ℓ)`), specialised to `g = 3`, `ℓ = 2`:

1. **Mumford → theta.** Map `D ∈ J(C)(F_p)` to its level-`n` theta coordinates
   `θ_J(D)` for a theta structure compatible with `C`'s hyperelliptic model
   (level `n = 4`, since a `(2,2,2)` kernel is isotropic only in a level divisible
   by `2ℓ = 4`). For `g = 3` hyperelliptic this uses the thetanullwerte already
   computed by the model builder plus the point's Mumford data.
2. **Isogeny step.** Apply the Lubicz–Robert isogeny formula for the kernel `K`
   in theta-adapted form: `θ_B(Φ(D))_i = Σ_{t ∈ K'} c_{i,t} · θ_J(D + t)` over a
   level structure in which `K` is standard. The lab's model builder already
   recovered the Frobenius label action `g` and a `g`-stable Aronhold set — these
   fix the theta structure of `B` and are exactly the data this step needs.
3. **theta → divisor on `X`.** Convert `θ_B(Φ(D))` to a point on `Kummer(B) =
   Kummer(Jac X)` and then to an effective degree-3 divisor on `X` (the inverse
   of the Riemann/Aronhold model map), giving `Φ(D)` in a form Diem consumes.

**Load-bearing assumptions.** (A1) correct `g = 3` Mumford↔theta at level 4;
(A2) the induced theta structure on `B` from `K` is the one the model was
descended with; (A3) the working field stays small enough (the model used
`F_{p^56}`; coordinates of a *point* may need only `F_{p^k}` with `k | 7` or
small — to be measured).

**Kill criterion (pre-registered).** At toy `p`, compute `Φ(D_1), Φ(D_2)` by [pcc:unverified]
Route A, read them as classes on `X`, and brute-force the DL on `Jac(X)(F_p)`. If
the recovered `k` does **not** equal the `k` planted in `J(C)` — on a single
verified instance — Route A as implemented is **falsified** (`FAIL_A`).

**Status.** Heaviest route; leans on `g = 3` theta machinery at the edge of the
literature. Highest reuse of the existing lab code.

---

## 3. Route B — geometric correspondence over `F_p`

Realise `Φ` as pushforward along an explicit correspondence `Z ⊂ C × X`:
`Φ([P − P_0]) = (pr_X)_* ( pr_C^* [P − P_0] · Z )`, computed by resultants /
ideal arithmetic over `F_p`, with no theta functions in the *evaluation*.

- For Smith's **pair/tractable** kernel this `Z` is the **trigonal construction**
  (Recillas), explicit over `F_p` — this is the positive control (§5).
- For the **affine** kernel the relevant correspondence is a **tetragonal /
  Prym-canonical** construction (Donagi 1992); an explicit `F_p`-rational `Z` is
  **not** in the reachable literature and is the research object here.

**Handle the lab already owns.** The model builder computes the induced map on
2-torsion `J[2]/K ≅ B[2]` (the Frobenius label action `g` and the Aronhold set).
Any candidate correspondence `Z` must induce **that same** map on the `F_p`
2-torsion dictionary — a cheap, decisive filter on candidate bidegrees before any
expensive divisor arithmetic.

**Load-bearing assumption.** (B1) an `F_p`-rational correspondence of bounded
bidegree realises `K`'s quotient. **Kill criterion.** If no `Z` of bidegree
`≤ (d_max)` reproduces the 2-torsion dictionary at toy `p` (`d_max` frozen in
`PROTOCOL.md`), Route B needs a field extension or is infeasible as stated
(`FAIL_B`).

**Status.** Theta-free evaluation (small fields, fast), but requires new
geometry for the affine kernel. Cleaner if it works.

---

## 4. Why the remaining ~24 % is genuinely out of reach by this route `[der]`

If both of a curve's affine kernels land in the **twist** class, `B = Jac(X)^{tw}`
is geometrically a plane-quartic Jacobian but has **no plane model over `F_p`**
(exactly the `χ_18`-nonsquare obstruction, LRZ). Diem's line sieve needs the
`F_p` plane curve to enumerate `F_p`-lines and points, so those `≈ 24 %` of
curves do not get an `F_p` quartic by this construction and stay at the GTTD
exponent `4/3` here. This is a real boundary of the method, pre-registered as a
**negative control**: a twist kernel must yield `P_X = P_J(−T)` and no usable
`F_p` quartic. (Beating `4/3` on those is a separate, harder question.)

---

## 5. Pre-registered experiment design (feeds PROTOCOL.md)

- **Target / P1 `[exact_computation]`** (grounding, runnable now): at toy `p`, [pcc:unverified]
  for a "good" (non-twist) affine kernel, `#Jac(X)(F_p) = #J(C)(F_p)` exactly and
  prime, so the transfer target is a prime-order plane-quartic DL. *Instrument:*
  independent point counts `#C`, `#X` over `F_p, F_p^2, F_p^3`; reconstruct the
  genus-3 charpoly; compare. *Falsify:* any order mismatch.
- **P2 `[heuristic]→[exact_computation]`** (the real test, next round): the chosen
  route produces `Φ(D_1), Φ(D_2)` on `X` with `[k]Φ(D_1) = Φ(D_2)` for the same
  `k` as in `J(C)`, verified by brute-force DL on `Jac(X)(F_p)`. *Falsify:* any
  `k`-mismatch on a verified instance (`FAIL_A` / `FAIL_B`).
- **Controls.** *A/A:* an `F_p`-isomorphic model of `C` → identical order and a
  trivial transport (noise floor). *Positive:* Smith pair-type kernel where the
  trigonal `Z` is explicit → full transport must work end to end. *Negative:* a
  twist kernel → `P_X = P_J(−T)`, no `F_p` quartic (§4).
- **Decision rule.** A route *advances* only if P1 holds **and** P2 passes on
  `≥ 1` verified toy instance with the positive control also passing and the A/A
  transport trivial; otherwise it is recorded `FAIL_A`/`FAIL_B` with the field
  and bidegree reached. No exponent/speed claim is made from toy sizes — the
  `4/3 → 1` statement is asymptotic (`q ≫ d`); toy runs establish **correctness
  and coverage**, not constants.

---

## 6. Honest limits

- The exponent-1 plane-quartic result and the (2,2,2) transfer are **not new**
  (Diem; Smith). The intended contribution is **constructivity on points** for
  the **affine** kernel and the resulting **coverage** lift (≈18.6 % → ≈75.8 %),
  verified — not a new exponent.
- Toy `p` only. No cryptographic-size statement; Diem's exponent needs `q ≫ d`.
- `χ_18` labels, kernel taxonomy and model construction are **reused** from the
  prior lab studies and inherit their `[pcc:unverified]` standing until an
  independent replay / pcc claim exists.
- Everything above is single-session; no independent validation yet.
