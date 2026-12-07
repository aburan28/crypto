# Proof map: two-point reduction (Prop 1) in Lean

Study: `research/g3_affine_isogeny_points_20261202/` (`THEORY.md`, Prop 1).
Module: `TwoPointReduction.lean`. Floor: Mathlib only. Toolchain
`leanprover/lean4:v4.34.1`; Mathlib `d13f23b723b8a846827a245b89c10fc7d3f11612`
(the pin already used on `main` by `research/primefield_ic_fraction_free_schur_20261130`;
`lake-manifest.json` copied from there, so every transitive package is pinned).
Receipt: `RECEIPT.md`. Standing `[pcc:unverified]`: no pcc claim binds this
proof yet.

## The six fields (lean-instance-gate)

1. **Structure above.** Mathlib `AddMonoidHom` (`A →+ B`) between
   `AddCommGroup`s, `AddSubgroup A`, `addOrderOf`, `Nat.Coprime`, `Nat.card`.
   Operations touched: application of `φ`, subtraction, `ℤ`- and `ℕ`-scalar
   multiples, subgroup membership and image, the order of an element, the
   cardinality of a subgroup.
2. **Theorem used as stated.** Mathlib has no declaration whose conclusion is
   "an additive hom with `m`-torsion kernel is injective on a subgroup whose
   elements have orders coprime to `m`". A Lean probe confirmed this:
   `exact?` found no lemma closing L0. The missing laws L0–L3 are stated
   generically over `AddMonoidHom`/`AddSubgroup` and assembled only from
   existing Mathlib laws (inheritance table). The genus-3 statements E1/E2
   are those laws at `m = 2`.
3. **The object as an instance.** `A = J(C)(F_p)` and `B = B(F_p)` are the
   rational-point groups (`AddCommGroup`); the restriction of the
   `F_p`-isogeny `Φ` to rational points is a value of `A →+ B`; `G = J(C)(F_p)`
   (prime odd order `r`) is an `AddSubgroup A`. These identifications are
   **hypotheses** of the endpoints; no Jacobian object is constructed.
4. **Assembly probe.** The sorry-first skeleton type-checked with the
   components as variables; the final file builds. At the chosen objects
   `m = 2` (kernel `K ⊆ J[2]`) and `Odd (Nat.card G)` (`#J(F_47) = 90523`,
   odd prime, from the P1 run `../data/verify_p47.json`) fit the hypotheses.
5. **Missing components only.** L0, L1, L2, L3 (generic laws; upstream
   candidates) and the instance lemma `coprime_two_annihilator`; endpoints E1,
   E2. No bound or group fact is re-derived for one curve.
6. **Inheritance table.** Below; every operation used is inherited from an
   existing Mathlib declaration.

## Statement table

| statement | kind | owner | structure | hypotheses |
|:--|:--|:--|:--|:--|
| L0 `eq_zero_of_coprime_nsmul` | law | upstream candidate (Mathlib/crypto-lean) | `AddCommGroup` | `Nat.Coprime m n`, `m • x = 0`, `n • x = 0` |
| L1 `injOn_of_coprime` | law | upstream candidate (crypto-lean) | `A →+ B`, `AddSubgroup A` | kernel `m`-torsion; each `x ∈ G` killed by some `n` coprime to `m` |
| L2 `dlog_transfer_iff` | law | upstream candidate (crypto-lean) | same | as L1, `d₁ d₂ ∈ G`, `k : ℤ` |
| L3 `card_map_of_coprime` | law | upstream candidate (crypto-lean) | same | as L1 |
| `coprime_two_annihilator` | instance obligation | study | `AddSubgroup A` | `Odd (Nat.card G)` |
| E1 `dlog_transfer_iff_two_odd` | endpoint (`m = 2`) | study | as L2 | kernel 2-torsion, `Odd (Nat.card G)` |
| E2 `card_map_two_odd` | endpoint (`m = 2`) | study | as L3 | kernel 2-torsion, `Odd (Nat.card G)` |

## Proof chain (one line per step, as built)

- **L0.** `addOrderOf x ∣ m`, `addOrderOf x ∣ n` (`addOrderOf_dvd_of_nsmul_eq_zero`);
  coprime ⇒ `addOrderOf x = 1` (`Nat.eq_one_of_dvd_coprimes`); ⇒ `x = 0`
  (`AddMonoid.addOrderOf_eq_one_iff`).
- **L1.** `x - y ∈ G` (`AddSubgroup.sub_mem`), so some `n` coprime to `m` kills
  it; `φ (x - y) = 0` (`map_sub`, `sub_self`) ⇒ `m • (x - y) = 0`; L0 ⇒
  `x - y = 0` ⇒ `x = y` (`sub_eq_zero`).
- **L2.** (→) `map_zsmul`. (←) `φ d₂ = k • φ d₁ = φ (k • d₁)` (`map_zsmul`),
  `k • d₁ ∈ G` (`AddSubgroup.zsmul_mem`), then L1.
- **L3.** `↑(G.map φ) = φ '' ↑G` (`AddSubgroup.coe_map`), then
  `Nat.card_image_of_injOn` with L1.
- **coprime_two_annihilator.** `Nat.card G • ⟨x, hx⟩ = 0` (`card_nsmul_eq_zero'`),
  coerced (`AddSubgroup.coe_nsmul`); `Nat.Coprime 2 (Nat.card G)` from
  `Nat.coprime_two_left`.
- **E1, E2.** L2, L3 at `m = 2` with `coprime_two_annihilator`.

No `set_option maxHeartbeats`, no `native_decide`, no composite opened.

## Inheritance table

| operation used | inherited by |
|:--|:--|
| `φ (x - y) = φ x - φ y` | `map_sub` |
| `φ (k • x) = k • φ x` | `map_zsmul` |
| closure of `G` under `-` and `ℤ`-multiples | `AddSubgroup.sub_mem`, `AddSubgroup.zsmul_mem` |
| image of a subgroup as a set | `AddSubgroup.coe_map` |
| cardinality of an injective image | `Nat.card_image_of_injOn` |
| `ℕ`-multiple in a subgroup, coerced | `AddSubgroup.coe_nsmul` |
| order divides an annihilator | `addOrderOf_dvd_of_nsmul_eq_zero` |
| common divisor of coprimes is 1 | `Nat.eq_one_of_dvd_coprimes` |
| order one iff zero | `AddMonoid.addOrderOf_eq_one_iff` |
| group order annihilates | `card_nsmul_eq_zero'` |
| odd iff coprime to 2 | `Nat.coprime_two_left` |

## Fidelity table (formal vs claim)

| Claim as written (THEORY.md Prop 1) | Lean theorem | Weaker or different in Lean | Receipt |
|:--|:--|:--|:--|
| (1) `K ∩ G = {0}` and `Φ|_G` is an isomorphism onto a subgroup of order `r` | `injOn_of_coprime`, `card_map_of_coprime`, `card_map_two_odd` | **Hypotheses, not proved:** that `Φ` is an `F_p`-isogeny, that it maps `J(F_p)` into `B(F_p)` (built into the type `A →+ B`), and that `ker Φ = K ⊆ J[2]` (the kernel hypothesis). "Prime order `r`" is generalized to `Odd (Nat.card G)`, which is a weaker hypothesis and so a stronger theorem. | `RECEIPT.md` |
| (2) `D₂ = [k]D₁ ⇔ Φ(D₂) = [k]Φ(D₁)` | `dlog_transfer_iff_two_odd`, `dlog_transfer_iff` | Same hypotheses as row 1; `k : ℤ` as stated; otherwise none | `RECEIPT.md` |
| (3) `Φ` need only be evaluated on the two classes `D₁, D₂` | `dlog_transfer_iff` (its right side mentions `φ` only at `d₁, d₂`) | Only the logical form is formalized; there is no cost or complexity statement | `RECEIPT.md` |
| Consequence: Diem's line sieve solves the image DL in `Õ(p^1)` | none | Not formalized (literature result, heuristic) | n/a |

## Upstream candidates (crypto-lean)

L0–L3 are stated for any `m` and hold for any isogeny transfer whose kernel is
`m`-torsion acting on a subgroup of order coprime to `m`. That covers Smith's
pair-type `(2,2,2)`, the affine-type `(2,2,2)` and `(ℓ,ℓ,ℓ)` kernels. They
belong in crypto-lean next to its isogeny material, stated over the same
Mathlib structures; this study would then import them and keep only
`coprime_two_annihilator` and E1, E2.
