/-
Two-point reduction for isogeny transfers of the discrete logarithm
(Prop 1 of research/g3_affine_isogeny_points_20261202/THEORY.md).

Floor: Mathlib only (AddMonoidHom, AddSubgroup, addOrderOf, Nat.Coprime).
The geometric inputs of Prop 1 (that the isogeny is defined over F_p, maps
J(F_p) into B(F_p), and has kernel K ⊆ J[2]) are hypotheses here; they are
not formalized. See PROOF_MAP.md for the gate fields and the fidelity table.
-/
import Mathlib

namespace TwoPointReduction

variable {A B : Type*} [AddCommGroup A] [AddCommGroup B]

/-- L0. An element killed by `m` and by some `n` coprime to `m` is zero.
Assembled from `addOrderOf_dvd_of_nsmul_eq_zero`, `Nat.eq_one_of_dvd_coprimes`
and `AddMonoid.addOrderOf_eq_one_iff`. -/
theorem eq_zero_of_coprime_nsmul {x : A} {m n : ℕ} (hmn : Nat.Coprime m n)
    (hm : m • x = 0) (hn : n • x = 0) : x = 0 :=
  AddMonoid.addOrderOf_eq_one_iff.mp
    (Nat.eq_one_of_dvd_coprimes hmn (addOrderOf_dvd_of_nsmul_eq_zero hm)
      (addOrderOf_dvd_of_nsmul_eq_zero hn))

/-- L1. An additive hom whose kernel is `m`-torsion is injective on any
subgroup in which every element is killed by some natural number coprime
to `m`. -/
theorem injOn_of_coprime (φ : A →+ B) (m : ℕ) (hK : ∀ x, φ x = 0 → m • x = 0)
    (G : AddSubgroup A) (hG : ∀ x ∈ G, ∃ n : ℕ, Nat.Coprime m n ∧ n • x = 0) :
    Set.InjOn φ G := by
  intro x hx y hy hxy
  obtain ⟨n, hmn, hn⟩ := hG (x - y) (G.sub_mem hx hy)
  have hker : φ (x - y) = 0 := by rw [map_sub, hxy, sub_self]
  exact sub_eq_zero.mp (eq_zero_of_coprime_nsmul hmn (hK _ hker) hn)

/-- L2. Discrete-log transfer: for `d₁ d₂ ∈ G` and any integer `k`,
`d₂ = k • d₁ ↔ φ d₂ = k • φ d₁`. The logarithm is read off from the images of
the two classes `d₁, d₂` alone. -/
theorem dlog_transfer_iff (φ : A →+ B) (m : ℕ) (hK : ∀ x, φ x = 0 → m • x = 0)
    (G : AddSubgroup A) (hG : ∀ x ∈ G, ∃ n : ℕ, Nat.Coprime m n ∧ n • x = 0)
    {d₁ d₂ : A} (h₁ : d₁ ∈ G) (h₂ : d₂ ∈ G) (k : ℤ) :
    d₂ = k • d₁ ↔ φ d₂ = k • φ d₁ := by
  constructor
  · rintro rfl
    exact map_zsmul φ k d₁
  · intro h
    exact injOn_of_coprime φ m hK G hG h₂ (G.zsmul_mem h₁ k)
      (h.trans (map_zsmul φ k d₁).symm)

/-- L3. Under the same hypotheses the image subgroup has the same cardinality:
`#φ(G) = #G` (Prop 1, part 1). -/
theorem card_map_of_coprime (φ : A →+ B) (m : ℕ) (hK : ∀ x, φ x = 0 → m • x = 0)
    (G : AddSubgroup A) (hG : ∀ x ∈ G, ∃ n : ℕ, Nat.Coprime m n ∧ n • x = 0) :
    Nat.card (G.map φ) = Nat.card G := by
  have hinj := injOn_of_coprime φ m hK G hG
  calc Nat.card (G.map φ) = Nat.card (φ '' (G : Set A)) := by
        rw [← AddSubgroup.coe_map]; rfl
    _ = Nat.card G := Nat.card_image_of_injOn hinj

/-- The odd-order hypothesis of the genus-3 instance gives the coprime
annihilators: every element of `G` is killed by `Nat.card G`, which is coprime
to `2`. -/
theorem coprime_two_annihilator (G : AddSubgroup A) (hodd : Odd (Nat.card G)) :
    ∀ x ∈ G, ∃ n : ℕ, Nat.Coprime 2 n ∧ n • x = 0 := by
  intro x hx
  refine ⟨Nat.card G, Nat.coprime_two_left.mpr hodd, ?_⟩
  have h : Nat.card G • (⟨x, hx⟩ : G) = 0 := card_nsmul_eq_zero'
  have h' := congrArg Subtype.val h
  rw [AddSubgroup.coe_nsmul] at h'
  exact h'

/-- E1 (genus-3 instance, `m = 2`). A `(2,…,2)`-isogeny (kernel inside the
2-torsion) restricted to a subgroup of odd order transfers the discrete
logarithm: `d₂ = k • d₁ ↔ φ d₂ = k • φ d₁`. -/
theorem dlog_transfer_iff_two_odd (φ : A →+ B) (hK : ∀ x, φ x = 0 → (2 : ℕ) • x = 0)
    (G : AddSubgroup A) (hodd : Odd (Nat.card G))
    {d₁ d₂ : A} (h₁ : d₁ ∈ G) (h₂ : d₂ ∈ G) (k : ℤ) :
    d₂ = k • d₁ ↔ φ d₂ = k • φ d₁ :=
  dlog_transfer_iff φ 2 hK G (coprime_two_annihilator G hodd) h₁ h₂ k

/-- E2 (genus-3 instance, `m = 2`). The image of an odd-order subgroup under a
`(2,…,2)`-isogeny has the same order. -/
theorem card_map_two_odd (φ : A →+ B) (hK : ∀ x, φ x = 0 → (2 : ℕ) • x = 0)
    (G : AddSubgroup A) (hodd : Odd (Nat.card G)) :
    Nat.card (G.map φ) = Nat.card G :=
  card_map_of_coprime φ 2 hK G (coprime_two_annihilator G hodd)

end TwoPointReduction
