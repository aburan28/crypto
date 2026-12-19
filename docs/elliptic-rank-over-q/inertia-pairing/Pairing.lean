import Mathlib.Algebra.Field.ZMod
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Finset.Basic
import Mathlib.Tactic.Ring

namespace EllipticRank.Pairing

abbrev F := ZMod 2

theorem twice (x : F) : x+x = 0 := by
  rw [← two_mul, show (2:F) = 0 by decide, zero_mul]

section Cochains
variable {G : Type} [Group G] {V : Type} [AddCommGroup V]
variable (a b : G → V) (γ : G → F) (B : V → V → F)

theorem commutator (ha : ∀ g h, a (g*h) = a g + a h)
    (zero : ∀ v, B 0 v = 0)
    (cup : ∀ g h, γ (g*h) = γ g + γ h + B (a g) (b h)) (g h : G) :
    let c := g*h*(h*g)⁻¹
    a c = 0 ∧ γ c = B (a g) (b h) + B (a h) (b g) := by
  intro c
  have prod : c * (h*g) = g*h := by unfold c; rw [mul_assoc, inv_mul_cancel, mul_one]
  have eq := congrArg a prod
  rw [ha c, ha h g, ha g h, add_comm (a h)] at eq
  have ker : a c = 0 := add_right_cancel (eq.trans (zero_add _).symm)
  refine ⟨ker, ?_⟩
  have t := congrArg γ prod
  rw [cup c, ker, zero, add_zero, cup h g, cup g h] at t
  apply add_right_cancel (b := γ h + γ g + B (a h) (b g))
  rw [t]
  calc
    _ = γ g + γ h + B (a g) (b h) + (B (a h) (b g) + B (a h) (b g)) := by rw [twice, add_zero]
    _ = _ := by ring

end Cochains

theorem oneEntry {I : Type} [LinearOrder I] (i j k l : I) (ij : i < j) (kl : k < l) :
    (if k = i ∧ l = j then (1:F) else 0) + (if k = j ∧ l = i then 1 else 0)
      = if k = i ∧ l = j then 1 else 0 := by
  have h : ¬ (k = j ∧ l = i) := by
    rintro ⟨rfl, rfl⟩
    exact (not_lt_of_ge kl.le) ij
  simp [h]

section Fibers
variable {I X : Type} [DecidableEq I] (label : X → I → F)
    (step : I → X ≃ X)
    (toggle : ∀ i x j, label (step i x) j = label x j + if j = i then 1 else 0)

include toggle in
theorem translate (s : Finset I) :
    ∃ e : X ≃ X, ∀ x j, label (e x) j = label x j + if j ∈ s then 1 else 0 := by
  induction s using Finset.induction_on with
  | empty => exact ⟨Equiv.refl _, by simp⟩
  | @insert i s hi ih =>
    obtain ⟨e,he⟩ := ih
    refine ⟨e.trans (step i), fun x j => ?_⟩
    rw [Equiv.trans_apply, toggle, he]
    by_cases h : j = i
    · simp [h, hi]
    · simp [h]

include toggle in
theorem equalFibers [Fintype I] (u v : I → F) :
    Nonempty ({x // label x = u} ≃ {x // label x = v}) := by
  classical
  obtain ⟨e,he⟩ := translate label step toggle (Finset.univ.filter fun i => u i ≠ v i)
  have bit : ∀ a b : ZMod 2, a + (if a ≠ b then 1 else 0) = b := by decide
  have iff (x : X) : label x = u ↔ label (e x) = v := by
    constructor
    · intro h
      funext j
      simpa [he, h] using bit (u j) (v j)
    · intro h
      funext j
      have t := congrFun h j
      rw [he] at t
      apply add_right_cancel (b := if u j ≠ v j then (1:F) else 0)
      rw [bit]
      simpa using t
  exact ⟨e.subtypeEquiv iff⟩

end Fibers

end EllipticRank.Pairing
