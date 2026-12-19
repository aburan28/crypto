import Mathlib.Algebra.Field.ZMod
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FinCases

namespace EllipticRank.Sextic
abbrev F := ZMod 2

variable {S D W C : Type} [AddCommGroup S] [AddCommGroup D]
    [AddCommGroup W] [AddCommGroup C] [Module F S] [Module F D]
    [Module F W] [Module F C] [Module.Finite F S] [Module.Finite F D]
    [Module.Finite F C]

theorem oneLine (r b t : ℕ) (hS : r+b ≤ Module.finrank F S)
    (hD : Module.finrank F D = 1+t) (loc : S →ₗ[F] D) (ram : D →ₗ[F] W)
    (absorbed : ∃ x, x ≠ 0 ∧ ram x = 0)
    (res : LinearMap.ker (ram.comp loc) →ₗ[F] C) (inj : Function.Injective res) :
    r+b ≤ Module.finrank F C + t := by
  obtain ⟨x,hx,hr⟩ := absorbed
  have hk : 0 < Module.finrank F (LinearMap.ker ram) := by
    let _ : Nontrivial (LinearMap.ker ram) :=
      ⟨⟨⟨x,hr⟩,0,fun h => hx (congrArg Subtype.val h)⟩⟩
    exact Module.finrank_pos
  have a := ram.finrank_range_add_finrank_ker
  have d := (ram.comp loc).finrank_range_add_finrank_ker
  have j := res.finrank_le_finrank_of_injective inj
  have le : LinearMap.range (ram.comp loc) ≤ LinearMap.range ram := by
    rintro _ ⟨y,rfl⟩
    exact ⟨loc y,rfl⟩
  have h := Submodule.finrank_mono le
  omega

omit [Module.Finite F S] in
theorem allLines (r b : ℕ) (hS : r+b ≤ Module.finrank F S)
    (res : S →ₗ[F] C) (inj : Function.Injective res) :
    r+b ≤ Module.finrank F C :=
  hS.trans (res.finrank_le_finrank_of_injective inj)

theorem middle (a b c : ℚ) (h : a < b) (j : b < c) :
    (b-a)*(b-c) < 0 := mul_neg_of_pos_of_neg (sub_pos.mpr h) (sub_neg.mpr j)

theorem points : (3:ℤ)^2 = 0^3+0+9 ∧ (23:ℤ)^2 = 8^3+8+9 := by decide

theorem cubic : ∀ x : F, x^3+x+1 ≠ 0 := by decide

theorem seventh {K : Type} [CommRing K] (x : K) (h : x^3+x+9=0) :
    (-x)^7 = -18*x^2-80*x+9 := by
  linear_combination (-x^4+x^2+9*x-1)*h

theorem sextic {K : Type} [CommRing K] (x u : K) (h : x^3+x+9=0)
    (e : u^2=7*x) : u^6+49*u^2+3087=0 := by
  rw [show u^6 = (u^2)^3 by ring,e]
  linear_combination 343*h

theorem signs : (4:ZMod 11)^3+4+9=0 ∧ (6:ZMod 11)^3+6+9=0 ∧
    (∀ x : ZMod 11, x*x ≠ -4) ∧ (2:ZMod 11)^2=8-4 ∧
    (4:ZMod 11)^2 = -6 ∧ (∀ x : ZMod 11, x*x ≠ 8-6) := by decide

theorem fourth {K : Type} [CommRing K] (a : K) : (1+2*a)^2 = 1+4*(a+a^2) := by ring
end EllipticRank.Sextic
