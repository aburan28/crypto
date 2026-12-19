import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.Algebra.Field.ZMod

namespace EllipticRank.Signs

abbrev F := ZMod 2
open Module

variable {A I J : Type} [AddCommGroup A] [Module F A]
variable [Fintype I] [Fintype J]
variable (t z : A →ₗ[F] (I → F)) (u v : A →ₗ[F] (J → F))
variable (d e : I → F) (g : J → F)

variable [DecidableEq I]

def sol : Submodule F A where
  carrier := {x | (∀ i, z x i = d i * t x i) ∧ (∀ j, v x j = g j * u x j)}
  zero_mem' := by simp
  add_mem' := by
    rintro x y ⟨h,k⟩ ⟨r,s⟩
    exact ⟨fun i => by simp [h i, r i, mul_add], fun j => by simp [k j, s j, mul_add]⟩
  smul_mem' := by
    rintro a x ⟨h,k⟩
    exact ⟨fun i => by simp [h i, mul_left_comm], fun j => by simp [k j, mul_left_comm]⟩

variable [FiniteDimensional F A]

omit [FiniteDimensional F A] in
theorem upper
    (symm : ∀ x y, (∑ i, t x i * z y i) + (∑ j, u x j * v y j) =
      (∑ i, z x i * t y i) + (∑ j, v x j * u y j))
    (test : ∀ i, ∃ x, (∀ k, t x k = if k = i then 1 else 0) ∧
      (∀ k, z x k = e k * t x k) ∧ u x = 0)
    (detect : ∀ x, t x = 0 → z x = 0 → u x = 0 → v x = 0 → x = 0) :
    finrank F (sol t z u v d g) ≤ Fintype.card {i // d i = e i} + Fintype.card J := by
  classical
  let W := sol t z u v d g
  let f : W →ₗ[F] (({i // d i = e i} → F) × (J → F)) :=
    { toFun := fun x => (fun i => t x.val i.val, u x.val)
      map_add' := by intro x y; ext <;> simp
      map_smul' := by intro a x; ext <;> simp }
  have inj : Function.Injective f := by
    apply (injective_iff_map_eq_zero f).mpr
    intro y hy
    have hu : u y.val = 0 := congrArg Prod.snd hy
    have hv : v y.val = 0 := funext fun j => by simp [y.property.2 j, hu]
    have ht : t y.val = 0 := by
      funext i
      by_cases h : d i = e i
      · exact congrFun (congrArg Prod.fst hy) ⟨i,h⟩
      obtain ⟨x,hx,hz,zero⟩ := test i
      have q := symm x y.val
      simp [hz, hx, zero, hu, hv] at q
      rw [y.property.1 i] at q
      exact (mul_eq_zero.mp (show (d i-e i)*t y.val i = 0 by
        rw [sub_mul, q, sub_self])).resolve_left (sub_ne_zero.mpr h)
    exact Subtype.ext (detect _ ht (funext fun i => by simp [y.property.1 i, ht]) hu hv)
  simpa [finrank_prod, finrank_pi] using LinearMap.finrank_le_finrank_of_injective inj

omit [DecidableEq I] in
theorem lower
    (w : ({i // d i = e i} → F) →ₗ[F] A)
    (coords : ∀ x (i : {i // d i = e i}), t (w x) i.val = x i)
    (good : ∀ x i, z (w x) i = d i * t (w x) i)
    (unram : ∀ x, u (w x) = 0) :
    Fintype.card {i // d i = e i} ≤ finrank F (sol t z u v d g) + Fintype.card J := by
  let r := v.comp w
  have sub : (LinearMap.ker r).map w ≤ sol t z u v d g := by
    rintro _ ⟨x, hx, rfl⟩
    change v (w x) = 0 at hx
    exact ⟨good x, fun j => by simp [hx, unram]⟩
  have inj : Function.Injective w := by
    intro x y h
    funext i
    rw [← coords x i, ← coords y i, h]
  have a := Submodule.finrank_mono sub
  rw [← (Submodule.equivMapOfInjective w inj r.ker).finrank_eq] at a
  have b := r.range.finrank_le
  rw [finrank_pi] at b
  have q := r.finrank_range_add_finrank_ker
  rw [finrank_pi, add_comm] at q
  exact q.symm.trans_le (Nat.add_le_add a b)

theorem gap (k r n : ℕ) (bound : r ≤ 4) (input : k+4 ≤ n+r) : k ≤ n := by omega

end EllipticRank.Signs
