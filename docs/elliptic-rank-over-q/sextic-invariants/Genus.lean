import Mathlib.Algebra.Field.ZMod
import Mathlib.LinearAlgebra.Dual.Lemmas
import Mathlib.Tactic.FinCases

namespace EllipticRank.Genus
abbrev F := ZMod 2
variable {G : Type*} [Group G] (χ : G → F) (s : G)

def rep (x : G) := if χ x = 0 then x else x*s

theorem bit (u : F) : u = 0 ∨ u = 1 := by revert u; decide

theorem inside (mul : ∀ x y, χ (x*y) = χ x + χ y) (hs : χ s = 1) (x : G) :
    χ (rep χ s x) = 0 := by
  rcases bit (χ x) with h | h
  · simp [rep,h]
  · simp [rep,h,mul,hs,show (1:F)+1=0 by decide]

theorem extend (mul : ∀ x y, χ (x*y) = χ x + χ y) (hs : χ s = 1)
    (sq : s*s=1) (v : G → F)
    (add : ∀ x y, χ x = 0 → χ y = 0 → v (x*y) = v x + v y)
    (inv : ∀ x, χ x = 0 → v (s*x*s) = v x) (x y : G) :
    v (rep χ s (x*y)) = v (rep χ s x) + v (rep χ s y) := by
  have z : (1:F)+1=0 := by decide
  have a := inside χ s mul hs x
  have b := inside χ s mul hs y
  rcases bit (χ x) with h | h
  · rw [← add _ _ a b]
    rcases bit (χ y) with k | k <;> simp [rep,mul,h,k,mul_assoc]
  · have c : χ (s * rep χ s y * s) = 0 := by rw [mul,mul,hs,b,add_zero,z]
    rw [← inv _ b,← add _ _ a c]
    have e (t : G) : s*(s*t) = t := by rw [← mul_assoc,sq,one_mul]
    rcases bit (χ y) with k | k <;> simp [rep,mul,h,k,z,mul_assoc,sq,e]

theorem unique (mul : ∀ x y, χ (x*y) = χ x + χ y) (hs : χ s = 1)
    (v w : G → F) (add : ∀ x y, w (x*y) = w x + w y)
    (zero : w s = 0) (agrees : ∀ x, χ x = 0 → w x = v x) (x : G) :
    w x = v (rep χ s x) := by
  rw [← agrees _ (inside χ s mul hs x)]
  unfold rep
  split <;> simp [add,zero]

open Module LinearMap
variable {A B C : Type} [AddCommGroup A] [AddCommGroup B] [AddCommGroup C]
  [Module F A] [Module F B] [Module F C]
  [FiniteDimensional F A] [FiniteDimensional F B] [FiniteDimensional F C]

omit [FiniteDimensional F B] in
theorem remove (h : ℕ) (val : A →ₗ[F] B) (insert : B →ₗ[F] A)
    (right : ∀ x, val (insert x) = x) (size : finrank F B = h)
    (old : finrank F (ker val) = 2) : finrank F A = 2 + h := by
  have eq := val.finrank_range_add_finrank_ker
  rw [range_eq_top.mpr (fun x => ⟨insert x,right x⟩),finrank_top,size,old] at eq
  omega

omit [FiniteDimensional F B] in
theorem excess (N : A →ₗ[F] B) (j : B →ₗ[F] A)
    (onto : Function.Surjective N) :
    finrank F A = finrank F (ker (j.comp N).dualMap) + finrank F (range j) := by
  have eq := (j.comp N).dualMap.finrank_range_add_finrank_ker
  rw [finrank_range_dualMap_eq_finrank_range,range_comp,range_eq_top.mpr onto,
    Submodule.map_top,Subspace.dual_finrank_eq] at eq
  omega

omit [FiniteDimensional F A] in
open scoped Classical in
theorem dichotomy (j : B →ₗ[F] A) (size : finrank F B = 1) :
    finrank F (range j) = if j = 0 then 0 else 1 := by
  split
  · subst j
    simp
  · rename_i h
    have nz : range j ≠ ⊥ := fun e => h (range_eq_bot.mp e)
    let _ : Nontrivial (range j) := Submodule.nontrivial_iff_ne_bot.mpr nz
    have pos : 0 < finrank F (range j) := Module.finrank_pos
    have le := j.finrank_range_le
    omega
end EllipticRank.Genus
