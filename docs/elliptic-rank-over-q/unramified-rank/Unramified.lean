import Mathlib.Algebra.Field.ZMod
import Mathlib.Data.Nat.Factors
import Mathlib.Data.Nat.Prime.Infinite
import Mathlib.Data.Finset.Max
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Group
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace EllipticRank.Unramified

abbrev F := ZMod 23

local instance : Fact (Nat.Prime 23) := ⟨by decide⟩

section Descent
variable {G A : Type*} [Group G] [AddCommGroup A] [Module F A]
  (ρ : G →* (A ≃ₗ[F] A)) (z : G)

def delta (g : G) := g * z * g⁻¹ * z⁻¹

theorem delta_mul (g h : G) :
    delta z (g*h) = g * delta z h * g⁻¹ * delta z g := by
  unfold delta
  group

/-- A character on the normal subgroup is represented by any function
on G satisfying these equations on the subgroup. -/
structure Character (N : Subgroup G) (φ : G → A) : Prop where
  add : ∀ x ∈ N, ∀ y ∈ N, φ (x*y) = φ x + φ y
  inv : ∀ x ∈ N, φ x⁻¹ = -φ x
  equiv : ∀ g : G, ∀ x ∈ N, φ (g*x*g⁻¹) = ρ g (φ x)

def Cocycle (c : G → A) : Prop := ∀ g h, c (g*h) = c g + ρ g (c h)

theorem twice (x : A) : (12 : F) • (x + x) = x := by
  rw [← two_smul F, smul_smul, show (12 : F)*2 = 1 by decide, one_smul]

theorem extend (N : Subgroup G) [N.Normal] (central : ∀ g, delta z g ∈ N)
    (neg : ∀ x, ρ z x = -x) (φ : G → A) (h : Character ρ N φ) :
    ∃ c, Cocycle ρ c ∧ ∀ n ∈ N, c n = φ n := by
  refine ⟨fun g => (12 : F) • φ (delta z g), ?_, ?_⟩
  · intro g t
    dsimp only
    rw [delta_mul, h.add _ (Subgroup.Normal.conj_mem (inferInstance : N.Normal)
      _ (central t) g) _ (central g), h.equiv _ _ (central t), smul_add,
      map_smul, add_comm]
  · intro n hn
    have he : delta z n = n * (z*n⁻¹*z⁻¹) := by unfold delta; group
    dsimp only
    rw [he, h.add _ hn _ (Subgroup.Normal.conj_mem (inferInstance : N.Normal)
      _ (N.inv_mem hn) z), h.equiv _ _ (N.inv_mem hn), h.inv n hn,
      neg, neg_neg, twice]

theorem centralKill (N : Subgroup G) (central : ∀ g, delta z g ∈ N)
    (triv : ∀ n ∈ N, ∀ x, ρ n x = x)
    (neg : ∀ x, ρ z x = -x) (c : G → A) (hc : Cocycle ρ c)
    (zero : ∀ n ∈ N, c n = 0) :
    ∃ a : A, ∀ g, c g = ρ g a - a := by
  refine ⟨-((12 : F) • c z), fun g => ?_⟩
  have e : g*z = delta z g * (z*g) := by unfold delta; group
  have h := congrArg c e
  rw [hc, hc, zero _ (central g), triv _ (central g), zero_add, hc, neg] at h
  have h' : c g + c g = c z - ρ g (c z) := by
    rw [eq_sub_iff_add_eq, add_assoc, h, add_left_comm, add_neg_cancel, add_zero]
  calc
    c g = (12 : F) • (c g + c g) := (twice _).symm
    _ = _ := by rw [h', smul_sub, map_neg, map_smul, sub_neg_eq_add, add_comm, sub_eq_add_neg]

end Descent


section Bounds
open Module

variable {U S C L B : Type*}
  [AddCommGroup U] [Module F U] [FiniteDimensional F U]
  [AddCommGroup S] [Module F S] [FiniteDimensional F S]
  [AddCommGroup C] [Module F C] [FiniteDimensional F C]
  [AddCommGroup L] [Module F L] [FiniteDimensional F L]
  [AddCommGroup B] [Module F B]

/-- U is relaxed at T and ordinary elsewhere, L is the local Kummer
image at 23. The duality input is the lower bound on dim U. -/
theorem rawLower (t : ℕ) (pt : t ≤ finrank F U) (j : U →ₗ[F] L)
    (res : j.ker →ₗ[F] C) (inj : Function.Injective res) :
    t ≤ finrank F C + finrank F L := by
  have h₁ := j.finrank_range_add_finrank_ker
  have h₂ := j.range.finrank_le
  have h₃ := res.finrank_le_finrank_of_injective inj
  omega

/-- S is the Selmer group. Its strict subspace at 23 injects into C
and is killed by the projected Frobenius tests. -/
theorem filteredUpper (j : S →ₗ[F] L) (res : j.ker →ₗ[F] C)
    (inj : Function.Injective res) (ev : C →ₗ[F] B)
    (vanish : ∀ x, ev (res x) = 0) :
    finrank F S + finrank F ev.range ≤ finrank F C + finrank F L := by
  let f : j.ker →ₗ[F] ev.ker := res.codRestrict ev.ker vanish
  have hf : Function.Injective f := fun x y h => inj (congrArg Subtype.val h)
  have h₁ := j.finrank_range_add_finrank_ker
  have h₂ := j.range.finrank_le
  have h₃ := f.finrank_le_finrank_of_injective hf
  have h₄ := ev.finrank_range_add_finrank_ker
  omega

omit [FiniteDimensional F L] in
theorem exactFilter (j : S →ₗ[F] L) (ev : C →ₗ[F] B)
    (matchStrict : j.ker ≃ₗ[F] ev.ker) :
    finrank F S + finrank F ev.range = finrank F C + finrank F j.range := by
  have := matchStrict.finrank_eq
  have := j.finrank_range_add_finrank_ker
  have := ev.finrank_range_add_finrank_ker
  omega

omit [FiniteDimensional F C] in
theorem oneDimensionalLoss (j : S →ₗ[F] L) (ev : C →ₗ[F] B)
    (matchStrict : j.ker ≃ₗ[F] ev.ker) (localDim : finrank F L = 1) :
    finrank F ev.ker ≤ finrank F S ∧ finrank F S ≤ finrank F ev.ker + 1 := by
  have := matchStrict.finrank_eq
  have := j.finrank_range_add_finrank_ker
  have := j.range.finrank_le
  omega

theorem unboundedRaw {I : Type*} (t c r : I → ℕ)
    (witness : ∀ m, ∃ i, m ≤ t i ∧ r i = 0)
    (lower : ∀ i, t i ≤ c i + 1) (b : ℕ) :
    ∃ i, r i = 0 ∧ b < c i := by
  obtain ⟨i,h,hz⟩ := witness (b+2)
  have := lower i
  exact ⟨i,hz,by omega⟩


theorem rankBound (r : ℕ) (hr : r ≤ finrank F S)
    (j : S →ₗ[F] L) (hl : finrank F L ≤ 2)
    (res : j.ker →ₗ[F] C) (inj : Function.Injective res) (ev : C →ₗ[F] B)
    (vanish : ∀ x, ev (res x) = 0) : r ≤ finrank F ev.ker + 2 := by
  have h := filteredUpper j res inj ev vanish
  have := ev.finrank_range_add_finrank_ker
  omega

omit [FiniteDimensional F L] in
theorem lostOrLarge (j : S →ₗ[F] L) (ev : C →ₗ[F] B)
    (matchStrict : j.ker ≃ₗ[F] ev.ker) (t b : ℕ)
    (hr : t ≤ finrank F C + 1) (ht : 2*b+1 < t) :
    b < finrank F ev.range ∨ b < finrank F S := by
  have := exactFilter j ev matchStrict
  omega


omit [FiniteDimensional F C] in
theorem parityRecovery (j : S →ₗ[F] L) (ev : C →ₗ[F] B)
    (matchStrict : j.ker ≃ₗ[F] ev.ker) (localDim : finrank F L = 1)
    (e : ℕ) (parity : finrank F S % 2 = e) :
    finrank F S = finrank F ev.ker + (finrank F ev.ker + e) % 2 := by
  have := oneDimensionalLoss j ev matchStrict localDim
  omega

omit [FiniteDimensional F C] in
theorem evenSha (j : S →ₗ[F] L) (ev : C →ₗ[F] B)
    (matchStrict : j.ker ≃ₗ[F] ev.ker) (localDim : finrank F L = 1)
    (sha rank : ℕ) (kummer : finrank F S = rank + sha)
    (hz : rank = 0) (parity : finrank F S % 2 = 0) :
    sha = 2 * ((finrank F ev.ker + 1) / 2) := by
  have := parityRecovery j ev matchStrict localDim 0 parity
  omega

end Bounds

/-- On a split Tate curve, record the two components in the order
(roots of unity, valuation). Frobenius on the quotient by roots of
unity acts trivially. -/
theorem projection (u v : F) (f : ℕ) (hf : (f : F) ≠ 0) :
    ((f : F) • (u,v)).2 = 0 ↔ v = 0 := by
  change (f : F) * v = 0 ↔ _
  exact mul_eq_zero.trans (or_iff_right hf)

theorem droppedDegree : ((23 : F) • ((0 : F),(1 : F))).2 = 0 ∧ (1 : F) ≠ 0 := by
  change (23 : F) * 1 = 0 ∧ (1 : F) ≠ 0
  decide

theorem modelFactors (m u : ℤ) :
    let b := 2 + m^23*u
    (-16)*(4*(-3)^3 + 27*b^2) = -432*m^23*u*(4+m^23*u) := by
  dsimp
  ring


theorem productResidue (l : List ℕ) (h : ∀ p ∈ l, p % 23 = 1) :
    l.prod % 23 = 1 := by
  induction l with
  | nil => rfl
  | cons p l ih =>
    have hp := h p (by simp)
    have hl := ih (fun q hq => h q (by simp [hq]))
    rw [List.prod_cons, Nat.mul_mod, hp, hl]

theorem primeSupply (n : ℕ) :
    ∃ p : ℕ, p.Prime ∧ n < p ∧ p ≠ 23 ∧ p % 23 ≠ 1 := by
  let N := 23 * n.factorial - 1
  have ht : N + 1 = 23 * n.factorial := by
    have := Nat.factorial_pos n
    unfold N
    omega
  have hn : N % 23 = 22 := by omega
  by_contra! h
  have he : ∀ p ∈ N.primeFactorsList, p % 23 = 1 := by
    intro p hp
    have hpr := Nat.prime_of_mem_primeFactorsList hp
    have hd := Nat.dvd_of_mem_primeFactorsList hp
    have hnd : ¬ p ∣ 23 * n.factorial := by
      rw [← ht, Nat.dvd_add_right hd]
      exact hpr.not_dvd_one
    have hgt : n < p := by
      by_contra! hle
      exact hnd (dvd_mul_of_dvd_right (Nat.dvd_factorial hpr.pos hle) _)
    exact h p hpr hgt (fun e => hnd (e.symm ▸ dvd_mul_right 23 n.factorial))
  have hc := productResidue _ he
  rw [Nat.prod_primeFactorsList (by omega)] at hc
  omega

theorem primeSet (m : ℕ) :
    ∃ T : Finset ℕ, T.card = m ∧
      ∀ p ∈ T, Nat.Prime p ∧ 5 < p ∧ p ≠ 23 ∧ p % 23 ≠ 1 := by
  induction m with
  | zero => exact ⟨∅,rfl,by simp⟩
  | succ m ih =>
    obtain ⟨T,hc,ht⟩ := ih
    obtain ⟨p,hp,hg,hn,hr⟩ := primeSupply (T.sup id + 5)
    have ho : p ∉ T := by
      intro h
      have : p ≤ T.sup id := Finset.le_sup (f := id) h
      omega
    refine ⟨insert p T, by simp [ho,hc], ?_⟩
    intro q hq
    rcases Finset.mem_insert.mp hq with rfl | h
    · exact ⟨hp,by omega,hn,hr⟩
    · exact ht q h

end EllipticRank.Unramified
