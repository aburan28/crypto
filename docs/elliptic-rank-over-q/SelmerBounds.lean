import Mathlib.NumberTheory.PrimesCongruentOne
import Mathlib.NumberTheory.LegendreSymbol.JacobiSymbol
import Mathlib.LinearAlgebra.Matrix.Rank

namespace EllipticRank

open scoped NumberTheorySymbols BigOperators
open Matrix

abbrev F₂ := ZMod 2

/-- The linear-algebra step in the descent inequality. The source models
the Mordell–Weil group modulo two and rational 2-torsion. -/
theorem rank_le_pureSelmer
    {M S : Type*} [AddCommGroup M] [Module F₂ M]
    [AddCommGroup S] [Module F₂ S] [Module.Finite F₂ S]
    (ι : M →ₗ[F₂] S) (hi : Function.Injective ι)
    (r : ℕ) (hr : Module.finrank F₂ M = r) :
    r ≤ Module.finrank F₂ S :=
  hr ▸ ι.finrank_le_finrank_of_injective hi

/-- The exact-sequence refinement isolates the dimension unavailable to the
Mordell–Weil image. For the Kummer sequence the target is Sha[2]. -/
theorem rank_add_cokernel_eq
    {M S Q : Type*} [AddCommGroup M] [Module F₂ M]
    [AddCommGroup S] [Module F₂ S] [Module.Finite F₂ S]
    [AddCommGroup Q] [Module F₂ Q]
    (ι : M →ₗ[F₂] S) (π : S →ₗ[F₂] Q)
    (hi : Function.Injective ι) (hp : Function.Surjective π)
    (hexact : LinearMap.range ι = LinearMap.ker π) :
    Module.finrank F₂ M + Module.finrank F₂ Q = Module.finrank F₂ S := by
  rw [(LinearEquiv.ofInjective ι hi).finrank_eq,
    hexact, ← LinearMap.finrank_range_add_finrank_ker π,
    LinearMap.range_eq_top.mpr hp, finrank_top, add_comm]

structure PrimeFamily (l : List ℕ) : Prop where
  primes : ∀ p ∈ l, p.Prime ∧ p % 8 = 1
  distinct : l.Nodup
  residues : ∀ p ∈ l, ∀ q ∈ l, p ≠ q → J(q | p) = 1

theorem eight_one_odd {p : ℕ} (h : p % 8 = 1) : Odd p :=
  Nat.odd_iff.mpr (by omega)

theorem append_prime (l : List ℕ) (hl : PrimeFamily l) :
    ∃ p, PrimeFamily (p :: l) := by
  have hn : l.prod ≠ 0 := by
    simp only [ne_eq, List.prod_eq_zero_iff]
    exact fun h => (hl.primes 0 h).1.ne_zero rfl
  obtain ⟨p, hp, hgt, hmod⟩ :=
    Nat.exists_prime_gt_modEq_one (l.sum + 1) (k := 8 * l.prod) (by omega)
  have hrem : p % (8 * l.prod) = 1 := by
    change p % (8 * l.prod) = 1 % (8 * l.prod) at hmod
    rw [hmod, Nat.mod_eq_of_lt (by omega : 1 < 8 * l.prod)]
  have reduce_mod (m : ℕ) (hd : m ∣ 8 * l.prod) (hm : 1 < m) : p % m = 1 := by
    rw [← Nat.mod_mod_of_dvd p hd, hrem, Nat.mod_eq_of_lt hm]
  have hp8 := reduce_mod 8 (dvd_mul_right 8 l.prod) (by decide)
  have hpout : p ∉ l := by
    intro hm
    have hle : p ≤ l.sum := List.le_sum_of_mem hm
    omega
  have old_new (q : ℕ) (hq : q ∈ l) : J(p | q) = 1 := by
    have hq1 := (hl.primes q hq).1.one_lt
    have hqp := reduce_mod q ((List.dvd_prod hq).trans (dvd_mul_left l.prod 8)) hq1
    have heq : (p : ℤ) % q = (1 : ℤ) % q := by
      exact_mod_cast hqp.trans (Nat.mod_eq_of_lt hq1).symm
    rw [jacobiSym.mod_left' heq, jacobiSym.one_left]
  refine ⟨p, ⟨?_, List.nodup_cons.mpr ⟨hpout, hl.distinct⟩, ?_⟩⟩
  · intro q hq
    rcases List.mem_cons.mp hq with rfl | hq
    · exact ⟨hp, hp8⟩
    · exact hl.primes q hq
  · intro q hq r hr hne
    rcases List.mem_cons.mp hq with e | hq
    · subst q
      rcases List.mem_cons.mp hr with e | hr
      · subst r
        exact (hne rfl).elim
      · rw [← jacobiSym.quadratic_reciprocity_one_mod_four (a := p) (by omega)
          (eight_one_odd (hl.primes r hr).2)]
        exact old_new r hr
    · rcases List.mem_cons.mp hr with e | hr
      · subst r
        exact old_new q hq
      · exact hl.residues q hq r hr hne

theorem primeFamily_exists (k : ℕ) : ∃ l : List ℕ, l.length = k ∧ PrimeFamily l := by
  induction k with
  | zero => exact ⟨[], rfl, ⟨by simp, by simp, by simp⟩⟩
  | succ k ih =>
    obtain ⟨l, hlen, hl⟩ := ih
    obtain ⟨p, hp⟩ := append_prime l hl
    exact ⟨p :: l, by simp [hlen], hp⟩

def bit (a : ℤ) (p : ℕ) : F₂ := if J(a | p) = 1 then 0 else 1

noncomputable def offDiagonal (l : List ℕ) (i j : Fin l.length) : F₂ :=
  if i = j then 0 else bit (l.get j) (l.get i)

noncomputable def base (l : List ℕ) : Matrix (Fin l.length) (Fin l.length) F₂ :=
  fun i j => if i = j then ∑ t, offDiagonal l i t else offDiagonal l i j

noncomputable def diag (l : List ℕ) (a : ℤ) : Matrix (Fin l.length) (Fin l.length) F₂ :=
  Matrix.diagonal (fun i => bit a (l.get i))

noncomputable def monsky (l : List ℕ) :
    Matrix (Fin l.length ⊕ Fin l.length) (Fin l.length ⊕ Fin l.length) F₂ :=
  fromBlocks (base l + diag l (-2)) (diag l 2) (diag l 2) (base l + diag l 2)

theorem monsky_eq_zero {l : List ℕ} (h : PrimeFamily l) : monsky l = 0 := by
  have off (i j) : offDiagonal l i j = 0 := by
    by_cases he : i = j
    · simp [offDiagonal, he]
    · have hn : l.get i ≠ l.get j := by
        intro hh
        apply he
        exact h.distinct.get_inj_iff.mp hh
      rw [offDiagonal, ite_eq_right he, bit,
        ite_eq_left (h.residues _ (List.get_mem ..) _ (List.get_mem ..) hn)]
  have hb : base l = 0 := by
    ext i j
    simp [base, off]
  have supplements (i : Fin l.length) :
      J(2 | l.get i) = 1 ∧ J(-2 | l.get i) = 1 := by
    have h8 := (h.primes _ (List.get_mem l i)).2
    have ho := eight_one_odd h8
    rw [jacobiSym.at_two ho, jacobiSym.at_neg_two ho, ZMod.χ₈_nat_eq_if_mod_eight,
      ZMod.χ₈'_nat_eq_if_mod_eight, h8, Nat.odd_iff.mp ho]
    decide
  have hd (a : ℤ) (ha : ∀ i : Fin l.length, J(a | l.get i) = 1) : diag l a = 0 := by
    ext i j
    by_cases he : i = j
    · subst j
      rw [diag, diagonal_apply_eq, Matrix.zero_apply, bit, ite_eq_left (ha i)]
    · rw [diag, diagonal_apply_ne _ he, Matrix.zero_apply]
  have hpos := hd 2 (fun i => (supplements i).1)
  have hneg := hd (-2) (fun i => (supplements i).2)
  simp [monsky, hb, hpos, hneg]

theorem maximal_nullity {l : List ℕ} (h : PrimeFamily l) :
    Module.finrank F₂ (LinearMap.ker (monsky l).mulVecLin) = 2 * l.length := by
  rw [monsky_eq_zero h, Matrix.mulVecLin_zero, LinearMap.ker_zero, finrank_top]
  simp [two_mul]

/-- The Monsky identification supplies a linear equivalence to the kernel.
This statement keeps that published geometric input explicit. -/
theorem transfer_pure_dimension {l : List ℕ} (h : PrimeFamily l)
    {S : Type*} [AddCommGroup S] [Module F₂ S]
    (monskyIdentification : S ≃ₗ[F₂] LinearMap.ker (monsky l).mulVecLin) :
    Module.finrank F₂ S = 2 * l.length :=
  monskyIdentification.finrank_eq.trans (maximal_nullity h)


theorem primeFamily_prod {l : List ℕ} (h : PrimeFamily l) :
    0 < l.prod ∧ Odd l.prod ∧ Squarefree l.prod := by
  have ho : Odd l.prod := by
    have hodd : ∀ p ∈ l, Odd p := fun p hp => eight_one_odd (h.primes p hp).2
    clear h
    induction l with
    | nil => simp
    | cons p l ih =>
      rw [List.prod_cons]
      exact (hodd p (by simp)).mul (ih fun q hq => hodd q (by simp [hq]))
  have hp : 0 < l.prod := by
    have hmod := Nat.odd_iff.mp ho
    omega
  have hperm := Nat.primeFactorsList_unique (n := l.prod) rfl
    (fun p hp => (h.primes p hp).1)
  exact ⟨hp, ho, (Nat.squarefree_iff_nodup_primeFactorsList hp.ne').mpr
    (hperm.nodup_iff.mp h.distinct)⟩

theorem unbounded_monsky_nullity (k : ℕ) :
    ∃ l : List ℕ, PrimeFamily l ∧ 0 < l.prod ∧ Odd l.prod ∧ Squarefree l.prod ∧
      Module.finrank F₂ (LinearMap.ker (monsky l).mulVecLin) = 2 * k := by
  obtain ⟨l, hl, h⟩ := primeFamily_exists k
  obtain ⟨hp, ho, hs⟩ := primeFamily_prod h
  exact ⟨l, h, hp, ho, hs, (maximal_nullity h).trans (congrArg (2 * ·) hl)⟩

theorem sha_dimension_threshold {k r s B : ℕ} (hExact : r + s = 2 * k) :
    r ≤ B ↔ 2 * k - B ≤ s := by
  omega

theorem rank_add_pairing_rank_le
    {M S : Type*} [AddCommGroup M] [Module F₂ M]
    [AddCommGroup S] [Module F₂ S] [Module.Finite F₂ S]
    (ι : M →ₗ[F₂] S) (hi : Function.Injective ι)
    (pair : S →ₗ[F₂] (S →ₗ[F₂] F₂))
    (annihilates : ∀ m, pair (ι m) = 0)
    (r : ℕ) (hr : Module.finrank F₂ M = r) :
    r + Module.finrank F₂ (LinearMap.range pair) ≤ Module.finrank F₂ S := by
  let lift : M →ₗ[F₂] LinearMap.ker pair :=
    ι.codRestrict (LinearMap.ker pair) fun m => LinearMap.mem_ker.mpr (annihilates m)
  have hinj : Function.Injective lift := by
    intro x y h
    exact hi (congrArg Subtype.val h)
  calc
    r + Module.finrank F₂ (LinearMap.range pair) ≤
        Module.finrank F₂ (LinearMap.ker pair) + Module.finrank F₂ (LinearMap.range pair) :=
      Nat.add_le_add_right (rank_le_pureSelmer lift hinj r hr) _
    _ = _ := by rw [add_comm, LinearMap.finrank_range_add_finrank_ker]

end EllipticRank
