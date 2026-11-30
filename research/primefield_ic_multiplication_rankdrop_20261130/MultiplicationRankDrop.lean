import Mathlib

/-!
Local algebraic obligations for Protocol 016.  This file proves the block
multiplication identity, identifies the kernel of pointwise multiplication
with functions supported on the zero coordinates (including its dimension),
connects an evaluation-algebra multiplication map to that kernel, proves the
quotient/remainder equivalence, and checks the target-normalized norm root.
It does not formalize the empirical CRT hypotheses or the solver.
-/

namespace MultiplicationRankDrop

open Polynomial

variable {K : Type*} [Field K]

theorem block_multiplication
    (A B U V y f : K) (hy : y ^ 2 = f) :
    (A + B * y) * (U + V * y) =
      (A * U + B * V * f) + (A * V + B * U) * y := by
  rw [← hy]
  ring

section DiagonalKernel

variable {I : Type*} [Fintype I]

/-- The pointwise kernel of multiplication by `values`. -/
def diagonalKernel (values : I → K) : Submodule K (I → K) where
  carrier := {g | ∀ i, values i * g i = 0}
  zero_mem' := by simp
  add_mem' := by
    intro g h hg hh i
    rw [Pi.add_apply, mul_add, hg i, hh i, zero_add]
  smul_mem' := by
    intro c g hg i
    rw [Pi.smul_apply, smul_eq_mul]
    calc
      values i * (c * g i) = c * (values i * g i) := by ring
      _ = 0 := by rw [hg i, mul_zero]

theorem coordinate_eq_zero_of_mem_diagonalKernel
    (values : I → K) (g : diagonalKernel values) (i : I)
    (hi : values i ≠ 0) : g.1 i = 0 := by
  exact (mul_eq_zero.mp (g.2 i)).resolve_left hi

/-- Restrict a kernel element to the coordinates where the multiplier is zero. -/
def diagonalKernelRestriction (values : I → K) :
    diagonalKernel values →ₗ[K] ({i : I // values i = 0} → K) where
  toFun g i := g.1 i.1
  map_add' g h := by
    funext i
    rfl
  map_smul' c g := by
    funext i
    rfl

theorem diagonalKernelRestriction_bijective (values : I → K) :
    Function.Bijective (diagonalKernelRestriction values) := by
  classical
  constructor
  · intro g h heq
    apply Subtype.ext
    funext i
    by_cases hi : values i = 0
    · exact congrFun heq ⟨i, hi⟩
    · rw [coordinate_eq_zero_of_mem_diagonalKernel values g i hi,
          coordinate_eq_zero_of_mem_diagonalKernel values h i hi]
  · intro h
    let g : I → K := fun i => if hi : values i = 0 then h ⟨i, hi⟩ else 0
    have hg : g ∈ diagonalKernel values := by
      intro i
      by_cases hi : values i = 0
      · simp [g, hi]
      · simp [g, hi]
    refine ⟨⟨g, hg⟩, ?_⟩
    funext i
    simp [diagonalKernelRestriction, g, i.2]

/-- A diagonal kernel is exactly the function space on its zero coordinates. -/
noncomputable def diagonalKernelEquiv (values : I → K) :
    diagonalKernel values ≃ₗ[K] ({i : I // values i = 0} → K) :=
  LinearEquiv.ofBijective (diagonalKernelRestriction values)
    (diagonalKernelRestriction_bijective values)

theorem finrank_diagonalKernel (values : I → K)
    [DecidablePred (fun i => values i = 0)] :
    Module.finrank K (diagonalKernel values) =
      Fintype.card {i : I // values i = 0} := by
  rw [LinearEquiv.finrank_eq (diagonalKernelEquiv values)]
  exact Module.finrank_pi K

theorem evaluation_kernel_iff
    {V : Type*} [AddCommMonoid V] [Module K V]
    (evaluation : V ≃ₗ[K] (I → K)) (multiply : V →ₗ[K] V)
    (values : I → K)
    (hmul : ∀ v i, evaluation (multiply v) i = values i * evaluation v i)
    (v : V) :
    multiply v = 0 ↔ evaluation v ∈ diagonalKernel values := by
  constructor
  · intro hv i
    rw [← hmul v i, hv]
    simp
  · intro hv
    apply evaluation.injective
    funext i
    rw [hmul v i, hv i]
    simp

end DiagonalKernel

section Quotient

variable (q h target : K[X])

theorem quotient_product_implies_divides (hproduct : q * h = target) :
    q ∣ target := ⟨h, hproduct.symm⟩

theorem quotient_product_implies_zero_remainder
    (hq : q.Monic) (hproduct : q * h = target) :
    target %ₘ q = 0 := by
  rw [modByMonic_eq_zero_iff_dvd hq]
  exact quotient_product_implies_divides q h target hproduct

theorem zero_remainder_supplies_quotient
    (hq : q.Monic) (hremainder : target %ₘ q = 0) :
    ∃ h : K[X], q * h = target := by
  rcases (modByMonic_eq_zero_iff_dvd hq).mp hremainder with ⟨h, hh⟩
  exact ⟨h, hh.symm⟩

end Quotient

theorem target_normalization
    (a0 a1 a2 b0 r s : K)
    (ha0 : a0 = s * (r + b0) - a1 * r - a2 * r ^ 2) :
    a0 + a1 * r + a2 * r ^ 2 + (r + b0) * (-s) = 0 := by
  rw [ha0]
  ring

theorem normalized_norm_root
    (a b a0 a1 a2 b0 r s : K)
    (hcurve : s ^ 2 = r ^ 3 + a * r + b)
    (ha0 : a0 = s * (r + b0) - a1 * r - a2 * r ^ 2) :
    (a0 + a1 * r + a2 * r ^ 2) ^ 2 -
      (r ^ 3 + a * r + b) * (r + b0) ^ 2 = 0 := by
  rw [ha0, ← hcurve]
  ring

theorem normalized_norm_has_linear_factor
    (norm : K[X]) (r : K) (hroot : norm.eval r = 0) :
    X - C r ∣ norm := by
  rw [dvd_iff_isRoot, IsRoot]
  exact hroot

end MultiplicationRankDrop
