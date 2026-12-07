import Mathlib

/-!
Algebraic obligations for Protocol 018.  This file proves that invertible
left/right preconditioning preserves matrix rank, identifies the
fraction-free numerator with the adjugate form of the Schur complement, and
records the block factorization used by the rank chart.  It does not certify
the empirical curve pencil, chart coverage, Python source, or solver.
-/

namespace FractionFreeSchur

open Matrix

variable {K : Type*} [Field K]
variable {m n : Type*} [Fintype m] [Fintype n]
variable [DecidableEq m] [DecidableEq n]

/-- Invertible left and right preconditioners preserve rank. -/
theorem rank_preconditioned (P M Q : Matrix m m K)
    (hP : IsUnit P.det) (hQ : IsUnit Q.det) :
    (P * M * Q).rank = M.rank := by
  rw [rank_mul_eq_left_of_isUnit_det Q (P * M) hQ,
      rank_mul_eq_right_of_isUnit_det P M hP]

/-- Scalar cancellation underlying the fraction-free Schur numerator. -/
theorem det_smul_sub_eq_zero_iff (δ : K) (hδ : δ ≠ 0)
    (D X : Matrix n n K) :
    δ • D - X = 0 ↔ D - δ⁻¹ • X = 0 := by
  constructor
  · intro h
    have hDX : δ • D = X := sub_eq_zero.mp h
    apply sub_eq_zero.mpr
    rw [← hDX, smul_smul, inv_mul_cancel₀ hδ, one_smul]
  · intro h
    have hDX : D = δ⁻¹ • X := sub_eq_zero.mp h
    apply sub_eq_zero.mpr
    rw [hDX, smul_smul, mul_inv_cancel₀ hδ, one_smul]

/-- The sixteen numerator equations are exactly the adjugate Schur equations
on the open chart `det A ≠ 0`. -/
theorem numerator_zero_iff_adjugate_schur_zero
    (A : Matrix m m K) (B : Matrix m n K)
    (C : Matrix n m K) (D : Matrix n n K) (hA : A.det ≠ 0) :
    A.det • D - C * A.adjugate * B = 0 ↔
      D - A.det⁻¹ • (C * A.adjugate * B) = 0 := by
  exact det_smul_sub_eq_zero_iff A.det hA D (C * A.adjugate * B)

/-- On the open determinant chart, the nonsingular inverse is the determinant
inverse times the adjugate. -/
theorem nonsing_inv_eq_inv_det_smul_adjugate (A : Matrix m m K)
    (hA : IsUnit A.det) :
    A⁻¹ = A.det⁻¹ • A.adjugate := by
  rw [nonsing_inv_apply A hA]
  congr 1
  exact Units.val_inv_eq_inv_val hA.unit

/-- A one-entry bordered determinant is exactly the corresponding
fraction-free Schur numerator. -/
theorem bordered_det_eq_numerator
    (A : Matrix m m K) (B : Matrix m (Fin 1) K)
    (C : Matrix (Fin 1) m K) (D : Matrix (Fin 1) (Fin 1) K)
    (hA : IsUnit A.det) :
    (fromBlocks A B C D).det =
      A.det * D 0 0 - (C * A.adjugate * B) 0 0 := by
  letI : Invertible A := A.invertibleOfIsUnitDet hA
  rw [det_fromBlocks₁₁ A B C D, invOf_eq_nonsing_inv,
      nonsing_inv_eq_inv_det_smul_adjugate A hA]
  have hmiddle : C * (A.det⁻¹ • A.adjugate) * B =
      A.det⁻¹ • (C * A.adjugate * B) := by
    rw [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_assoc]
  rw [hmiddle, det_fin_one]
  simp only [Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
  field_simp [hA.ne_zero]

/-- The block matrix admits the standard LDU Schur factorization. -/
theorem schur_factorization (A : Matrix m m K) (B : Matrix m n K)
    (C : Matrix n m K) (D : Matrix n n K) [Invertible A] :
    fromBlocks A B C D =
      fromBlocks 1 0 (C * ⅟A) 1 *
        fromBlocks A 0 0 (D - C * ⅟A * B) *
          fromBlocks 1 (⅟A * B) 0 1 := by
  exact fromBlocks_eq_of_invertible₁₁ A B C D

/-- The normalized block matrix with an identity pivot and zero complement has
rank equal to the pivot dimension. -/
theorem rank_fromBlocks_one_zero :
    (fromBlocks (1 : Matrix m m K) 0 0 (0 : Matrix n n K)).rank =
      Fintype.card m := by
  classical
  let w : m ⊕ n → K := Sum.elim (fun _ ↦ 1) (fun _ ↦ 0)
  have hmatrix :
      fromBlocks (1 : Matrix m m K) 0 0 (0 : Matrix n n K) = diagonal w := by
    ext (i | i) (j | j) <;> simp [w, Matrix.one_apply, diagonal]
  rw [hmatrix, rank_diagonal]
  let e : {i : m ⊕ n // w i ≠ 0} ≃ m :=
    { toFun := fun i => match h : i.val with
        | Sum.inl j => j
        | Sum.inr _ => False.elim (i.property (by rw [h]; simp [w]))
      invFun := fun j => ⟨Sum.inl j, by simp [w]⟩
      left_inv := fun i => by
        rcases i with ⟨j | j, hj⟩
        · rfl
        · exact False.elim (hj (by simp [w]))
      right_inv := fun _ => rfl }
  exact Fintype.card_congr e

/-- Splitting functions on a sum turns a block-diagonal multiplication map
into the product of its two diagonal multiplication maps. -/
theorem blockDiagonal_mulVec_conjugate (A : Matrix m m K) (S : Matrix n n K) :
    (LinearEquiv.sumArrowLequivProdArrow m n K K).toLinearMap.comp
        (fromBlocks A 0 0 S).mulVecLin =
      (A.mulVecLin.prodMap S.mulVecLin).comp
        (LinearEquiv.sumArrowLequivProdArrow m n K K).toLinearMap := by
  apply LinearMap.ext
  intro f
  apply Prod.ext
  · funext i
    simp [Matrix.mulVec, dotProduct, Fintype.sum_sum_type]
  · funext i
    simp [Matrix.mulVec, dotProduct, Fintype.sum_sum_type]

/-- Rank is additive across a block diagonal. -/
theorem rank_fromBlocks_diagonal (A : Matrix m m K) (S : Matrix n n K) :
    (fromBlocks A 0 0 S).rank = A.rank + S.rank := by
  let E := LinearEquiv.sumArrowLequivProdArrow m n K K
  let F := (fromBlocks A 0 0 S).mulVecLin
  let G := A.mulVecLin.prodMap S.mulVecLin
  have hconj : E.toLinearMap.comp F = G.comp E.toLinearMap := by
    exact blockDiagonal_mulVec_conjugate A S
  have hrange : Submodule.map E.toLinearMap F.range = G.range := by
    ext z
    constructor
    · rintro ⟨x, ⟨y, hy⟩, rfl⟩
      refine ⟨E y, ?_⟩
      rw [← hy]
      exact (LinearMap.congr_fun hconj y).symm
    · rintro ⟨y, rfl⟩
      refine ⟨F (E.symm y), ⟨E.symm y, rfl⟩, ?_⟩
      simpa using LinearMap.congr_fun hconj (E.symm y)
  change Module.finrank K F.range =
    Module.finrank K A.mulVecLin.range + Module.finrank K S.mulVecLin.range
  calc
    Module.finrank K F.range =
        Module.finrank K (Submodule.map E.toLinearMap F.range) :=
      (Submodule.equivMapOfInjective E.toLinearMap E.injective F.range).finrank_eq
    _ = Module.finrank K G.range := by rw [hrange]
    _ = Module.finrank K A.mulVecLin.range +
        Module.finrank K S.mulVecLin.range := by
      rw [LinearMap.range_prodMap]
      calc
        Module.finrank K (A.mulVecLin.range.prod S.mulVecLin.range) =
            Module.finrank K (A.mulVecLin.range × S.mulVecLin.range) :=
          (Submodule.prodEquiv A.mulVecLin.range S.mulVecLin.range).finrank_eq
        _ = Module.finrank K A.mulVecLin.range +
            Module.finrank K S.mulVecLin.range := Module.finrank_prod

/-- The full rank identity behind the open Schur chart. -/
theorem rank_fromBlocks_eq_pivot_add_schur
    (A : Matrix m m K) (B : Matrix m n K)
    (C : Matrix n m K) (D : Matrix n n K)
    (hA : IsUnit A.det) :
    (fromBlocks A B C D).rank =
      Fintype.card m + (D - C * A⁻¹ * B).rank := by
  letI : Invertible A := A.invertibleOfIsUnitDet hA
  have hinv : ⅟A = A⁻¹ := invOf_eq_nonsing_inv A
  let S : Matrix n n K := D - C * ⅟A * B
  let L : Matrix (m ⊕ n) (m ⊕ n) K := fromBlocks 1 0 (C * ⅟A) 1
  let U : Matrix (m ⊕ n) (m ⊕ n) K := fromBlocks 1 (⅟A * B) 0 1
  let Z : Matrix (m ⊕ n) (m ⊕ n) K := fromBlocks A 0 0 S
  have hL : IsUnit L.det := by simp [L]
  have hU : IsUnit U.det := by simp [U]
  have hfactor : fromBlocks A B C D = L * Z * U := by
    exact fromBlocks_eq_of_invertible₁₁ A B C D
  calc
    (fromBlocks A B C D).rank = (L * Z * U).rank := by rw [hfactor]
    _ = Z.rank := rank_preconditioned L Z U hL hU
    _ = A.rank + S.rank := rank_fromBlocks_diagonal A S
    _ = Fintype.card m + (D - C * A⁻¹ * B).rank := by
      rw [rank_of_det_ne_zero hA.ne_zero]
      simp only [S, hinv]

/-- Replacing the identity pivot by any invertible pivot does not change the
rank of the zero-complement block. -/
theorem rank_fromBlocks_invertible_zero (A : Matrix m m K)
    (hA : IsUnit A.det) :
    (fromBlocks A 0 0 (0 : Matrix n n K)).rank = Fintype.card m := by
  let P : Matrix (m ⊕ n) (m ⊕ n) K := fromBlocks A 0 0 1
  let Z : Matrix (m ⊕ n) (m ⊕ n) K := fromBlocks 1 0 0 0
  have hP : IsUnit P.det := by
    simpa [P] using hA.ne_zero
  have hmul : P * Z = fromBlocks A 0 0 (0 : Matrix n n K) := by
    simp [P, Z, fromBlocks_multiply]
  calc
    (fromBlocks A 0 0 (0 : Matrix n n K)).rank = (P * Z).rank := by rw [hmul]
    _ = Z.rank := rank_mul_eq_right_of_isUnit_det P Z hP
    _ = Fintype.card m := rank_fromBlocks_one_zero

/-- On an open chart, vanishing Schur complement forces rank exactly equal to
the pivot size. -/
theorem rank_eq_pivot_card_of_schur_zero
    (A : Matrix m m K) (B : Matrix m n K)
    (C : Matrix n m K) (D : Matrix n n K)
    (hA : IsUnit A.det) (hS : D - C * A⁻¹ * B = 0) :
    (fromBlocks A B C D).rank = Fintype.card m := by
  letI : Invertible A := A.invertibleOfIsUnitDet hA
  have hinv : ⅟A = A⁻¹ := invOf_eq_nonsing_inv A
  have hS' : D - C * ⅟A * B = 0 := by rwa [hinv]
  let L : Matrix (m ⊕ n) (m ⊕ n) K := fromBlocks 1 0 (C * ⅟A) 1
  let U : Matrix (m ⊕ n) (m ⊕ n) K := fromBlocks 1 (⅟A * B) 0 1
  let Z : Matrix (m ⊕ n) (m ⊕ n) K := fromBlocks A 0 0 0
  have hL : IsUnit L.det := by
    simp [L, det_fromBlocks_zero₁₂]
  have hU : IsUnit U.det := by
    simp [U, det_fromBlocks_zero₂₁]
  have hfactor : fromBlocks A B C D = L * Z * U := by
    rw [fromBlocks_eq_of_invertible₁₁ A B C D]
    simp only [L, Z, U]
    rw [hS']
  calc
    (fromBlocks A B C D).rank = (L * Z * U).rank := by rw [hfactor]
    _ = Z.rank := rank_preconditioned L Z U hL hU
    _ = Fintype.card m := rank_fromBlocks_invertible_zero A hA

end FractionFreeSchur
