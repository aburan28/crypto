import Mathlib.GroupTheory.Perm.Cycle.Type
import Mathlib.Data.ZMod.Basic

/-!
# H116 return-phase obstruction endpoints

Mathlib already classifies conjugacy in a finite symmetric group by cycle type.
This module applies that theorem as stated and records the one generic bridge
needed to lift a conjugating permutation through a surjective affine action.
It does not assert that a concrete affine action is surjective, and it makes no
ECDLP or complexity claim.
-/

namespace H116ReturnPhase

variable {α G : Type*} [Fintype α] [DecidableEq α]

/-- Cycle type is already a complete conjugacy invariant for a return map on a
finite fiber.  This is a direct endpoint of Mathlib's classification theorem. -/
theorem cycleType_complete_for_returnPhase (σ τ : Equiv.Perm α) :
    IsConj σ τ ↔ σ.cycleType = τ.cycleType :=
  Equiv.Perm.isConj_iff_cycleType_eq

/-- If an affine action realizes every permutation of the finite fiber, then
equal cycle types admit a conjugator inside the acting group. -/
theorem returnPhase_conjugator_lifts [Group G]
    (ρ : G →* Equiv.Perm α) (hρ : Function.Surjective ρ) (g h : G)
    (hcycle : (ρ g).cycleType = (ρ h).cycleType) :
    ∃ k : G, ρ k * ρ g * (ρ k)⁻¹ = ρ h := by
  have hconj : IsConj (ρ g) (ρ h) :=
    Equiv.Perm.isConj_iff_cycleType_eq.mpr hcycle
  obtain ⟨π, hπ⟩ := isConj_iff.mp hconj
  obtain ⟨k, rfl⟩ := hρ π
  exact ⟨k, hπ⟩

/-- The common mod-two linear part of census classes 3, 6, and 9. -/
def orderThreeLinear (v : Fin 2 → ZMod 2) : Fin 2 → ZMod 2
  | 0 => v 1
  | 1 => v 0 + v 1

/-- The order-three linear part in the first census collision fixes only the
zero two-torsion vector.  Hence it cannot be the reduction of Frobenius on a
marked model whose nonzero two-torsion point is rational. -/
theorem orderThreeLinear_fixed_eq_zero (v : Fin 2 → ZMod 2)
    (hfixed : orderThreeLinear v = v) : v = 0 := by
  revert v
  decide

/-- Contrapositive form used by the rational-two-torsion compatibility screen. -/
theorem orderThreeLinear_no_nonzero_fixed (v : Fin 2 → ZMod 2) (hv : v ≠ 0) :
    orderThreeLinear v ≠ v := by
  intro hfixed
  exact hv (orderThreeLinear_fixed_eq_zero v hfixed)

/-- The identity representative underlying affine class 16. -/
def class16Linear (v : Fin 2 → ZMod 4) : Fin 2 → ZMod 4 := v

/-- The shear representative underlying affine class 25. -/
def class25Linear (v : Fin 2 → ZMod 4) : Fin 2 → ZMod 4
  | 0 => v 0
  | 1 => 2 * v 0 + v 1

/-- The identity fixes all sixteen points of the rank-two module over
`ZMod 4`. -/
theorem class16Linear_fixed_card :
    Fintype.card {v : Fin 2 → ZMod 4 // class16Linear v = v} = 16 := by
  decide

/-- The nontrivial shear fixes exactly the eight vectors whose first
coordinate is even. -/
theorem class25Linear_fixed_card :
    Fintype.card {v : Fin 2 → ZMod 4 // class25Linear v = v} = 8 := by
  decide

/-- Once all preceding invariants restrict a supplied object to two distinct
classes with fixed-point counts sixteen and eight, the fixed count selects
the class.  The hypotheses deliberately expose the finite-table premise. -/
theorem fixedCount_selects_twoClass {C : Type*} (fixedCount : C → Nat)
    (class16 class25 candidate : C) (hdistinct : class16 ≠ class25)
    (h16 : fixedCount class16 = 16) (h25 : fixedCount class25 = 8)
    (hcases : candidate = class16 ∨ candidate = class25) :
    (fixedCount candidate = 16 ↔ candidate = class16) ∧
      (fixedCount candidate = 8 ↔ candidate = class25) := by
  rcases hcases with rfl | rfl
  · constructor
    · exact ⟨fun _ => rfl, fun _ => h16⟩
    · constructor
      · intro h
        have : (16 : Nat) = 8 := h16.symm.trans h
        omega
      · intro h
        exact (hdistinct h).elim
  · constructor
    · constructor
      · intro h
        have : (8 : Nat) = 16 := h25.symm.trans h
        omega
      · intro h
        exact (hdistinct h.symm).elim
    · exact ⟨fun _ => rfl, fun _ => h25⟩

/-- The linear representative underlying affine class 28. -/
def class28Linear (v : Fin 2 → ZMod 4) : Fin 2 → ZMod 4
  | 0 => v 0 + 2 * v 1
  | 1 => 2 * v 0 + v 1

/-- The negative identity representative underlying affine class 32. -/
def class32Linear (v : Fin 2 → ZMod 4) : Fin 2 → ZMod 4
  | 0 => 3 * v 0
  | 1 => 3 * v 1

/-- Class 28 has exactly eight anti-fixed vectors.  These are the vectors
fixed after changing the Frobenius action by the quadratic-twist sign. -/
theorem class28Linear_antiFixed_card :
    Fintype.card {v : Fin 2 → ZMod 4 // class28Linear v = -v} = 8 := by
  decide

/-- The negative identity fixes all sixteen vectors after the
quadratic-twist sign change. -/
theorem class32Linear_antiFixed_card :
    Fintype.card {v : Fin 2 → ZMod 4 // class32Linear v = -v} = 16 := by
  decide

/-- Once a supplied compatible-class table leaves only classes 28 and 32,
their anti-fixed counts select the class.  The table premise remains explicit. -/
theorem antiFixedCount_selects_class28_class32 {C : Type*}
    (antiFixedCount : C → Nat) (class28 class32 candidate : C)
    (hdistinct : class28 ≠ class32) (h28 : antiFixedCount class28 = 8)
    (h32 : antiFixedCount class32 = 16)
    (hcases : candidate = class28 ∨ candidate = class32) :
    (antiFixedCount candidate = 8 ↔ candidate = class28) ∧
      (antiFixedCount candidate = 16 ↔ candidate = class32) := by
  have h := fixedCount_selects_twoClass antiFixedCount class32 class28 candidate
    hdistinct.symm h32 h28 (hcases.symm)
  exact ⟨h.2, h.1⟩

/-- The shear representative underlying affine class 23. -/
def class23Linear (v : Fin 2 → ZMod 4) : Fin 2 → ZMod 4
  | 0 => v 0
  | 1 => 2 * v 0 + v 1

/-- The symmetric shear representative underlying affine class 27. -/
def class27Linear (v : Fin 2 → ZMod 4) : Fin 2 → ZMod 4
  | 0 => v 0 + 2 * v 1
  | 1 => 2 * v 0 + v 1

/-- Class 23 fixes exactly eight vectors in the rank-two module. -/
theorem class23Linear_fixed_card :
    Fintype.card {v : Fin 2 → ZMod 4 // class23Linear v = v} = 8 := by
  decide

/-- Class 27 fixes exactly four vectors in the rank-two module. -/
theorem class27Linear_fixed_card :
    Fintype.card {v : Fin 2 → ZMod 4 // class27Linear v = v} = 4 := by
  decide

/-- After the quadratic-twist sign, class 23 fixes four vectors. -/
theorem class23Linear_antiFixed_card :
    Fintype.card {v : Fin 2 → ZMod 4 // class23Linear v = -v} = 4 := by
  decide

/-- After the quadratic-twist sign, class 27 fixes eight vectors. -/
theorem class27Linear_antiFixed_card :
    Fintype.card {v : Fin 2 → ZMod 4 // class27Linear v = -v} = 8 := by
  decide

/-- The displayed affine representative of class 23, including its frozen
translation vector. -/
def class23Affine (v : Fin 2 → ZMod 4) : Fin 2 → ZMod 4
  | 0 => v 0
  | 1 => 2 * v 0 + v 1 + 1

/-- The displayed affine representative of class 27, including its frozen
translation vector. -/
def class27Affine (v : Fin 2 → ZMod 4) : Fin 2 → ZMod 4
  | 0 => v 0 + 2 * v 1
  | 1 => 2 * v 0 + v 1 + 1

/-- Class 23 has no fixed point on the marked sixteen-point torsor. -/
theorem class23Affine_no_fixed (v : Fin 2 → ZMod 4) : class23Affine v ≠ v := by
  revert v
  decide

/-- Class 27 has no fixed point on the marked sixteen-point torsor. -/
theorem class27Affine_no_fixed (v : Fin 2 → ZMod 4) : class27Affine v ≠ v := by
  revert v
  decide

/-- Once the supplied compatible-class table leaves only classes 23 and 27,
the reciprocal ordinary/twist fixed counts select the exact class. -/
theorem reciprocalCounts_selects_class23_class27 {C : Type*}
    (counts : C → Nat × Nat) (class23 class27 candidate : C)
    (hdistinct : class23 ≠ class27) (h23 : counts class23 = (8, 4))
    (h27 : counts class27 = (4, 8))
    (hcases : candidate = class23 ∨ candidate = class27) :
    (counts candidate = (8, 4) ↔ candidate = class23) ∧
      (counts candidate = (4, 8) ↔ candidate = class27) := by
  rcases hcases with rfl | rfl
  · simp [h23, hdistinct]
  · simp [h27, hdistinct.symm]

/-! ## Rational-subgroup return-cohomology obstruction

The finite affine screens above concern marked fibers that need not have a
rational division point.  For a rational point killed by `r`, an explicit
certificate `m*u = 1 + k*r` instead constructs the rational `m`-division point
`u • Q`.  This is the algebraic bridge used by the frozen out-of-sample
return-cohomology experiment. -/

/-- An explicit modular-inverse certificate constructs an `m`-division point
inside the same `r`-torsion subgroup. -/
theorem certifiedDivisionPoint
    {A : Type*} [AddCommGroup A] (m u r k : ℕ) (Q : A)
    (hr : r • Q = 0) (hcertificate : m * u = 1 + k * r) :
    m • (u • Q) = Q := by
  calc
    m • (u • Q) = (m * u) • Q := (mul_nsmul' Q m u).symm
    _ = (1 + k * r) • Q := by rw [hcertificate]
    _ = 1 • Q + (k * r) • Q := by rw [add_nsmul]
    _ = Q + k • (r • Q) := by rw [one_nsmul, mul_nsmul']
    _ = Q := by rw [hr, nsmul_zero, add_zero]

/-- Every geometric `m`-division point differs from the certified rational
division point by `m`-torsion, and its Frobenius return displacement is the
`(sigma-I)` coboundary of that torsion difference.  Thus its class in the
cokernel of `sigma-I` is zero. -/
theorem rationalSubgroup_returnCocycle_isCoboundary
    {A : Type*} [AddCommGroup A] (sigma : A →+ A)
    (m u r k : ℕ) {Q beta : A}
    (hr : r • Q = 0) (hQ : sigma Q = Q)
    (hcertificate : m * u = 1 + k * r) (hbeta : m • beta = Q) :
    ∃ R T : A,
      m • R = Q ∧ sigma R = R ∧ T = beta - R ∧ m • T = 0 ∧
        sigma beta - beta = sigma T - T := by
  let R : A := u • Q
  let T : A := beta - R
  have hRdivision : m • R = Q := by
    exact certifiedDivisionPoint m u r k Q hr hcertificate
  have hRfixed : sigma R = R := by
    simp [R, hQ]
  have hTtorsion : m • T = 0 := by
    change m • (beta - R) = 0
    rw [nsmul_sub, hbeta, hRdivision, sub_self]
  have hcoboundary : sigma beta - beta = sigma T - T := by
    change sigma beta - beta = sigma (beta - R) - (beta - R)
    rw [map_sub, hRfixed, sub_sub_sub_cancel_right]
  exact ⟨R, T, hRdivision, hRfixed, rfl, hTtorsion, hcoboundary⟩

end H116ReturnPhase

#print axioms H116ReturnPhase.cycleType_complete_for_returnPhase
#print axioms H116ReturnPhase.returnPhase_conjugator_lifts
#print axioms H116ReturnPhase.orderThreeLinear_fixed_eq_zero
#print axioms H116ReturnPhase.orderThreeLinear_no_nonzero_fixed
#print axioms H116ReturnPhase.class16Linear_fixed_card
#print axioms H116ReturnPhase.class25Linear_fixed_card
#print axioms H116ReturnPhase.fixedCount_selects_twoClass
#print axioms H116ReturnPhase.class28Linear_antiFixed_card
#print axioms H116ReturnPhase.class32Linear_antiFixed_card
#print axioms H116ReturnPhase.antiFixedCount_selects_class28_class32
#print axioms H116ReturnPhase.class23Linear_fixed_card
#print axioms H116ReturnPhase.class27Linear_fixed_card
#print axioms H116ReturnPhase.class23Linear_antiFixed_card
#print axioms H116ReturnPhase.class27Linear_antiFixed_card
#print axioms H116ReturnPhase.class23Affine_no_fixed
#print axioms H116ReturnPhase.class27Affine_no_fixed
#print axioms H116ReturnPhase.reciprocalCounts_selects_class23_class27
#print axioms H116ReturnPhase.certifiedDivisionPoint
#print axioms H116ReturnPhase.rationalSubgroup_returnCocycle_isCoboundary
