import MachineAcceptedCollectionLayout

/-!
# Canonical matrix certificates for accepted prime-order rows

The positive-success round exposes nondivisibility of the planted block's
integer determinant by the prime order.  After reduction to `ZMod N`, this is
exactly the nonsingularity condition needed to construct the matrix inverse.
The pinned `kerMat` then supplies the matching kernel certificate by
definition.

This removes caller-supplied inverse, kernel, projection, and certificate-check
premises from the physical accepted-row recovery wrapper.  Actual row-query
returns and successful projected Howell output remain explicit.
-/

namespace TensorBoundaryBounds

open ECDLP.L114 ECDLP.L116

/-- Prime nondivisibility of the integer determinant constructs the canonical
inverse and kernel witnesses accepted by the executable certificate checks. -/
theorem determinantNotDvd_inverse_kernel_checks
    {N f rows : ℕ} [NeZero N] [Fact N.Prime]
    (T : Matrix (Fin f) (Fin f) Int)
    (R : Matrix (Fin rows) (Fin f) Int) (nu : Int)
    (hdet : ¬ (N : Int) ∣ (T - Matrix.scalar (Fin f) nu).det) :
    let B := (T - Matrix.scalar (Fin f) nu).map
      (Int.castRingHom (ZMod N))
    let I := B⁻¹
    let kernel := ECDLP.L114.kerMat N T R nu
    MatrixCertificate.inverseCheck B I = true ∧
      MatrixCertificate.kernelCheck
        (R.map (Int.castRingHom (ZMod N))) I kernel = true := by
  dsimp only
  let B := (T - Matrix.scalar (Fin f) nu).map
    (Int.castRingHom (ZMod N))
  have hcast : (((T - Matrix.scalar (Fin f) nu).det : Int) : ZMod N) ≠ 0 := by
    intro hzero
    exact hdet ((ZMod.intCast_zmod_eq_zero_iff_dvd _ _).mp hzero)
  have hdetB : B.det ≠ 0 := by
    change ((T - Matrix.scalar (Fin f) nu).map
      (Int.castRingHom (ZMod N))).det ≠ 0
    rw [Int.coe_castRingHom]
    rw [← Int.cast_det]
    exact hcast
  have hunit : IsUnit B.det := isUnit_iff_ne_zero.mpr hdetB
  constructor
  · rw [MatrixCertificate.inverseCheck, decide_eq_true_eq]
    exact Matrix.mul_nonsing_inv B hunit
  · rw [MatrixCertificate.kernelCheck, decide_eq_true_eq]
    rfl

/-- The physical accepted-row wrapper with canonical matrix certificates.
The determinant condition constructs the inverse and kernel; the projection is
the exact `combHom` of that kernel and the accepted tags. -/
theorem physicalAcceptedCollectedPrimeRecovery_of_det_not_dvd
    {G O β : Type} [AddCommGroup G]
    {N f rows Nd m : ℕ} [NeZero N] [NeZero Nd] [Fact N.Prime]
    (V : Fin 4 → G) (hN : ∀ g : G, N • g = 0) (FB : Fin f → G)
    (Orc : List O → G → O) (dec : O → Option (Fin m → Fin f))
    (t0 : Fin m → Fin f)
    (hOrc : ∀ (h : List O) (R : G) (t : Fin m → Fin f),
      dec (Orc h R) = some t → ∑ j, FB (t j) = R)
    (nu : Int) (a : Fin Nd → Fin 4 → ZMod N)
    (history : List O)
    (hhistory : history = ECDLP.L114.trans
      (ECDLP.L114.evG V hN) Orc
      ((algSpec (N := N) (s := rows) (Nd := Nd) V hN FB Orc dec t0 hOrc).shift nu)
      [] Nd a)
    (hA : (algSpec (N := N) (s := rows) (Nd := Nd)
      V hN FB Orc dec t0 hOrc).Acc history)
    (Tphysical : Matrix (Fin f) (Fin f) Int)
    (Rphysical : Matrix (Fin rows) (Fin f) Int)
    (hphysical : Tphysical = (algSpec (N := N) (s := rows) (Nd := Nd)
        V hN FB Orc dec t0 hOrc).Ttop history ∧
      Rphysical = (algSpec (N := N) (s := rows) (Nd := Nd)
        V hN FB Orc dec t0 hOrc).Rint history)
    (run : (Fin f ⊕ Fin rows) →
      BooleanNetlist.Counted (Option (Bool × β)))
    (point : (Fin f ⊕ Fin rows) → Bool × β)
    (hrun : ∀ i, (run i).value = some (point i))
    (hquery : ∀ i returned, (run i).value = some returned →
      (returned.1 = true ↔
        (roundPrimeRelationRow Tphysical Rphysical nu
          (fun r => a ((algSpec (N := N) (s := rows) (Nd := Nd)
            V hN FB Orc dec t0 hOrc).pos history r)) i).residual V hN FB ≠ 0))
    (hdet : ¬ (N : Int) ∣
      (Tphysical - Matrix.scalar (Fin f) nu).det)
    (z : ZMod N)
    (hz : PrimeHowell.fieldHowell
      (ECDLP.L114.combHom (AddMonoidHom.id _)
        (ECDLP.L114.kerMat N Tphysical Rphysical nu)
        (fun r => a ((algSpec (N := N) (s := rows) (Nd := Nd)
          V hN FB Orc dec t0 hOrc).pos history r))) = some z) :
    z.val • V 2 = V 3 := by
  let B := (Tphysical - Matrix.scalar (Fin f) nu).map
    (Int.castRingHom (ZMod N))
  let I := B⁻¹
  let kernel := ECDLP.L114.kerMat N Tphysical Rphysical nu
  let tags : (Fin f ⊕ Fin rows) → Fin 4 → ZMod N :=
    fun r => a ((algSpec (N := N) (s := rows) (Nd := Nd)
      V hN FB Orc dec t0 hOrc).pos history r)
  let projected : Matrix (Fin rows) (Fin 4) (ZMod N) :=
    ECDLP.L114.combHom (AddMonoidHom.id _) kernel tags
  have checks := determinantNotDvd_inverse_kernel_checks
    Tphysical Rphysical nu hdet
  exact physicalAcceptedCollectedPrimeRecovery_sound V hN FB Orc dec t0 hOrc
    nu a history hhistory hA Tphysical Rphysical hphysical run point hrun hquery
    I kernel checks.1 checks.2 projected rfl z (by
      simpa only [projected, kernel, tags] using hz)

end TensorBoundaryBounds

#print axioms TensorBoundaryBounds.determinantNotDvd_inverse_kernel_checks
#print axioms TensorBoundaryBounds.physicalAcceptedCollectedPrimeRecovery_of_det_not_dvd
